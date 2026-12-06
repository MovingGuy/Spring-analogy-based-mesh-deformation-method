############################
#     边界网格生成函数      #
############################
#===============================
   💧前沿推进法数据结构处理函数
===============================#
"""
统一域内多边形点集，使域中包含的多边形共用同一个点集
- 输入：Polygons::Vector{SingleBdyMesh}一个域所包含的所有划分边界网格后的多边形
- 输出：Points::Vector{Point}域中边界多边形点集,polys::Vector{SingleBdyMesh}整理数据结构后的多边形
"""
function getDomainPoints(Polygons::Vector{SingleBdyMesh})
    polys=deepcopy(Polygons)
    #集合内外边界点并重新编号
    Points=Point[]
    for p in polys
        Points=vcat(Points,p.Points)
    end
    map(((i,x),)->x.id=i,enumerate(Points))
    #修改域多边形边中的点id与PID，使其与总点集对应
    for p in polys
        for line in p.Lines
            line.p1.id=findfirst(x->x==line.p1,Points)
            line.p2.id=findfirst(x->x==line.p2,Points)
            line.PID=[line.p1.id,line.p2.id]
        end
    end
    return Points,polys
end
"""
判断内外边界，并将内边界反向
- 输入：signleDomain::Vector{Vector{Line}}单域中包含的两个多边形边
- 输出: Polygons::Vector{Polygon}单域多边形，包含规范化的内外边界
"""
function StandardPoly(signleDomain::Vector{SingleBdyMesh})
    domain=deepcopy(signleDomain)
    if length(domain)>1
        Xmax=[]
        for i in 1:length(domain)#计算每个边界x的最大值作为内外边界的判断依据
            temp=domain[i].Points[1].x
            for point in domain[i].Points
                if temp<point.x
                    temp=point.x
                end        
            end
            push!(Xmax,temp)
        end
        
        for i in 1:length(domain)
            if i!=argmax(Xmax)#如果不是外边界就反转
                domain[i].Points=reverse(domain[i].Points)     
                domain[i].Lines=reverseLine(domain[i].Lines)
            end
        end
        
    end
    #根据内外边界修改法向方向
    for Poly in domain
        for Line in Poly.Lines
            fn=compute_normal(Line.p1, Line.p2)
            p1=[Line.p1.x,Line.p1.y]
            p2=[Line.p2.x,Line.p2.y]
            fnPoint=[Line.p1.x+fn[1],Line.p1.y+fn[2]]
            if cross_product_2d(p1-fnPoint,p2-fnPoint)>0
                Line.fn=fn
            else
                Line.fn=-fn
            end
        end
    end

    return domain
end
"""
密度函数
- 输入：x,y：点坐标；center：圆心坐标；r：圆半径；ϵmin：最小密度；ϵmax：最大密度
- 输出：密度值
"""
function fn(x::Float64,y::Float64,meshInform::MeshInform)#（临时）定义一个新的密度函数  
    center=meshInform.center
    r=meshInform.r
    ρmin=meshInform.pmin
    ρmax=meshInform.pmax
    ρ1=0.5*abs(sqrt((x-center.x)^2+(y-center.y)^2)-r)+ρmin
    ρ=min(ρ1,ρmax)
    return ρ
end
"""
边界网格生成
"""
function BdyMeshMethods(GeoPolygon;min_size=0.01,max_size=3.0)
    #💧网格密度函数计算
    Polygons=deepcopy(GeoPolygon[1])#暂时选择一个作为密度函数计算依据#⛔冗余
    #先定义固定的密度函数
    #计算微粒的圆心和半径，设置网格信息，用于计算网格密度函数
    points=[Polygons.Points[1],Polygons.Points[2],Polygons.Points[3]]
    center,r=find_circle_center(points)#
    meshInform=MeshInform(Point(center[1],center[2],0),r,min_size,max_size)
    #💧边界网格划分
    geoPolyMesh=SingleBdyMesh[]
    for p in GeoPolygon
        push!(geoPolyMesh,MeshingBDY(p,fn,meshInform))
    end
    #构成域
    domainNewL=[]
    for info in domainInfo
        push!(domainNewL,geoPolyMesh[info])
    end
    #将多个域点与多边形线整理为前沿推进法所用的格式，即点为所有多边形共有，且多边形PID按照共同点集编号
    DomainsBDY=DomainBDY[]
    for (i,domain) in enumerate(domainNewL)
        points,poly=getDomainPoints(domain)#整理域数据结构
        statandPoly=StandardPoly(poly)#整理内外边界节点顺序
        push!(DomainsBDY,DomainBDY(i,points,statandPoly))
    end
    return DomainsBDY[1]
end
#========================
💦💦💦💦区分几何中的边界
========================#
"""
计算法向夹角
- 输入：line1、line2为两条线段，包含法向量信息
- 输出：两线段的法向夹角，单位为度
"""
function GetAngle(line1::Line,line2::Line)
    fn=compute_normal(line1.p1, line1.p2)#计算法向量
    p1=[line1.p1.x,line1.p1.y]
    p2=[line1.p2.x,line1.p2.y]
    fnPoint=[line1.p1.x+fn[1],line1.p1.y+fn[2]]#计算法向方向的点
    if cross_product_2d(p1-fnPoint,p2-fnPoint)>0#选择同方向的夹角作为法向夹角
        angle=acosd(clamp(dot(line1.fn,line2.fn)/(norm(line1.fn)*norm(line2.fn)),-1.0,1.0))
    else
        angle=acosd(clamp(dot(-line1.fn,-line2.fn)/(norm(-line1.fn)*norm(-line2.fn)),-1.0,1.0))
    end    
    return angle
end
"""
判断两个线段是否有共点，如果有判断共点在第一个边中的第一个点还是第二个点
- 输入：v1、v2为两个两元素向量
- 输出: 1表示共点在第一个边中的第一个点，2表示共点在第一个边中的第二个点，[]表示无共点
"""
function judgeIntersect(v1,v2)
    ComPoint=intersect(v1,v2)#取交集
    if length(ComPoint)>0#若存在共点
        return findfirst(x->x==ComPoint[1],v1)[1]#确定共点在第一个边中的位置
    else
        return []
    end    
end 
"""
整理多边形中的所有点
- 输入：Lines为多边形中包含的所有边
- 输出：point为多边形中包含的所有点
"""
function OrganizePoint(Lines::Vector{Line})
    point=Point[]
    for (index,line) in enumerate(Lines)
        if index==1
            push!(point,line.p1)
            push!(point,line.p2)
        else
            push!(point,line.p2)
        end
    end
    return point
end
"""
查找线段相邻的线段，是否在同一边上，找到一个多边形中所有边界
- 输入：polygons为多边形集，为几何中包含的所有多边形（内外边）
- 输出：BDY为几何中包含的所有小边界
"""
function GetAllBDYs(polygons::Polygon)
    BDY=Polygon[]
    poly=deepcopy(polygons)
    lines=poly.Lines[:]
    while length(lines)>0
        L=lines[1]
        deleteat!(lines,1)#删除被选中的边
        BdyLines,lines=GetSingleBDY(lines,L,20)#根据一条边找到一个小边界。
        push!(BDY,Polygon(OrganizePoint(BdyLines),BdyLines,[]))#将小边界加入边集
    end  
    return BDY
end
function GetAllBDYs(polygons::Vector{Polygon})
    BDY=Polygon[]
    for poly in polygons
        lines=poly.Lines[:]
        while length(lines)>0
            L=lines[1]
            deleteat!(lines,1)#删除被选中的边
            BdyLines,lines=GetSingleBDY(lines,L,20)#根据一条边找到一个小边界。
            push!(BDY,Polygon(OrganizePoint(BdyLines),BdyLines,[]))#将小边界加入边集
        end
    end    
    return BDY
end
"""
根据一条边找到一个小边界。⚠️注意：存在bug，当lines的首尾在同一条边界时，会识别为两个边界
- 输入：lines：所有线段构成的边集，要求所有连续的线段首尾相连;L：边界的第一条边;BoundaryAngle：同一边界的判定角度
- 输出：BdyLines:识别出来的一个边界;lines：剩余仍未有归属的边
"""
function GetSingleBDY(lines,L,BoundaryAngle)
    BdyLines=Line[]#新建一个空边集
    push!(BdyLines,L)#将第一个边放入边集
    doing=true
    while doing
        doing=false
        endflag1=false
        endflag2=false
        for (index,line) in enumerate(lines)
            if judgeIntersect(BdyLines[end].PID,line.PID)==2#判断交点是第二个点
                if GetAngle(BdyLines[end],line)<BoundaryAngle#计算最后一条边与该线的夹角
                    push!(BdyLines,line)
                    deleteat!(lines,index)
                    doing=true
                    break
                else
                    endflag1=true
                    # doing=false
                    break
                end     
            end        
        end
        reverse!(lines)
        for (index,line) in enumerate(lines)
            if judgeIntersect(BdyLines[1].PID,line.PID)==1#判断交点是第一个点
                if GetAngle(BdyLines[1],line)<BoundaryAngle#计算第一条边与该线的夹角
                    pushfirst!(BdyLines,line)
                    deleteat!(lines,index)#在集合中删除当前边
                    doing=true#继续循环
                    break
                else
                    endflag2=true
                    # doing=false#结束整个循环，返回当前查找到的边界
                    break
                end
            end
        end
        reverse!(lines)
        if endflag1&&endflag2
            doing=false
        end
    end
    return BdyLines,lines
end
#================================
💦💦💦💦生成边界网格点💦💦💦💦
================================#
"""
生成几何边界网格
- 输入：GeoPolygon::Geo：几何边界；fn::Function：密度函数；meshInform::Vector{Float64}:包含生成网格的要求[center:微粒模型中心点,r：微粒半径,Pmin:最小网格密度,Pmax:最大网格密度]
- 输出：mesh::BdyMesh：几何网格
"""
function MeshGeoBdy(GeoPolygon::Geo,fn::Function,meshInform::MeshInform)
    bdyMeshs=SingleBdyMesh[]#收集所有边界网格
    for poly in GeoPolygon.BDYs
        push!(bdyMeshs,MeshSingleBdy(poly,fn,meshInform))
    end
    #整理网格节点，并更新边界网格线的编号
    mashPoint=Point[]
    for bdyMesh in bdyMeshs
        for line in bdyMesh.Lines
            NewPID1=PutPoint(mashPoint,line.p1)
            NewPID2=PutPoint(mashPoint,line.p2)
            if line.PID!=[NewPID1,NewPID2]
                line.PID=[NewPID1,NewPID2]            
            end
        end
    end
    for (index,p) in enumerate(mashPoint)
        p.id=index
    end
    mesh=BdyMesh(GeoPolygon,mashPoint,bdyMeshs)#初始化网格
    return mesh
end
"""
生成一个闭合边界的网格
- 输入：polygon::Polygon为一个完整闭合边界
- 输出：bdymesh::SingleBdyMesh为闭合边界的边界网格划分结果，注：SingleBdyMesh结构与Polygon结构基本一致，仅多记录了原始多边形信息
"""
function MeshingBDY(polygon::Polygon,fn::Function,meshInform::MeshInform)::SingleBdyMesh
    localPolygon=deepcopy(polygon)
    BDYs=GetAllBDYs(localPolygon)#对构成几何的所有边识别边界，找到所有小边界
    #生成所有边界的网格
    SingleBdyLines=Line[]#收集所有边界网格线段
    for poly in BDYs
        append!(SingleBdyLines,MeshSingleBdy(poly,fn,meshInform))
    end
    #整理网格节点，并更新边界网格线的编号
    mashPoint=Point[]
    for line in SingleBdyLines
        NewPID1=PutPoint(mashPoint,line.p1)
        NewPID2=PutPoint(mashPoint,line.p2)
        if line.PID!=[NewPID1,NewPID2]
            line.PID=[NewPID1,NewPID2]            
        end
    end
    map(((i,x),)->x.id=i,enumerate(mashPoint))
    bdymesh=SingleBdyMesh(mashPoint,SingleBdyLines,localPolygon)
    return bdymesh
end
""" 
生成单边界网格
- 输入：polygon为一个边界中的小多边形，fn为密度函数，meshInform为密度函数参数
- 输出：bdyMesh.Lines为边界网格的线段
"""
function MeshSingleBdy(polygon::Polygon,fn::Function,meshInform::MeshInform)
    poly=GetBdyPlength(polygon)#计算当前多边形中每个节点的参数坐标
    bdyMesh=SingleBdyMesh(Point[],Line[],poly)#初始化边界网格
    sp=poly.Points[1]#从第一个点开始
    push!(bdyMesh.Points,sp)#将第一个点放入网格
    spacing=fn(sp.x,sp.y,meshInform)#计算第一个点的密度
    while true
        newpoint=GetNextPoint(sp,poly,spacing)#获取下一个点
        push!(bdyMesh.Points,newpoint)#将下一个点放入网格
        if getLength(Line(newpoint,poly.Points[end],[],[]))<=1e-6#判断是否到达最后一个点
            break
        end
        sp=newpoint#更新起始点
        spacing=fn(sp.x,sp.y,meshInform)#计算第一个点的密度
    end
    bdyMesh.Points=OptiBdyMesh(poly,bdyMesh.Points,fn,meshInform)#优化网格边界
    #生成线
    for i in 1:length(bdyMesh.Points)-1
        if bdyMesh.Points[i+1]==bdyMesh.Points[1]#判断当前边界是否是个闭合边界
            L=Line(bdyMesh.Points[i],bdyMesh.Points[i+1],[i,1],[])
            deleteat!(bdyMesh.Points,length(bdyMesh.Points))#由于最后一个点与第一个点重合，删除最后一个点
        else       
            L=Line(bdyMesh.Points[i],bdyMesh.Points[i+1],[i,i+1],[])
        end
        #计算内法向
        normal=compute_normal(L.p1, L.p2)
        p1=[L.p1.x,L.p1.y]
        p2=[L.p2.x,L.p2.y]
        nPoint=[L.p1.x+normal[1],L.p1.y+normal[2]]
        if cross_product_2d(p1-nPoint,p2-nPoint)<0
            normal=-normal
        end
        L.fn=normal
        push!(bdyMesh.Lines,L)
    end
    return bdyMesh.Lines
end
"""
计算一条边上的每个点的参数坐标（包含第一个点）
- 输入：poly::Polygon：一条小边界多边形
- 输出：边界中包含的所有点的参数坐标
"""
function GetBdyPlength(poly::Polygon)
    PLength=[]
    for line in poly.Lines
        push!(PLength,getLength(line))
    end
    poly.Plength=accumulate(+, PLength)
    return poly
end
"""
根据参考点和布点密度要求，计算下一个点的坐标
- 输入：P0：参考点坐标；poly：边界多边形；dis：布点密度
- 输出：newPoint：下一个点坐标
"""
function GetNextPoint(P0::Point,poly::Polygon,dis::Float64)::Point
    PLength=0
    lid=0
    for (index,line) in enumerate(poly.Lines)#找到点所处的线段，计算参考点的参数坐标
        if Distance(P0,line)<=1e-6
            lid=index
            PLength+=getLength(Line(P0,line.p1,[],[]) )
            break        
        end
        PLength+=getLength(line)
    end
    
    if lid==0
        throw("the point is not on the polygon!")   
    end
    nextPos=PLength+dis#根据密度函数计算下一个点的参数坐标
    if nextPos>=poly.Plength[end]#判断是否超过了多边形的长度
        if getLength(Line(poly.Lines[end].p2,poly.Lines[1].p1,[],[]))<=1e-6#判断是否为闭合多边形，若是则返回第一个点
            return poly.Lines[1].p1
        else#若不是闭合多边形则返回最后一个点
            return poly.Points[end]
        end
    elseif nextPos<0#若反向取点，越过了多边形的第一个点，则返回第一个点
        return poly.Points[1]
    end
    lid=findfirst(x->x>nextPos,poly.Plength)#找到新点所处的线段
    direction=GetDirection(poly.Lines[lid].p1,poly.Lines[lid].p2)#计算线段方向向量
    if lid==1#若在第一个线段上
        newPoint=Point(poly.Lines[lid].p1.x+direction[1]*nextPos,poly.Lines[lid].p1.y+direction[2]*nextPos,0)#根据新点参数坐标计算新点实际坐标
    else#若在其他线段上
        newPoint=Point(poly.Lines[lid].p1.x+direction[1]*(nextPos-poly.Plength[lid-1]),poly.Lines[lid].p1.y+direction[2]*(nextPos-poly.Plength[lid-1]),0)
    end
    
    return newPoint
end
"""
优化初次生成的边界网格
- 输入：Poly::Polygon：初始多边形；points::Vector{Point}：初次生成的边界网格点；fn::Function：密度函数
- 输出：优化后的网格节点坐标集
"""
function OptiBdyMesh(Poly::Polygon,points::Vector{Point},fn::Function,meshInform::MeshInform)
    if length(points)<3#无法应对封闭曲线的要求
        pts=Point[]
        push!(pts,Poly.Lines[1].p1)
        dis=Poly.Plength[end]/3
        tarLen=dis
        push!(pts,GetNextPoint(Poly.Lines[1].p1,Poly,dis))
        dis=2*Poly.Plength[end]/3
        push!(pts,GetNextPoint(Poly.Lines[1].p1,Poly,dis))
        push!(pts,Poly.Lines[end].p2)
        points=pts        
    else
        dis=[]
        for point in points
            push!(dis,fn(point.x,point.y,meshInform))
        end

        tarLen=mean(dis)
    end

    lastLen=getLength(Line(points[end],points[end-1],[],[]))

    if lastLen/tarLen<0.7
        DivideLen=lastLen/(length(points)-2)           
    else
        return points
    end
    deleteat!(points,length(points)-1)  
    for i in 2:length(points)-1
        modify=GetNextPoint(points[i],Poly,(i-1)*DivideLen)
        points[i]=modify
    end
    return points
end
