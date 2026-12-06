#############################
#       各算法共用函数       #
#############################
##💦💦获取所有多边形，整理为内边界顺时针旋转，外边界逆时针旋转💦💦
"""
将边界线段转化为多边形
- 输入：Lines为几何中包含的所有边
- 输出：几何中包含的所有闭合多边形，区分内外边界,Points中储存内外多边形所有的点，且内外多边形线的PID按照Points的索引编号
"""
function getPolygons(Lines::Vector{Line})
    Polygons=Polygon[]
    flag=zeros(length(Lines))
    CollectPID=hcat([l.PID for l in Lines]...)'
    Poly=Polygon(Point[],Line[],[])#初始化第一个多边形
    selectIndex=findfirst(x->x==0,flag)
    L=Lines[selectIndex]#取出第一条可用的边作为起点
    flag[selectIndex]=1
    push!(Poly.Lines,L)#将第一条边加入多边形
    aimIndex=Poly.Lines[end].PID[2]
    while true
        nextLineIndex=findfirst((i -> (aimIndex in CollectPID[i, :] && flag[i] != 1)),1:size(CollectPID, 1))
        if !isnothing(nextLineIndex)
            nextLine=Lines[nextLineIndex]
            if findfirst(i->i==aimIndex,nextLine.PID) ==2
                nextLine=Line(nextLine.p2,nextLine.p1)
            end
            push!(Poly.Lines,nextLine)
            flag[nextLineIndex]=1
            aimIndex=filter(i->i!=aimIndex,nextLine.PID)[1]
        else
            Poly=arrangePoly(Poly)
            Poly.Points=[l.p2 for l in Poly.Lines]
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
            push!(Polygons,Poly)
            if all(x -> x == 1, flag)
                break
            end
            Poly=Polygon(Point[],Line[],[])#初始化第一个多边形
            selectIndex=findfirst(x->x==0,flag)
            L=Lines[selectIndex]#取出第一条可用的边作为起点
            flag[selectIndex]=1
            push!(Poly.Lines,L)#将第一条边加入多边形
            aimIndex=Poly.Lines[end].PID[2]
        end
    end
    return Polygons
end


function arrangePoly(ploy::Polygon)
    #判断是否为逆时针
    #找到一个内部点
    while true
        InnerPoint=PointInPolygons(ploy)
        #找到距离内部点最近的边
        chioceLine=MostCloseLine(ploy,InnerPoint)[1]
        #判断多边形是否为逆时针
        if JudgeDirection(InnerPoint,chioceLine)==1#逆时针
            return ploy
        elseif JudgeDirection(InnerPoint,chioceLine)==2#顺时针
            ploy.Lines=reverseLine(ploy.Lines)
            return ploy
        elseif JudgeDirection(InnerPoint,chioceLine)==0#取点在边上
            ploy=AdjustPloy(ploy)
        end
    end
end

"""
找到一个边相邻的所有边-getPolygons子函数
- 输入：Lines当前剩余边的集合；L当前选取的边
- 输出：id为与当前边相邻的边的编号
"""
function findCloseLine(Lines::Vector{Line},L::Line,currentLines::Vector{Line})
    id=Int[]
    currentNodeIndex=hcat(map(x->x.PID,currentLines)...)[:]#查找点已经出现的次数 
    backupline=Int[]
    flag=0
    for i in 1:length(Lines)
        if length(intersect(L.PID,Lines[i].PID))>0#判断是否与当前边有交点
            if count(x->x==Lines[i].PID[1],currentNodeIndex)!=2&&count(x->x==Lines[i].PID[2],currentNodeIndex)!=2#
                push!(id,i)
                flag=1
            else
                if count(x->x==Lines[i].PID[1],currentNodeIndex)==2
                    flag=Lines[i].PID[1]
                elseif count(x->x==Lines[i].PID[2],currentNodeIndex)==2
                    flag=Lines[i].PID[2]
                end
                push!(backupline,i)
            end
            
        end
    end
    if length(id)>0
        return id,1
    elseif length(backupline)>0
        return backupline,flag
    else
        return id,1
    end
end
"""
将边的连接方向反向-getPolygons子函数
- 输入：lines为构成多边形的边
- 输出：节点反向排序的多边形
"""
function reverseLine(lines::Vector{Line})
    for line in lines
        line.PID=reverse(line.PID)
        line.p1,line.p2=line.p2,line.p1
    end
    lines=reverse(lines)
    return lines    
end
"""
使多边形首尾相连且逆时针排序-getPolygons子函数
- 输入：ploy：找到的一个闭合多边形
- 无返回值，使输入的多边形中的线段首尾相连，且逆时针排序
"""
function OrderPoly(ploy::Polygon)
    #将边界首尾相连
    for i in 1:length(ploy.Lines)-1
        if ploy.Lines[i].PID[2]!=ploy.Lines[i+1].PID[1]
            if ploy.Lines[i].PID[2]==ploy.Lines[i+1].PID[2]
                ploy.Lines[i+1].PID=reverse(ploy.Lines[i+1].PID)
                ploy.Lines[i+1].p1,ploy.Lines[i+1].p2=ploy.Lines[i+1].p2,ploy.Lines[i+1].p1
            elseif ploy.Lines[i].PID[1]==ploy.Lines[i+1].PID[1]
                ploy.Lines[i].PID=reverse(ploy.Lines[i].PID)
                ploy.Lines[i].p1,ploy.Lines[i].p2=ploy.Lines[i].p2,ploy.Lines[i].p1
            elseif ploy.Lines[i].PID[1]==ploy.Lines[i+1].PID[2]
                ploy.Lines[i].PID=reverse(ploy.Lines[i].PID)
                ploy.Lines[i+1].PID=reverse(ploy.Lines[i+1].PID)
                ploy.Lines[i].p1,ploy.Lines[i].p2=ploy.Lines[i].p2,ploy.Lines[i].p1
                ploy.Lines[i+1].p1,ploy.Lines[i+1].p2=ploy.Lines[i+1].p2,ploy.Lines[i+1].p1
            end
        end        
    end
    #判断是否为逆时针
    #找到一个内部点
    while true
        InnerPoint=PointInPolygons(ploy)
        #找到距离内部点最近的边
        chioceLine=MostCloseLine(ploy,InnerPoint)[1]
        #判断多边形是否为逆时针
        if JudgeDirection(InnerPoint,chioceLine)==1#逆时针
            break
        elseif JudgeDirection(InnerPoint,chioceLine)==2#顺时针
            ploy.Lines=reverseLine(ploy.Lines)
            break
        elseif JudgeDirection(InnerPoint,chioceLine)==0#取点在边上
            ploy=AdjustPloy(ploy)
        end
    end
end
"""
OrderPoly-子函数
在多边形中找到一个内部点
- 输入：Polygons为多边形集
- 输出：多边形内部的一个点
"""
function PointInPolygons(Polygons::Polygon)
    poly=Polygons
    #取出第一条边
    L=poly.Lines[1]
    fn=compute_normal(L.p1, L.p2)
    #在法向方向上取一个点    
    scale=1#缩放系数
    #判断是否在多边形内,直到找到一个在多边形内的点为止
    while true
        P1=Point((L.p1.x+L.p2.x)/2+scale*fn[1],(L.p1.y+L.p2.y)/2+scale*fn[2],0)
        P2=Point((L.p1.x+L.p2.x)/2-scale*fn[1],(L.p1.y+L.p2.y)/2-scale*fn[2],0)
        if !SDF(poly,P1)&&!SDF(poly,P2)#如果两个方向上均不在多边形内
            scale=scale*0.7
        elseif SDF(poly,P1)
            return P1
        elseif SDF(poly,P2)
            return P2
        end 
    end
end

"""
OrderPoly-子函数
判断多边形边节点方向
- 输入：point为多边形内部点,line为距离内部点最近的线段
- 输出：0代表线段共线，1为逆时针方向，2为顺时针方向
"""
function JudgeDirection(point::Point,line::Line)
    PA=[line.p1.x-point.x,line.p1.y-point.y]
    PB=[line.p2.x-point.x,line.p2.y-point.y]
    val=PA[1]*PB[2]-PA[2]*PB[1]
    if val == 0
        return 0  # 线段共线
    elseif val > 0
        return 1  # 逆时针方向
    else
        return 2  # 顺时针方向
    end
end
"""
OrderPoly-子函数
将多边形的第一条边移到最后一条边，目的是便于重新选点
- 输入：ploy为需要修改的多边形
- 输出：将输入的多边形的第一条边移到最后一条边后的多边形
"""
function AdjustPloy(ploy::Polygon)
    ploy=vcat(ploy.Lines[2:end], ploy.Lines[1])
    return ploy
end
"""
OrderPoly-子函数
迎风法判断点是否在几何内部
- 输入：ploy为多边形，point为点
- 输出：true表示在内部，false表示在外部
"""
function SDF(ploy::Polygon,point::Point)
    w=0
    markLine=Line(point,Point(1e8,point.y,0),[],[])
    for line in ploy.Lines
        if judgeCross(line,markLine)[1]==1#相交且不共线            
           if line.p2.y>line.p1.y
               w=w+1
           elseif line.p2.y<line.p1.y
            w=w-1
           end
        end
    end
    if w!=0
        return true
    else
        return false
    end
end

"""
OrderPoly-子函数
找到距离选取的内部点最近的边
- 输入：Polygons为多边形，point为点
- 输出：minLine::Line为最近的边
"""
function MostCloseLine(Polygons::Polygon,point::Point)
    minLine=Polygons.Lines[1]
    minLength=Distance(point,minLine)
    for line in Polygons.Lines
        distance=Distance(point,line)
        if distance<minLength
            minLength=distance
            minLine=line
        end
    end
    return minLine,minLength
end
"""
判断点是否在三角形内（点在三角形边上，视作在三角形内部）
- 输入：Tri为三角形，P为点
- 输出：true表示在内部，false表示在外部
"""
function PInTriangle(Tri::Triangle,P::Point)
    MA=[P.x-Tri.p1.x,P.y-Tri.p1.y]
    MB=[P.x-Tri.p2.x,P.y-Tri.p2.y]
    MC=[P.x-Tri.p3.x,P.y-Tri.p3.y]
    if cross_product_2d(MA,MB)>0&&cross_product_2d(MB,MC)>0&&cross_product_2d(MC,MA)>0
        return true
    end
    if cross_product_2d(MA,MB)<0&&cross_product_2d(MB,MC)<0&&cross_product_2d(MC,MA)<0
        return true        
    end
    if Distance(P,Line(Tri.p1,Tri.p2,[],[]))<=1e-6||Distance(P,Line(Tri.p2,Tri.p3,[],[]))<=1e-6||Distance(P,Line(Tri.p3,Tri.p1,[],[]))<=1e-6
        return true        
    end
    return false    
end
function PInTriangle(Tri::MeshUnit,P::Point)
    MA=[P.x-Tri.p1.x,P.y-Tri.p1.y]
    MB=[P.x-Tri.p2.x,P.y-Tri.p2.y]
    MC=[P.x-Tri.p3.x,P.y-Tri.p3.y]
    if cross_product_2d(MA,MB)>0&&cross_product_2d(MB,MC)>0&&cross_product_2d(MC,MA)>0
        return true
    end
    if cross_product_2d(MA,MB)<0&&cross_product_2d(MB,MC)<0&&cross_product_2d(MC,MA)<0
        return true        
    end
    if Distance(P,Line(Tri.p1,Tri.p2,[],[]))<=1e-6||Distance(P,Line(Tri.p2,Tri.p3,[],[]))<=1e-6||Distance(P,Line(Tri.p3,Tri.p1,[],[]))<=1e-6
        return true        
    end
    return false    
end

"""
密度函数:根据参考多边形确定封闭多边形内部网格尺寸
- 输入：x,y：点坐标；refLines：参考多边形；ρmin：最小密度；ρmax：最大密度，α:密度函数(用于控制)
- 输出：密度值
"""
function fn(x::Float64,y::Float64,refLines::Vector{Line},ρmax,ρmin)
    ρmin,ρmax=convert(Float64, ρmin),convert(Float64, ρmax)#确保最大最小值为浮点型
    sumTop=0
    sumButtom=0
    for l in refLines
        center=(l.p1+l.p2)/2
        flag=0
        testLines=filter(r->r!=l,refLines)
        for t in testLines#判断是否与其他线相交，若相交则不纳入计算
            if judgeCross(Line(Point(x,y),center),t)[1]!=0
                flag=1
                break
            end
        end
        if flag==1
            continue
        end
        ρi=getLength(l)
        ri=(getLength(Point(x,y,0),center)+1e-5)^2
        sumTop=sumTop+(ρi/ri)
        sumButtom=sumButtom+(1/ri)
    end
    ρ=sumTop/sumButtom
    α=1
    ρ=ρ*α
    if ρ>ρmax
        return ρmax
    elseif ρ<ρmin
        return ρmin
    else
        return ρ
    end    
end

function fn(x::Float64,y::Float64,refLines::Set{Front},ρmax,ρmin)
    ρmin,ρmax=convert(Float64, ρmin),convert(Float64, ρmax)#确保最大最小值为浮点型
    sumTop=0
    sumButtom=0
    for l in refLines
        center=(l.p1+l.p2)/2
        flag=0
        testLines=filter(r->r!=l,refLines)
        for t in testLines#判断是否与其他线相交，若相交则不纳入计算
            if judgeCross(Line(Point(x,y),center),t)[1]!=0
                flag=1
                break
            end
        end
        if flag==1
            continue
        end
        ρi=getLength(l)
        ri=(getLength(Point(x,y,0),center)+1e-5)^2
        sumTop=sumTop+(ρi/ri)
        sumButtom=sumButtom+(1/ri)
    end
    ρ=sumTop/sumButtom
    α=1
    ρ=ρ*α
    if ρ>ρmax
        return ρmax
    elseif ρ<ρmin
        return ρmin
    else
        return ρ
    end    
end

"""
获取边界数据
- 输入：BdyMesh::Vector{SingleBdyMesh}或Vector{Polygon}划分好的小边界集
- 输出：bdy::Matrix{Int64}
"""
function getBdyData(BdyMesh::Vector{SingleBdyMesh})
    L=[]#划分后边界
    for (i,bdy) in enumerate(BdyMesh)
        for line in bdy.Lines
            push!(L,vcat(line.PID,i))
        end
    end
    bdy=permutedims(hcat(L...), [2,1])
    return bdy
end
function getBdyData(BdyMesh::Vector{Polygon})
    L=[]#划分后边界
    for bdy in BdyMesh
        for line in bdy.Lines
            push!(L,line.PID)
        end
    end
    bdy=permutedims(hcat(L...), [2,1])
    return bdy
end
function getBdyDataWithIndex(BdyMesh::Vector{Polygon})
    L=[]#划分后边界
    BDY=Line[]
    for (i,bdy) in enumerate(BdyMesh)
        for line in bdy.Lines
            push!(L,vcat(line.PID,i))
            push!(BDY,line)
        end
    end
    bdy=permutedims(hcat(L...), [2,1])
    return  bdy,BDY
end
"""
计算网格质量
- 输入：p1,p2,p3为三角形三个顶点，dFn为密度函数，meshInform为网格信息
- 输出：网格质量,越接近1越好
"""
# 计算三角形质量(使用偏度公式)
function TriangleQuality(p1::Point, p2::Point, p3::Point)    
    # 计算三个角度(转换为角度)
    α,β,γ=triangle_angles(p1,p2,p3)

    # 获取最大和最小角度
    θmax = max(α, β, γ)
    θmin = min(α, β, γ)
    
    # 理想角度(等边三角形为60°)
    θideal = 60.0
    
    # 计算偏度
    Q = max((θmax - θideal)/(180.0 - θideal), (θideal - θmin)/θideal)
    
    # 将质量值归一化到0-1范围(1表示理想单元，0表示退化单元)
    return 1.0 - Q
end
function TriangleQuality(tri::MeshUnit)    
    p1 = tri.p1
    p2 = tri.p2
    p3 = tri.p3
    # 计算三个角度(转换为角度)
    α,β,γ=triangle_angles(p1,p2,p3)

    # 获取最大和最小角度
    θmax = max(α, β, γ)
    θmin = min(α, β, γ)
    
    # 理想角度(等边三角形为60°)
    θideal = 60.0
    
    # 计算偏度
    Q = max((θmax - θideal)/(180.0 - θideal), (θideal - θmin)/θideal)
    
    # 将质量值归一化到0-1范围(1表示理想单元，0表示退化单元)
    return 1.0 - Q
end
# function TriangleQuality(p1::Point,p2::Point,p3::Point)
#     la=getLength(p1,p2)
#     lb=getLength(p2,p3)
#     lc=getLength(p3,p1)
#     p=(la+lb+lc)/2

#     return abs(8*(p-la)*(p-lb)*(p-lc)/(la*lb*lc))
# end