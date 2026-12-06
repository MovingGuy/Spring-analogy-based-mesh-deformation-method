#=======================================
根据STL文件读取几何信息，并转化为多边形格式
=======================================#
"""
几何识别主函数
- 输入：STL文件地址，例：path="./model"
- 输出：GeoPolygon::Vector{Polygon}几何中包含的所有不重复多边形,domainInfo::Any{Vector{Int64}}构成每个域的多边形索引，例：5-element Vector{Any}:[1][2][3][2, 4][1, 3, 4, 5]
"""
function getDomainBDY(path::String)
    stl_files = [replace(joinpath(path, file), "\\" => "/") for file in readdir(path) if occursin(r"(?i)\.stl$", file)]
    domainL=[]
    for path in stl_files
        bGLines=GetGeo(path)
        push!(domainL,getPolygons(bGLines))#每个几何所包含的多边形
    end
    #识别几何内所有闭合多边形，并储存为域(只记录边界编号)
    GeoPolygon=Polygon[]#收集几何中的所有多边形
    append!(GeoPolygon,domainL[1])#加入第一个域中的所有多边形
    domainInfo=[]#收集建立使用相同边构建的域边界
    for (i,domain) in enumerate(domainL)#遍历所有域
        includeL=Int64[]#收集当前域使用的边的新编号
        for P in domain#遍历当前域的所有多边形
            GeoPolygon,index=PutPoly(GeoPolygon,P)#将新多边形加入并返回该多边形的新索引
            push!(includeL,index)#记录当前边在新多边形中的索引
        end
        push!(domainInfo,includeL)#更新当前域所使用的多边形，实现各个域边界的边相同
    end
    return GeoPolygon,domainInfo
end
# 获取点的坐标，构建点集
function GetGeo(path::String)
    node,mesh= ReadSTL(path)#读取节点和三角形信息
    Points=map((i,r)->Point(r[1],r[2],i), 1:size(node, 1),eachrow(node))#将所有节点转化为Point格式
    oriLines = sort(vcat(mesh[:,1:2],mesh[:,2:3],mesh[:,[3,1]]),dims=2)#构成原几何STL文件的所有线段
    BDYLines=find_unique_rows(oriLines)  #获取所有边界
    Lines=map(r->Line(Points[r[1]],Points[r[2]]),eachrow(BDYLines))
    return Lines
end
#=============
💦划分求解域
=============#
"""
判断是否为最小多边形
- 输入 ：polyInfo多边形的尺寸[xmax,ymax,xmin,ymin],polyInfoMatrix::Matrix{Float64}：所有多边形的尺寸矩阵[xmax,ymax,xmin,ymin]n×4
- 输出：true是最小多边形（内部无其他多边形）
"""
function IfMinPoly(polyInfo,polyInfoMatrix::Matrix{Float64})
    cond1 = polyInfo[1]
    cond2 = polyInfo[2]
    cond3 = polyInfo[3]
    cond4 = polyInfo[4]

    #判断是否为最小多边形
    filtered_rows = polyInfoMatrix[(polyInfoMatrix[:, 1] .< cond1) .& (polyInfoMatrix[:, 2] .< cond2) .& (polyInfoMatrix[:, 3] .> cond3) .& (polyInfoMatrix[:, 4] .> cond4), :]#查找是否内部有多边形
    if size(filtered_rows,1)!=0
        return false
    else
        return true
    end
end
"""
PointInPolygons-多重派发，接收Polygons::Vector{Line}为输入
"""
function PointInPolygons(Polygons::Vector{Line})
    poly=Polygons
    #取出第一条边
    L=poly[1]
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
SDF多重派发，输入改为::Vector{Line}
"""
function SDF(ploy::Vector{Line},point::Point)
    w=0
    markLine=Line(point,Point(1e8,point.y,0),[],[])
    for line in ploy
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
SDF判断并返回交点
- 输入: ploy::Vector{Line}多边形,point::Point判断基点
- 输出: 
"""
function SDFandCrossP(ploy::Vector{Line},point::Point)
    w=0
    markLine=Line(point,Point(1e8,point.y,0),[],[])
    Points=Point[]
    for line in ploy
        if judgeCross(line,markLine)[1]==1#相交且不共线   
            push!(Points,judgeCross(line,markLine)[2])         
           if line.p2.y>line.p1.y
               w=w+1
           elseif line.p2.y<line.p1.y
            w=w-1
           end
        end
    end
    if w!=0
        dis=[]
        for p in Points
            push!(dis,getLength(p,point))
        end
        return Points[argmin(dis)]
    else
        return false
    end
end

"""
获取当前小多边形的外边界
- 输入：collectPoly::Vector{Vector{Line}}几何中所有封闭多边形，minPolyIndex::Vector{Int}最小多边形的索引，testPoint::Point选中最小多边形内部的点
- 输出: outPoly::Vector{Line}本最小多边形的外边界
"""
function getOutPoly(collectPoly,minPolyIndex,testPoint)
    otherPoly = collectPoly[1:end .!= minPolyIndex]
    collectCrossP=Any[fill(0,length(otherPoly))...]
    for (i,p) in enumerate(otherPoly)
        crossP=SDFandCrossP(p,testPoint)
        if typeof(crossP)==Point
            collectCrossP[i]=crossP
        end
    end
    dis=[]
    for p in collectCrossP
        if p!=0
            push!(dis,getLength(p,testPoint))
        else
            push!(dis,1e10)
        end
        
    end
    outPoly=collectPoly[argmin(dis)]
    return outPoly
end
"""
重构多边形边节点索引信息
-说明：根据多边形内外边界，修改封闭多边形节点id与line.PID，仅用于配合foreach(x -> modifyLine(x, length(arrangePoint),length(signleDomain[i])), enumerate(signleDomain[i]))使用
- 输入：index_element::Tuple{Int64, Line}元组类型数据，包含索引号与线段值，lenPoint::Int64为当前点集中点的数量（为了适应多个多边形的情况），lenDomain::Int64域中一个封闭多边形中所包含的线段数量，由于是封闭多边形，因此该值与该多边形节点数量相同
- 输出：修改后的line
"""
function modifyLine(index_element::Tuple{Int64, Line},lenPoint::Int64,lenPoly::Int64)
    index, line = index_element
    new_p1 = Point(line.p1.x, line.p1.y, index+lenPoint)
    new_p2 = Point(line.p2.x, line.p2.y, index%lenPoly+1+lenPoint)
    new_PID= [index+lenPoint,index%lenPoly+1+lenPoint]
    line.p1 = new_p1
    line.p2 = new_p2
    line.PID= new_PID
    return line
end

"""
获取几何中所有多边形的集合(不完善，需手动调整判断结果，不能适应任意形状)
- 功能：加入多边形到集合中，并返回该多边形在集合中的索引
- 输入：Polygons::Vector{Polygon}多边形集合,ploy::输入：Polygons为多边形
- 输出：Polygons::Vector{Polygon}多边形集合，index::Int64输入多边形的编号
"""
function PutPoly(Polygons::Vector{Polygon},poly::Polygon)
    for (i,p) in enumerate(Polygons)
        for l in p.Lines
            if Distance(poly.Points[1],l)<1e-1#证明是同一个多边形
                return Polygons,i
            end
        end
    end
    push!(Polygons,poly)
    return Polygons,length(Polygons)
end
