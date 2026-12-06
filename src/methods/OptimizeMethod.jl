#============================
#        网格优化算法        #
用法：
网格优化算法（一）：QL优化
OptimizeGrid,OptimizePoints=QLSmoothMethod(aft.Triangles,aft.Points)
网格优化算法（二）：GETMe方法
OptimizeGrid,OptimizePoints=GETMeMethod(aft.Triangles,aft.Points)
============================#
"""
根据网格信息查找内部点
- 输入：triangles为三角形向量，通常使用aft的Triangles
- 输出：InnerPoint::Vector{Int}内部点的集合
"""
function getInnerPoint(triangles::Vector{MeshUnit})
    triNode = hcat(map(tri -> tri.PID, triangles)...)'#取出所有PID
    bdy=[triNode[:,1] triNode[:,2];triNode[:,1] triNode[:,3];triNode[:,2] triNode[:,3]]#整理为边的形式
    bdy=find_unique_rows(sort!(bdy,dims=2))#找到边界
    bdynode=unique(bdy[:])#获取边界上的点
    allPoint = Set(unique(triNode[:]))#将所有点转化为集合
    bdyPoint = Set(bdynode)#将边界点转化为集合
    InnerPoint = collect(setdiff(allPoint, bdyPoint))#使用setdiff(集合差)找到非边界的点，并用collect将集合转化为数组
    return InnerPoint
end
###########QL smoothing############
"""
QL平滑方法-主函数
-输入：initialGrid::Vector{Triangle}初始网格,initialPoints::Vector{Point}初始点,注意网格中的节点与节点集应该是对应的
-输出：OptimizeGrid::Vector{Triangle}优化后的网格,OptimizePoints::Vector{Point}优化后的点
"""
function QLSmoothMethod(initialGrid::Vector{MeshUnit},initialPoints::Vector{Point})
    OptimizeGrid=deepcopy(initialGrid)
    OptimizePoints=deepcopy(initialPoints)
    foreach(((i, p),) -> (p.id = i), enumerate(OptimizePoints))
    for tri in OptimizeGrid#整理网格节点与节点集对应
        tri.p1.id=findfirst(p->p==tri.p1,OptimizePoints)
        tri.p2.id=findfirst(p->p==tri.p2,OptimizePoints)
        tri.p3.id=findfirst(p->p==tri.p3,OptimizePoints)
        tri.PID=[tri.p1.id,tri.p2.id,tri.p3.id]
    end
    innerPoints=getInnerPoint(OptimizeGrid)#获取所有内部点
    for pointIndex in innerPoints
        p=OptimizePoints[pointIndex]
        OptimizeTri,OptimizeP,triIndex=QLSmoothOnePoint(OptimizeGrid,p)
        OptimizePoints[pointIndex]=OptimizeP
        for (index,value) in enumerate(triIndex)
            OptimizeGrid[value] = OptimizeTri[index]
        end
    end    
    return OptimizeGrid,OptimizePoints
end
"""
QL平滑方法-对一个内部点的位置进行优化
-输出：OptimizeTri::Vector{Triangle}优化后的三角形单元,OptimizeP::Point优化点,triIndex::Vector{Int}优化单元的索引（用于替换）
"""
function QLSmoothOnePoint(initialGrid::Vector{MeshUnit},p1::Point)
    #找到该内部点所在的所有三角形
    triIncludeP,triIndex=getTriIncludePoint(p1,initialGrid)    
    testTri=deepcopy(triIncludeP)
    #计算新点c位置 
    allP1=sum(map(tri -> tri.p1, testTri))
    allP2=sum(map(tri -> tri.p2, testTri))
    allP3=sum(map(tri -> tri.p3, testTri))
    c=(allP1+allP2+allP3-p1*length(testTri))/(2*length(testTri))
    #进一步细化,查找新点周围是否有更优化的点
    λ=[0.9,1.0,1.1]#设置步长,在优化点的前后0.1倍的位置进行搜索，找到更合适的点
    backupP=[]#储存备选点
    backupTri=[]#储存备选三角形
    backupTriα=[]#储存备选三角形的质量
    α=[]#单独计算原网格点周围三角形的质量
    for tri in triIncludeP
        push!(α,αQuality(tri.p1,tri.p2,tri.p3))
    end
    push!(backupP,p1)#储存原始点
    push!(backupTri,testTri)#储存原始点周围三角形
    push!(backupTriα,prod(α)^(1/length(α)))#储存原始点周围三角形的平均质量
    for l in λ
        xλ=p1*(1-l)+c*l#计算新的位置
        xλ.id=p1.id
        push!(backupP,xλ)#储存新的位置
        push!(backupTri,getNewTri(p1,testTri,xλ)[1])#得到基于优化点的周边三角形
        αN=getNewTri(p1,testTri,xλ)[2]#计算优化点所处各个三角形的质量
        push!(backupTriα,prod(αN)^(1/length(αN)))#计算平均质量
    end
    optimize=findmax(backupTriα)#找到最优的位置
    OptimizeTri=backupTri[optimize[2]]#找到最优的三角形
    OptimizeP = backupP[optimize[2]]#找到最优的点
    return OptimizeTri,OptimizeP,triIndex
end
"""
根据三角形三个顶点计算α质量
- 输入p1、p2、p3为三角形的三个顶点
- 输出α质量
"""
function αQuality(p1::Point,p2::Point,p3::Point)
    AB=[p2.x-p1.x,p2.y-p1.y]
    AC=[p3.x-p1.x,p3.y-p1.y]
    CB=[p2.x-p3.x,p2.y-p3.y]
    α=2*sqrt(3)*cross_product_2d(AB,AC)/(norm(AB)^2+norm(AC)^2+norm(CB)^2)
    return norm(α)
end
"""
查找该点所在的所有三角形
- 输入：p1::Point为点，triangles::Vector{Triangle}为三角形向量
- 输出：triIncludeP::Vector{Triangle}为包含该点的所有三角形,triPIndex::Vector{Int}为包含该点的三角形索引
"""
function getTriIncludePoint(p1::Point,triangles::Vector{MeshUnit})
    triNode = hcat(map(tri -> tri.PID, triangles)...)'[:,:]
    ans=findall(triNode.==p1.id)#查找该点所在的所有三角形
    triPIndex = unique([pos[1] for pos in ans])#获得三角形索引
    triIncludeP=triangles[triPIndex]#获得所有包含该点的三角形
    return triIncludeP,triPIndex
end
"""
形成新的三角形
- 输入：p1::Point为点，Tri::Vector{Triangle}为三角形向量，c::Point为新的点
- 输出：αN::Vector{Float64}为新的三角形质量，Tri::Vector{Triangle}为新的三角形
"""
function getNewTri(p1::Point,Tri::Vector{MeshUnit},c::Point)
    testTri=deepcopy(Tri)
    αN=[]
    for tri in testTri
        index=findall(tri.PID.==p1.id)[1]
        if index==1
            tri.p1=c
        elseif index==2
            tri.p2=c
        else
            tri.p3=c
        end
        push!(αN,αQuality(tri.p1,tri.p2,tri.p3))
    end
    return testTri,αN
end
