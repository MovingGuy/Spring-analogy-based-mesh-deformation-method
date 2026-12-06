#===============💧数据输出=================#
"""
计算网格质量并储存为文件用于MATLAB绘图
- 输入：Points网格节点，mesh网格，path储存文件地址，name文件名
- 输出：返回网格质量，并写入为文件
- 用法示例：
NewSpringQ=GetAllTriQ(Points,Meshs,path=outpath,name="NewSpringQ")#输出网格质量
showWholeMesh(Points,Meshs,"NewSpring")#显示网格
"""
function GetAllTriQ(Points::Vector{Point},mesh::Union{Vector{Triangle},Vector{MeshUnit}};path="./",name = "output")
    triQuality=[]
    for tri in mesh
        PID=tri.PID
        push!(triQuality,TriangleQuality(Points[PID[1]],Points[PID[2]],Points[PID[3]]))
    end
    if path!="./"
        fullPath = "$(path)/$(name).txt"
        writedlm(fullPath, triQuality)
    end
    return triQuality
end

"""
计算网格的平均网格质量、低质量网格数，低质量网格占比
- 注：低质量网格的含义是较运动前网格质量降低50%以上的
- 输出：meanQuality新网格平均质量,LowQnumRatio低质量网格数量占比,lowQAreaRatio低质量网格面积占比
"""
function AllTriQEva(Points::Vector{Point},mesh::Union{Vector{Triangle},Vector{MeshUnit}},oldPoints::Vector{Point},oldmesh::Union{Vector{Triangle},Vector{MeshUnit}})
    meshlength=length(oldmesh)
    triQuality=[]#计算新网格质量
    for tri in mesh
        PID=tri.PID 
        push!(triQuality,TriangleQuality(Points[PID[1]],Points[PID[2]],Points[PID[3]]))
    end
    meanQuality=mean(triQuality)#计算平均网格质量

    LowQnum=length(filter(q->q<0.8,triQuality))#计算低质量网格数
    LowQnumRatio=LowQnum/meshlength#计算低质量网格数量比

    lowQIndex=findall(q->q<0.8,triQuality)#获取所有运动后低质量网格的索引
    meshS=[]#计算所有网格面积
    for tri in oldmesh
        push!(meshS,calculateTriS(tri.p1,tri.p2,tri.p3))
    end
    geoArea=sum(meshS)#计算几何面积

    lowQArea=sum(meshS[lowQIndex])#计算低质量三角形面积

    lowQAreaRatio=lowQArea/geoArea#计算低质量三角形面积占比
    return meanQuality,LowQnumRatio,lowQAreaRatio
end
"""
网格变形能力测试
"""
function DeformAblityTest(oldPoints::Vector{Point},oldmesh::Union{Vector{Triangle},Vector{MeshUnit}},DeformFn::Function,freeMeshLabel,MoveBDYIndex,outBDYIndex)
    Q=[]
    LQNR=[]
    LQAR=[]
    badPointNum=[]
    for m in 1:0.5:8
        tempPoints=deepcopy(oldPoints)
        tempMeshs=deepcopy(oldmesh)
        if num_args(DeformFn)==6
            Points,Meshs,badPoint=DeformFn(tempPoints,tempMeshs,freeMeshLabel,MoveBDYIndex,outBDYIndex,[m,m]);
        else
            Points,Meshs,badPoint=DeformFn(tempPoints,tempMeshs,assignMeshLabel,[m,m])
        end
        
        #🥞输出
        meanQuality,LowQnumRatio,lowQAreaRatio=AllTriQEva(Points,Meshs,completePoints,completeMesh)
        push!(Q,meanQuality)
        push!(LQNR,LowQnumRatio)
        push!(LQAR,lowQAreaRatio)
        push!(badPointNum,length(badPoint))
    end
    axis=collect(1:0.5:8)
    return axis,Q,LQNR,LQAR,badPointNum
end

#===================🧰工具函数=======================#
"""
检测函数具有多少个参数
"""
function num_args(f::Function)
    return length(first(methods(f)).sig.parameters) - 1
end