# include("./MovingMeshMethod.jl")
include("./movingMesh_init.jl")
##💦💦💦💦整理完整运动网格代码💦💦💦💦
"""
完整运动网格算法
"""
function wholeMovingMesh(meshPoint,meshElement,freeMeshLabel,MoveBDYPoint,fixedBDYPoint,movingPara;Parallel=true)
    meshPoint_init,meshElement_init,u_init,K1_Init,K2_Init,K3_Init=MovingMesh_init(meshPoint,meshElement,freeMeshLabel,MoveBDYPoint,fixedBDYPoint,movingPara,Parallel=Parallel)#扭转弹簧法作为网格预变形算法
    #初始化参量字典构建
    initParams=paramsInit(meshElement,meshElement_init,meshPoint_init,u_init,K1_Init,K2_Init,K3_Init) 

    Points,Meshs=MovingMesh(meshPoint,meshElement,MoveBDYPoint,fixedBDYPoint,movingPara,initParams,Parallel=Parallel)
    return Points,Meshs
end
"""
接收预变形参数，建立参数字典
输入：
- meshElement:初始网格
- u_init:预变形位移
- K1_Init：初始线刚度
- K2_Init：初始扭转刚度
- K3_Init：初始面积刚度
"""
function paramsDict(meshElement,meshPoint_init,allK,allϵ)
    allLine = getAllMeshLine(meshElement)#收集

    #计算初始面积和当前面积
    L_global_avg = mean([getLength(l) for l in allLine])#计算所有三角形的边长的平均值（α）
    S0_global = [calculateTriS(e) for e in meshElement]#初始面积（γ）    
    θ0=30#(临界夹角，角度制)（β）
    δ=[max(mean(allϵ[1]),1e-8),max(mean(allϵ[2]),1e-8),max(mean(allϵ[3]),1e-8)]#正则化参数
    # 创建字典
    Preprocess_Dict = Dict(
        "allLine" => allLine,
        "L_global_avg" => L_global_avg,
        "S0" => S0_global,
        "θ0" => θ0,
        "Point_init" => meshPoint_init,
        "allK" => allK,
        "allϵ" => allϵ,
        "δ" => δ
    )
    return Preprocess_Dict
end
"""
模型参数初始化
输入：
- meshElement:初始网格
- meshElement_init：预变形网格
- u_init:预变形位移
- K1_Init：初始线刚度
- K2_Init：初始扭转刚度
- K3_Init：初始面积刚度
"""
function paramsInit(meshElement,meshElement_init,meshPoint_init,u_init,K1_Init,K2_Init,K3_Init)
    ele_Length=length(meshElement_init)#获取网格数
    collectϵ=zeros(ele_Length)#总能量密度
    collectϵ_linear=zeros(ele_Length)#线能量密度
    collectϵ_angle=zeros(ele_Length)#夹角能量密度
    collectϵ_area=zeros(ele_Length)#面积能量密度
    for (i,m) in enumerate(meshElement_init)
        collectϵ[i],collectϵ_linear[i],collectϵ_angle[i],collectϵ_area[i]=calculateED(m,u_init,K1_Init,K2_Init,K3_Init)
    end
    initParams=paramsDict(meshElement,meshPoint_init,[K1_Init,K2_Init,K3_Init],[collectϵ_linear,collectϵ_angle,collectϵ_area,collectϵ]) 
    return initParams
end


#==========通过文件读取数据================
using DelimitedFiles
pos=normpath(joinpath(@__DIR__, "..", "..", "data"))
node=readdlm(string(pos, "/node.txt"), Float64)#节点坐标
element=readdlm(string(pos, "/element.txt"), Int64)#网格信息
InitPoints=readdlm(string(pos, "/InitPoints.txt"), Float64)#STL节点坐标
#转化为规定的数据结构
node=nodeToPoint(node)
element=elementToMesh(element,node)
InitPoints=nodeToPoint(InitPoints)
#区分两种边界 
bdy=readdlm(string(pos, "/bdy.txt"), Int64)#网格边界
Initbdy=readdlm(string(pos, "/Initbdy.txt"), Int64)#背景网格边界
=================#
