#=============💧变形算法(初始化)=============#
include("../../src/methods/MovingMesh/movingMesh.jl")#加载弹簧法
include("./comper.jl")#加载弹簧法 
include("../../src/methods/MovingMesh/backup/NACA0012backup.jl")
outpath="./result/naca0012"#结果输出路径
#初始网格
meshPoint,meshElement=deepcopy(partPoints),deepcopy(partMesh)
# --- 初始网格质量分布（偏度） --- 
meshInitQ,fig = getElementQ(meshPoint,meshElement,CuSkewness)
#最佳性能参数：
#线刚度用长度的倒数不是平方
#扭转弹簧参考角度：90，扭转系数150 
#面积能量base系数120
#=======单步旋转测试==========#
    translation_steps=compute_translation_steps(MoveBDYPoint,Point(0.0,0.0),0.11,0.11)#计算NACA0012旋转步长(目前最远1.88)
    movingPara=translation_steps[1]
    #🦄J-SPA算法
    meshPoint_init,meshElement_init,u_init,K1_Init,K2_Init,K3_Init=MovingMesh_init(meshPoint,meshElement,freeMeshLabel,MoveBDYPoint,fixedBDYPoint,movingPara,Parallel=false)#预变形
    #初始化参量字典构建
    initParams=paramsInit(meshElement,meshElement_init,meshPoint_init,u_init,K1_Init,K2_Init,K3_Init)
    Points1,Meshs1=MovingMesh(meshPoint,meshElement,MoveBDYPoint,fixedBDYPoint,movingPara,initParams,Parallel=false)

    #🩸对比扭转弹簧
    Points2,Meshs2=MovingMesh_Torsion(meshPoint,meshElement,1,MoveBDYPoint,fixedBDYPoint,movingPara,Parallel=false)
    # -- 网格质量测试 --
    # -- 偏度 
    Qskewness = CuSkewness(Points1,Meshs1)
    drawTriQuality(Points1,Meshs1,Qskewness,figsize=[8,6],linewidth=0.3)
    # -- q --
    q1,fig1 = getTriOrtho(Points1,Meshs1,enlarge=[-20,18,-20.0,17.0],figerSize=[8,6],showGrid=false)
    q2 ,fig2 = getTriOrtho(Points2,Meshs2,enlarge=[-20,18,-20.0,17.0],figerSize=[8,6],showGrid=false)

    # -- Δq
    Δq1=abs.(q1.-q0)
    Δq2=abs.(q2.-q0)
    figΔq1 = drawSmoothContour(Points1,Meshs1,Δq1,enlarge=[-20,18,-20.0,17.0],Reversal=true)
    figΔq2 = drawSmoothContour(Points2,Meshs2,Δq2,enlarge=[-20,18,-20.0,17.0],Reversal=true)

    # -- Δq/q0
    Δq1q0=Δq1./q0
    Δq2q0=Δq2./q0
    figΔq1q0 = drawSmoothContour(Points1,Meshs1,Δq1q0,enlarge=[-20,18,-20.0,17.0],Reversal=true)
    figΔq2q0 = drawSmoothContour(Points2,Meshs2,Δq2q0,enlarge=[-20,18,-20.0,17.0],Reversal=true)


    # -- 结果输出 --
    outpath="./result/naca0012"
    fig1.savefig(string(outpath, "/current_method_single_rotated",".png"),dpi = 300)
    fig2.savefig(string(outpath, "/JSPA_single_rotated",".png"),dpi = 300)

    figΔq1.savefig(string(outpath, "/current_method_single_rotated_Δq1",".png"),dpi = 300)
    figΔq2.savefig(string(outpath, "/current_method_single_rotated Δq2",".png"),dpi = 300)

    figΔq1q0.savefig(string(outpath, "/current_method_single_rotated_Δq1q0",".png"),dpi = 300)
    figΔq2q0.savefig(string(outpath, "/current_method_single_rotated Δq2q0",".png"),dpi = 300)
#=========单步运动步长连续增加失效网格对比============#
    flipNum=[]
    for i in 1.6:0.05:2.71#扭转弹簧法
        meshPoint,meshElement=deepcopy(partPoints),deepcopy(partMesh)
        translation_steps=compute_translation_steps(MoveBDYPoint,Point(0.0,0.0),i,i)#计算
        Points,Meshs=MovingMesh_Torsion(meshPoint,meshElement,1,MoveBDYPoint,fixedBDYPoint,translation_steps[1],Parallel=false)
        tris=countFlipTri(Points,Meshs)
        push!(flipNum,tris)
    end
    for i in 1.6:0.05:2.71#J-SPA法
        meshPoint,meshElement=deepcopy(partPoints),deepcopy(partMesh)
        translation_steps=compute_translation_steps(MoveBDYPoint,Point(0.0,0.0),i,i)#计算
        
        meshPoint_init,meshElement_init,u_init,K1_Init,K2_Init,K3_Init=MovingMesh_init(meshPoint,meshElement,freeMeshLabel,MoveBDYPoint,fixedBDYPoint,translation_steps[1],Parallel=false)#预变形
        #初始化参量字典构建
        initParams=paramsInit(meshElement,meshElement_init,meshPoint_init,u_init,K1_Init,K2_Init,K3_Init)
        Points,Meshs=MovingMesh(meshPoint,meshElement,MoveBDYPoint,fixedBDYPoint,translation_steps[1],initParams,Parallel=false)

        tris=countFlipTri(Points,Meshs)
        push!(flipNum,tris)
    end
    #计算网格质量分布
    JSPA_naca0012=GetAllTriQ(Points,Meshs,path=outpath,name="JSPA_naca0012")#输出网格质量（地址是相对于GetAllTriQ所处文件夹）
    #测试非法网格
    tris=countFlipTri(Points,Meshs)
    #绘图
    Color=["#9090C5","#609DBF"]
    showWholeMesh(Points,Meshs,color=Color[1],enlarge=[-20,18,-20.0,17.0],linewidth=0.5,fontsize=15)
    #局部放大
    showWholeMesh(Points,Meshs,color=Color[1],enlarge=[-3.5,2.2,-3.2,2.2],linewidth=0.5,fontsize=15)
#===========参数调整测试==========#
#目标：研究三种参数的比重带来的影响
translation_steps=compute_translation_steps(MoveBDYPoint,Point(0.0,0.0),1.8,1.8)#计算NACA0012旋转步长(目前最远1.88)
movingPara=translation_steps[1]
#🦄ours
meshPoint_init,meshElement_init,u_init,K1_Init,K2_Init,K3_Init=MovingMesh_init(meshPoint,meshElement,freeMeshLabel,MoveBDYPoint,fixedBDYPoint,movingPara,Parallel=false)#预变形
#初始化参量字典构建
initParams=paramsInit(meshElement,meshElement_init,meshPoint_init,u_init,K1_Init,K2_Init,K3_Init)
# -- 网格质量计算 --
#154、940
weights = [
    (0.8, 0.1, 0.1), (0.1, 0.8, 0.1), (0.1, 0.1, 0.8),#单项主导
    (0.4, 0.4, 0.2), (0.2, 0.4, 0.4), (0.4, 0.2, 0.4),#两项偏重
    (0.33, 0.33, 0.34),#均衡
    (0.3, 0.5, 0.2),(0.3, 0.2, 0.5)#渐变组合-k2、K3偏重
]

# 循环执行每组组合
flip=[]
QSkewness=[]
meshInfo=[]
for (i, (α, β, γ)) in enumerate(weights)
    meshPoint,meshElement=deepcopy(partPoints),deepcopy(partMesh)
    Points1, Meshs1 = MovingMesh(meshPoint, meshElement, MoveBDYPoint, fixedBDYPoint, movingPara, initParams,Parallel=false, α=α, β=β, γ=γ)
    Qskewness = CuSkewness(Points1, Meshs1)
    push!(flip,countFlipTri(Points1, Meshs1))
    push!(QSkewness,Qskewness)
    push!(meshInfo,(Points1, Meshs1))
    # sleep(0.1)
end
@save string(outpath,"/meshquality/mesh_diffParam.jld2") meshInfo
@save string(outpath,"/meshquality/QSkewness.jld2") QSkewness
#计算Δq
Δqq0=[]
for qs in QSkewness
    push!(Δqq0,(qs.-meshInitQ)./meshInitQ)
end
@save string(outpath,"/meshquality/Δqq0_diffParam.jld2") Δqq0
#============后处理==================#
# -- 输出至matlab --
outpath="./result"
TS_naca0012_flipNum=writedlm(string(outpath, "/TS_naca0012_flipNum.txt"), flipNum)
JSPA_naca0012_flipNum=writedlm(string(outpath, "/JSPA_naca0012_flipNum.txt"), flipNum)
# -- 绘图尺寸计算 --
Ratio = 1    #长宽比（高/宽）
dpi=300
#整图尺寸
globalSizeX = [-180,180]
globalYstart= -180.0
globalSizeY = [globalYstart,globalYstart+(globalSizeX[2]-globalSizeX[1])]
#全局尺寸
globalSizeX = [-20,18]
globalYstart= -20.0
globalSizeY = [globalYstart,globalYstart+(globalSizeX[2]-globalSizeX[1])*Ratio]
#局部尺寸
localSizeX = [-1.9,1.3]
localYstart= -2.2
localSizeY = [localYstart,localYstart+(localSizeX[2]-localSizeX[1])*Ratio]
#======== 绘图 =========#
outpath="./result/naca0012"
Color=["#5C565C","#9090C5","#609DBF"]
# -- 初始网格 --
showWholeMesh(meshPoint,meshElement,color="#5C565C",margins=[0.02,0.02,0.98,0.98],enlarge=vcat(globalSizeX,globalSizeY),linewidth=0.1,figerSize=[2.36,2.36*Ratio],showticks=false,showborder=true,dpi=300)
plt.savefig(string(outpath, "/NACA0012 global mesh.pdf"), 
           dpi=300,  # PDF用300DPI足够
           bbox_inches="tight",
           format="pdf")
#局部放大
showWholeMesh(meshPoint,meshElement,color="#5C565C",margins=[0.02,0.02,0.98,0.98],enlarge=vcat(localSizeX,localSizeY),linewidth=0.1,figerSize=[2.36,2.36*Ratio],showticks=false,showborder=true,dpi=300)
plt.savefig(string(outpath, "/NACA0012 lacal mesh.pdf"), 
           dpi=300,  # PDF用300DPI足够
           bbox_inches="tight",
           format="pdf")

#-- 位移程度几何 --
#模型旋转位置
tempPoints=[Point(p.x+movingPara[i,1],p.y+movingPara[i,2],p.id) for (i,p) in enumerate(MoveBDYPoint)]
tempLine=Line[]
for i in 1:length(tempPoints)
    push!(tempLine,Line(tempPoints[i],tempPoints[i%length(tempPoints)+1]))
end
#绘图
plt.figure(figsize=(2.36, 2.36*Ratio),dpi=300)
DrawLine(tempLine,color="#ecad14",linewidth=1.0,linestyle="-")
DrawSepBdy(sepBDYLines,color="#0d72bc",linewidth=1.0,linestyle="-",enlarge=vcat(localSizeX,localSizeY),ticklabel=["x(mm)","y(mm)"],fontsize=8,labelsize=8,margins=[0.02,0.02,0.98,0.98])
plt.savefig(string(outpath, "/NACA0012_deformation.pdf"), 
           dpi=300,  # PDF用300DPI足够
           bbox_inches="tight",
           format="pdf")
# -- 偏度变化量 --
#读取各种权重下网格反转数量、Skewness网格质量
@load string(outpath,"/meshquality/QSkewness.jld2") QSkewness
@load string(outpath,"/meshquality/Δq_diffParam.jld2") Δq
@load string(outpath,"/meshquality/mesh_diffParam.jld2") meshInfo
 drawTriQuality(meshInfo[1][1],meshInfo[1][2],Δq[1],enlarge=vcat(globalSizeX,globalSizeY),linewidth=0.1,figsize=[2.36,2.36*0.75],dpi=300,margins=[0.02,0.02,0.98,0.98],showticks=false)

for (i,q) in enumerate(Δqq0)
     drawTriQuality(meshInfo[i][1],meshInfo[i][2],q,enlarge=vcat(globalSizeX,globalSizeY),linewidth=0.1,figsize=[2.36,2.36*0.75],dpi=100,margins=[0.02,0.02,0.98,0.98],showticks=false)
    plt.savefig(string(outpath, "/meshquality/Δq-$i.pdf"), 
           dpi=300,  # PDF用300DPI足够
           bbox_inches="tight",
           format="pdf")
           sleep(0.5)
end
