#=============💧变形算法(初始化)=============#
include("../../src/methods/MovingMesh/movingMesh.jl")#加载弹簧法
include("./comper.jl")#加载弹簧法 
include("../../src/methods/MovingMesh/backup/P30N30backup.jl")

#==
可用参数：l=1/(L)^2、θ0=30、ψ_angles[i] = 1 - exp(-(θ/θ0)^2) 、k_torsion = 390.0  
γ=6400*(1+tanh(Se/S0-1))
==#
#初始网格
meshPoint,meshElement=deepcopy(partPoints),deepcopy(partMesh)
#=======单步旋转调试==========#
translation_steps=compute_translation_steps(MoveBDYPoint,Point(1650.0,320.0),-0.54,0.54)#计算P30N30旋转步长
#模型单步旋转几何
movement=translation_steps[1]

tempPoints=[Point(p.x+movement[i,1],p.y+movement[i,2],p.id) for (i,p) in enumerate(MoveBDYPoint)]

tempLine=Line[]
for i in 1:length(tempPoints)
    push!(tempLine,Line(tempPoints[i],tempPoints[i%length(tempPoints)+1]))
end

#🦄J-SPA算法
meshPoint_init,meshElement_init,u_init,K1_Init,K2_Init,K3_Init=MovingMesh_init(meshPoint,meshElement,freeMeshLabel,MoveBDYPoint,fixedBDYPoint,translation_steps[1],Parallel=false)#预变形
initParams=paramsInit(meshElement,meshElement_init,meshPoint_init,u_init,K1_Init,K2_Init,K3_Init)#初始化参量字典构建
Points,Meshs=MovingMesh(meshPoint,meshElement,MoveBDYPoint,fixedBDYPoint,translation_steps[1],initParams,Parallel=false)

#质量计算
Qskewness = CuSkewness(Points,Meshs)
drawTriQuality(Points,Meshs,Qskewness,enlarge=vcat(globalSizeX,globalSizeY),linewidth=0.1,figsize=[3.54,3.54*Ratio],dpi=300,margins=[0.02,0.02,0.98,0.98],showticks=false)
Qskewness = CuSkewness(meshPoint,meshElement)
drawTriQuality(meshPoint,meshElement,Qskewness,enlarge=vcat(globalSizeX,globalSizeY),linewidth=0.1,figsize=[3.54,3.54*Ratio],dpi=300,margins=[0.02,0.02,0.98,0.98],showticks=false)
# -- 对比扭转弹簧
translation_steps=compute_translation_steps(MoveBDYPoint,Point(1650.0,320.0),-0.36,0.36)#“计算P30N30旋转步长
Points,Meshs=MovingMesh_Torsion(meshPoint,meshElement,1,MoveBDYPoint,fixedBDYPoint,translation_steps[1],Parallel=false)

#=========连续运动最大弧度测试===========#
#🦄J-SPA算法
translation_steps=compute_translation_steps(MoveBDYPoint,Point(1650.0,320.0),-1.3,0.01)#计算P30N30旋转步长
p = Progress(length(translation_steps), desc="Moving mesh: ")  
@showprogress for (i,movingPara) in enumerate(translation_steps)
    meshPoint_init,meshElement_init,u_init,K1_Init,K2_Init,K3_Init=MovingMesh_init(meshPoint,meshElement,freeMeshLabel,MoveBDYPoint,fixedBDYPoint,movingPara,Parallel=false)#预变形
    initParams=paramsInit(meshElement,meshElement_init,meshPoint_init,u_init,K1_Init,K2_Init,K3_Init)#初始化参量字典构建
    meshPoint,meshElement=MovingMesh(meshPoint,meshElement,MoveBDYPoint,fixedBDYPoint,movingPara,initParams,Parallel=false)
    if countFlipTri(meshPoint,meshElement)!=0
        println(i)
        break
    end
end#1.9rad(64%)
#=======================后处理========================#
outpath="./result/P30N30"
Points=deepcopy(meshPoint)
Meshs=deepcopy(meshElement)
#======== 绘图 ========#
Color=["#5C565C","#9090C5","#609DBF"]
# -- 初始网格 --
    Ratio = 5/6    #长宽比（高/宽）
    dpi=300
    #全局尺寸
    globalSizeX = [-500.0,2500.0]
    globalYstart=-1000.0
    globalSizeY = [globalYstart,globalYstart+(globalSizeX[2]-globalSizeX[1])*Ratio]
    #局部尺寸
    localSizeX = [1250,2350.0]
    localYstart=-350.0
    localSizeY = [localYstart,localYstart+(localSizeX[2]-localSizeX[1])*Ratio]
    #全局网格
    showWholeMesh(meshPoint,meshElement,color="#5C565C",enlarge=vcat(globalSizeX,globalSizeY),linewidth=0.5,fontsize=8,margins=[0.02,0.02,0.98,0.98],figerSize=[8,8*Ratio],showticks=false,showborder=true,dpi=100)
    plt.savefig(string(outpath, "/P30N30 global mesh",".png"),dpi = 300)
    #局部放大
    showWholeMesh(meshPoint,meshElement,color="#5C565C",enlarge=vcat(localSizeX,localSizeY),linewidth=0.5,fontsize=8,margins=[0.02,0.02,0.98,0.98],figerSize=[8,8*Ratio],showticks=false,showborder=true)
    plt.savefig(string(outpath, "/P30N30 lacal mesh.pdf"), 
            dpi=300,  # PDF用300DPI足够
            bbox_inches="tight",
            format="pdf")
    #旋转位移几何
    plt.figure(figsize=(2.36, 2.36*Ratio),dpi=300)
    DrawLine(tempLine,color="#ecad14",linewidth=1.0,linestyle="-")
    DrawLine(sepBDYLines[4],color="#d84f14",linewidth=1.0,linestyle="-")
    DrawSepBdy(sepBDYLines[1:3],color="#0d72bc",linewidth=1.0,linestyle="-",enlarge=vcat(localSizeX,localSizeY),ticklabel=["x(mm)","y(mm)"],fontsize=8,labelsize=8,margins=[0.02,0.02,0.98,0.98])
    plt.savefig(string(outpath, "/P30N30_deformation.pdf"), 
            dpi=300,  # PDF用300DPI足够
            bbox_inches="tight",
            format="pdf")

# --- 网格旋转 ---
#横纵比
localSizeX = [1383.126759446879,1383.126759446879+1005.5391922693275]
localSizeY = [-372.3774216972513,-372.3774216972513+953.8377515198358]
#局部放大
q=CuSkewness(Points,Meshs)
fig=showTriQuality(Points,Meshs,q,figerSize=[10.14,8.18],enlarge=vcat(localSizeX,localSizeY),fontsize=20,showticks=false,linewidth=0.5,dpi=100,Reversal=false)
Lines=sepBDYLines[3]
p1x,p2x=map(l->l.p1.x,Lines),map(l->l.p2.x,Lines)
p1y,p2y=map(l->l.p1.y,Lines),map(l->l.p2.y,Lines)
# 创建用于传入 plt.plot 的坐标序列
    x_vals = vcat(p1x', p2x', fill(NaN, length(p1x))') |> vec
    y_vals = vcat(p1y', p2y', fill(NaN, length(p1y))') |> vec#为了避免绘制连续的折线，可以在每条线段之间插入一个 NaN 来中断绘图。这是为了告诉 plt.plot 不要将不同线段连接在一起
    plt.plot(x_vals,y_vals,color="blue",linewidth=3.0,linestyle="-.")

# -- 旋转后网格质量 --
@load string(outpath,"/formMesh.jld2") Points
@load string(outpath,"/formMeshPoints.jld2") Meshs
@load string(outpath,"/formMeshQskewness.jld2") q
# Qskewness = CuSkewness(meshPoint,meshElement)
drawTriQuality(Points,Meshs,q,enlarge=vcat(globalSizeX,globalSizeY),linewidth=0.1,figsize=[3.54,3.54*Ratio],dpi=300,margins=[0.02,0.02,0.98,0.98],showticks=false)
                                                                                                                                            
#-- 输出运动后网格结果 --#
outpath="./result/P30N30/"
#输出变形构型
jldsave(string(outpath, "formMesh.jld2"); Points)
jldsave(string(outpath, "formMeshPoints.jld2"); Meshs)
jldsave(string(outpath, "formMeshQskewness.jld2"); q)
# -- 检查是否有翻转三角形 --
countFlipTri(Points,Meshs)
Points,Meshs

plt.savefig(string(outpath, "/P30N30_deformation.pdf"), 
            dpi=300,  # PDF用300DPI足够
            bbox_inches="tight",
            format="pdf")