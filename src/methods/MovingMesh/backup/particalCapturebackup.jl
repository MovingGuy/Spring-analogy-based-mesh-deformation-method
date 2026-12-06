"""
- 输入:
    - Points:Vector{Point} 网格节点
    - completeMesh:Vector{MeshUnit} 网格单元
    - freeMeshLabel::Int64 自由变形域编号
    - MoveBDYIndex::Vector{Int64}运动边界节点编号
    - fixedBDYPoint::Vector{Int64} 固定边界节点编号
    - movingPara:Vector{Float64} 运动参数[x方向运动距离，y方向运动距离]
- 输出:
    - Points:Vector{Point} 运动后的网格节点，Mesh::Vector{MeshUnit}运动后的网格
"""  
function MovingMesh(Points::Vector{Point},Mesh::Vector{MeshUnit},MoveBDYPoint,fixedBDYPoint,movingPara,initParams;Parallel=true)
    #刚度矩阵计算
    K1=AssembleKForLinear(initParams["allLine"],Points,initParams["L_global_avg"])  
    K2=AssembleKForTorsion(Mesh) 
    K3=AssembleKForArea(Mesh,Points,initParams["S0"],initParams["Point_init"])

    K=K1+K2+K3
    
    F=zeros(2*length(Points))#2N个F
    movenode =[point.id for point in MoveBDYPoint]#获取节点id
    outnode =[point.id for point in fixedBDYPoint]#获取节点id

    K,F=AddEssBDYForPanMoving(K,F,outnode,[0,0])
    if Parallel
        K,F=AddEssBDYForPanMoving(K,F,movenode,movingPara)#平移运动边界
    else
        K,F=AddEssBDYForMovingVariable(K,F,movenode,movingPara)#边界任意移动
    end
    u_init=K\F
    #更新网格节点位置
    PS=deepcopy(Points)
    MS=deepcopy(Mesh)
    for p in PS
        indices = findfirst(x -> x == p, PS)
        p.x=p.x+u_init[2*indices-1]
        p.y=p.y+u_init[2*indices]

    end
    #更新网格中所有节点,不检测是否有交叉节点存在
    for ele in MS
        ele.p1=PS[ele.p1.id]
        ele.p2=PS[ele.p2.id]
        ele.p3=PS[ele.p3.id]
    end
    return PS,MS
end
"""
以线为单位组装刚度矩阵
"""
function AssembleKForLinear(collectLine::Set{Line},Points::Vector{Point},L_global_avg)
    IK=Vector{Int64}()
    JK=Vector{Int64}()
    VK=Vector{Float64}()#稀疏矩阵存储方法
    #按边计算形变
    for line in collectLine
        DOF=line.PID#记录节点在求解域中的序号
        cell=Points[DOF] 
        theK=calculateKForLinear(cell,L_global_avg)#单个线的刚度矩阵4×4  
        IK,JK,VK=AssembleIJBVK(IK,JK,VK,theK,DOF) 
    end
    KG=sparse(IK,JK,VK)#组装稀疏矩阵，VK中是非零项的值，IK，JK是非零项的J,K坐标
    return KG
end
"""
计算线刚度矩阵（4×4）
"""
function calculateKForLinear(seg::Vector{Point},L_global_avg)
    L=getLength(seg[1],seg[2]) 
    α=1.5*tanh(L/L_global_avg)
    l=1/(L/2)^2#计算线段刚度，将线段长度的倒数作为刚度 
    #对二自由度的线段计算单根弹簧刚度矩阵
    K=l * [1 0 -1 0; 0 1 0 -1; -1 0 1 0; 0 -1 0 1]#4*4矩阵
    T=calculateTransformationMatrix(seg)#计算变换矩阵，将轴向坐标映射到全局坐标
    return α*(T' * K * T)#刚度矩阵映射  
end
"""
计算坐标变换矩阵，线局部坐标映射到全局坐标
"""
function calculateTransformationMatrix(seg::Vector{Point})
    # 获取节点坐标
    x1, y1 = seg[1].x, seg[1].y 
    x2, y2 = seg[2].x, seg[2].y 

    # 计算边的方向余弦
    L1 = getLength(seg[1], seg[2])#计算长度

    cosα = (x2 - x1) / L1#cos
    sinα = (y2 - y1) / L1#sin 
 
    # 构造变换矩阵，该矩阵实际上是T的逆矩阵，[U1x，U1y，U2x，U2y]
    return  [
        cosα sinα     0      0;
       -sinα cosα     0      0;
           0      0    cosα sinα;
           0      0   -sinα cosα;
    ]
end
#=============扭转弹簧部分==============#
#方式二：采用按矩阵组装的方式进行扭转刚度矩阵的计算
"""
扭转弹簧刚度矩阵初始化
"""
function AssembleKForTorsion(Mesh::Vector{MeshUnit})
    IK=Vector{Int64}()
    JK=Vector{Int64}()
    VK=Vector{Float64}()#稀疏矩阵存储方法
    #取出所有边
    for tri in Mesh
        DOF=tri.PID 
        #组装K矩阵，使其可以与线弹簧相加
        angles=triangle_angles(tri)
        θ0=60
        k_torsion = 1.5
        # 计算三个角度的贡献
        ψ_angles = zeros(3)
        for (i, θ) in enumerate(angles)
            ψ_angles[i] = 1 - exp(-(θ/θ0)^2)
        end
        ψ_combined = k_torsion*mean(ψ_angles) 
        TorsionK=ψ_combined*calculateKForTorsion(tri)
        IK,JK,VK=AssembleIJBVK(IK,JK,VK,TorsionK,DOF) 
    end
    KG=sparse(IK,JK,VK)#组装稀疏矩阵，VK中是非零项的值，IK，JK是非零项的J,K坐标
    return KG
end
"""
计算单个三角形网格的扭转刚度矩阵
- 输入：tri::MeshUnit参与计算的三角形,localPoints::Vector{Point}节点集
- 输出：K扭转弹簧的刚度矩阵6*6
"""
function calculateKForTorsion(tri::MeshUnit)
    TriPoints=[tri.p1,tri.p2,tri.p3]
    Params=[]
    for point in TriPoints#遍历三角形的三个点i,j,k
        otherPs=filter(p->p!=point,TriPoints)#找到除当前点的另外两个点
        append!(Params,[p-point for p in otherPs])#获得顺序为ij,ik,ji,jk,ki,kj 
    end 
    edgeLength=[getLength(TriPoints[1],TriPoints[2]),getLength(TriPoints[2],TriPoints[3]),getLength(TriPoints[3],TriPoints[1])]#计算三个边的边长 
    Rc=[edgeLength[1],edgeLength[3],edgeLength[1],edgeLength[2],edgeLength[3],edgeLength[2]].^2
    #形成旋转增量矩阵
    a=[p.x for p in Params]
    b=[p.y for p in Params]
    a=a./Rc
    b=b./Rc 
    Rijk=[b[2]-b[1] a[1]-a[2] b[1] -a[1] -b[2] a[2];
    -b[3] a[3] b[3]-b[4] a[4]-a[3] b[4] -a[4];
    b[5] -a[5] -b[6] a[6] b[6]-b[5] a[5]-a[6]]
    
    C=calculateTorStiff(edgeLength,TriPoints)# 扭转系数

    K=Rijk'*C*Rijk
    return K
end
"""
计算三角形三点扭转刚度
输入：edgeLength三角形三边边长
"""
function calculateTorStiff(edgeLength,localPoints::Vector{Point})
    l1,l2,l3=edgeLength[1],edgeLength[2],edgeLength[3]
    S=(calculateTriS(localPoints[1],localPoints[2],localPoints[3]))^2
    #计算扭转弹簧刚度
    Ci=(l1^2+l3^2)/(4*S) 
    Cj=(l1^2+l2^2)/(4*S)
    Ck=(l2^2+l3^2)/(4*S)
    
    C=[Ci 0 0;0 Cj 0;0 0 Ck]
    return C
end
#===================面积能量部分=====================#
""""
面积能量刚度矩阵初始化
"""
function AssembleKForArea(Mesh::Vector{MeshUnit},Points::Vector{Point},initMeshElementS,point_init)
    IK=Vector{Int64}()
    JK=Vector{Int64}()
    VK=Vector{Float64}()#稀疏矩阵存储方法
    for (i,tri) in enumerate(Mesh)
        DOF=tri.PID
        cell=Points[DOF]#获取构成网格的点
        cell_init=point_init[DOF]
        A0=initMeshElementS[i]#获取初始网格面积 
        theK=calculateKForArea(cell,A0,cell_init) 
        IK,JK,VK=AssembleIJBVK(IK,JK,VK,theK,DOF)
    end
    KG=sparse(IK,JK,VK)#组装稀疏矩阵，VK中是非零项的值，IK，JK是非零项的J,K坐标
    return KG
end
"""
计算单个三角形的面积能量矩阵
输入：
- cell：网格节点
- S0：初始网格面积
- Sref：整体参考面积（基于初始网格）
"""
function calculateKForArea(cell::Vector{Point}, S0,preCell)
    xi, yi = cell[1].x,cell[1].y
    xj, yj = cell[2].x,cell[2].y
    xk, yk = cell[3].x,cell[3].y
    ∇det_J = [yj - yk, xk - xj,yk - yi,xi - xk , yi - yj , xj - xi]
    Se=calculateTriS(cell[1],cell[2],cell[3])  
    γ =1.0 * (1 + tanh(5*(Se/S0 - 1)))
    #面积梯度
    ∇S=0.5*∇det_J#依据初始网格计算的面积梯度
    #计算基础刚度   
    K_area =γ*(∇S * ∇S')/((S0/2)^2) 
    #====惩罚项计算=====#
    #预变形单元测试
    TriState,pre_∇det_J =check_triangle_flip(preCell,cell)
    Δ∇ = pre_∇det_J - ∇det_J
    Δ∇_norm = norm(Δ∇) / (S0 + 1e-8)
    w = 1 / (1 + exp(-5*(Se/S0 - 1)))
    hybrid_∇det_J = w*pre_∇det_J + (1-w)*∇det_J
    κ_base = 2.0 * γ
    κ = κ_base * (1 + tanh(Δ∇_norm * 2))
    
    # 组装面积刚度矩阵
    if TriState==:flipped#翻转
        K_area += 1.0e-2 * κ * (hybrid_∇det_J * hybrid_∇det_J')
    elseif  TriState==:degenerate
        K_area += 5e-3 * κ * (hybrid_∇det_J * hybrid_∇det_J')
    elseif TriState == :recovering
        K_area += 0.1 * κ_base * (∇det_J * ∇det_J')
    end
    # 正则化处理
    K_area += 1e-8 * I  # 防止奇异
    return  K_area # 组合一阶和二阶项
end

#====================辅助函数====================#
    """""
    根据初始位移计算单个三角形单元总能量密度
    """
    function calculateED(m::MeshUnit,u::Vector{Float64},K1,K2,K3)
        #取出本单元对应的位移向量
        DOI=m.PID
        #按顺序获取全局矩阵中的行和列
        global_cor=vcat([[2*id-1,2*id] for id in DOI]...)
        ulocal=u[global_cor]#按照[u1,v1,u2,v2,u3,v3]排序
        #取出单元的刚度矩阵
        num=size(global_cor,1)
        Klinear_local=zeros(num,num)#线弹簧刚度
        Ktor_local=zeros(num,num)#夹角能量刚度
        Karea_local=zeros(num,num)#面积能量刚度
        for i in 1:num#由初始刚度矩阵取出当前单元对应的刚度
            for j in 1:num
                Klinear_local[i,j]=K1[global_cor[i],global_cor[j]]
                Ktor_local[i,j]=K2[global_cor[i],global_cor[j]]
                Karea_local[i,j]=K3[global_cor[i],global_cor[j]]
            end
        end
        #计算单元面积 
        Stri=calculateTriS(m)
        #计算单元能量密度
        ϵ_linear=0.5*ulocal'*Klinear_local*ulocal#线弹簧能量
        ϵ_angle=0.5*ulocal'*Ktor_local*ulocal#角度能量
        ϵ_area=0.5*ulocal'*Karea_local*ulocal#面积能量
        ϵTotal=(ϵ_linear+ϵ_angle+ϵ_area)/Stri#总能量密度
        return ϵTotal,ϵ_linear/Stri,ϵ_angle/Stri,ϵ_area/Stri#能量归一化
    end
    #本质边界条件
    """
    施加平移运动边界条件
    BDY为边界节点号
    """
    function AddEssBDYForPanMoving(K,F,BDY,q)#添加本质边界条件  
        # 预计算索引和边界值
        dofs_1 = [2a - 1 for a in BDY]  # 自由度 1
        dofs_2 = [2a for a in BDY]      # 自由度 2
        values_1 = fill(q[1], length(dofs_1))
        values_2 = fill(q[2], length(dofs_2))

        # 批量修改
        for i in 1:length(dofs_1)
            K[dofs_1[i], :] .= 0
            K[dofs_1[i], dofs_1[i]] = 1
            F[dofs_1[i]] = values_1[i]

            K[dofs_2[i], :] .= 0
            K[dofs_2[i], dofs_2[i]] = 1
            F[dofs_2[i]] = values_2[i]
        end
        return K,F
    end

    function AddEssBDYForMovingVariable(K, F, BDY, q)
        """
        添加本质边界条件，允许对不同的点施加不同的位移值
        - K: 系统刚度矩阵
        - F: 系统载荷向量
        - BDY: 边界节点集合（点索引）
        - q: 每个点的位移值集合，形状为 (N, 2)，其中 N 是 BDY 的长度，第一列为 x 方向，第二列为 y 方向

        返回：更新后的刚度矩阵 K 和载荷向量 F
        """
        # 预计算索引和边界值
        dofs_1 = [2a - 1 for a in BDY]  # 自由度 1（x 方向）
        dofs_2 = [2a for a in BDY]      # 自由度 2（y 方向）
        values_1 = [q[i, 1] for i in 1:length(BDY)]  # 每个点的 x 方向位移值
        values_2 = [q[i, 2] for i in 1:length(BDY)]  # 每个点的 y 方向位移值

        # 批量修改
        for i in 1:length(BDY)
            # 修改 x 方向
            K[dofs_1[i], :] .= 0
            K[dofs_1[i], dofs_1[i]] = 1
            F[dofs_1[i]] = values_1[i]

            # 修改 y 方向
            K[dofs_2[i], :] .= 0
            K[dofs_2[i], dofs_2[i]] = 1
            F[dofs_2[i]] = values_2[i]
        end

        return K, F
    end
    #=========矩阵组装==========#
    "矩阵组装"
    function AssembleIJBVK(IK,JK,VK,ke,DOF)
        num=size(ke)
        for i=1:num[1]
            for  j=1:num[2]
            ii=(i - 1) ÷ 2 + 1#计算节点在矩阵中的位置
            jj=(j - 1) ÷ 2 + 1
            yux=rem(i,2)#区分x,y的位置
            yuy=rem(j,2) 
            IK=append!(IK,DOF[ii]*2-yux) #在末尾增加DOF
            JK=append!(JK,DOF[jj]*2-yuy)
            VK=append!(VK,ke[i,j]) 
            end
        end
        return IK,JK,VK
    end
    #=======工具函数=======#
    """
    获取网格中的所有边
    """
    function getAllMeshLine(Mesh::Vector{MeshUnit})
        collectLine = Set{Line}()#采用set减少in判断的消耗
        for tri in Mesh 
            push!(collectLine, Line(tri.p1, tri.p2))
            push!(collectLine, Line(tri.p2, tri.p3))
            push!(collectLine, Line(tri.p3, tri.p1))
        end
        return collectLine
    end
