#=
  基于线弹簧–扭转弹簧与有向面积屏障的保向网格变形方法
------------------------------------------------------------------------------
#  按《网格变形技术方案》实现：
#
#      E(q) = E_L(q) + E_T(q) + E_A(q)
#
#      E_L = Σ_e  μ A_e^0 c_L / 6  Σ_{a∈∂e} ((l_a - l_a^0)/l_a^0)^2
#      E_T = Σ_e  μ A_e^0 c_T / 6  Σ_{m=1}^3 (θ_m - θ_m^0)^2
#      E_A = Σ_e  μ c_A A_e^0 Φ(J_e),      J_e = A_e / A_e^0
#
#      Φ(J) = 0,                    J ≥ Jc
#             (Jc-J)^4/(J-Jmin)^2,  Jmin < J < Jc
#             +∞,                   J ≤ Jmin
#
#  求解方式：Newton 型迭代 + 保向线搜索。
#  - 残量 r = ∇E，切线 K = ∇²E 均由解析式严格给出；
#  - 每个物理步内可按需细分为若干“边界位移子步”；
#  - 每个子步用 Newton 迭代求平衡，线搜索同时保证：
#        ① 所有单元 J_e > Jmin（保向）；
#        ② 总能量满足 Armijo 下降条件。
#
#  说明：本文件不修改旧的 MovingMesh 方法，旧方法仍可作为对比基线。
=#

using LinearAlgebra
using SparseArrays
using Pardiso

#------------------------------------------------------------------------------
#  参数
#------------------------------------------------------------------------------
Base.@kwdef mutable struct BarrierMeshOptions
    # 能量尺度与权重
    μ::Float64   = 1.0     # 统一二维能量尺度
    cL::Float64  = 1.0     # 线弹簧无量纲权重
    cT::Float64  = 1.0     # 扭转弹簧无量纲权重
    cA::Float64  = 1.0     # 面积屏障无量纲强度

    # 面积屏障参数
    Jc::Float64   = 0.5    # 屏障激活阈值
    Jmin::Float64 = 0.05   # 严格下界（理论上不可穿越）
    Jstop::Float64 = 0.10  # 线搜索实际使用的保守下界：Jmin < Jstop < Jc

    # Newton 迭代
    maxNewton::Int = 40
    tolR::Float64  = 1e-5  # 相对残量收敛容差
    tolq::Float64  = 1e-10 # 位移增量相对收敛容差

    # 保向线搜索
    ηsafe::Float64  = 0.9   # 相对可行步长的安全系数
    armijo::Float64 = 1e-4  # Armijo 下降系数
    maxLineSearch::Int = 40

    # 线性求解正则化
    reg0::Float64       = 1e-10  # 初始正则化系数（相对 K 的对角量级）
    maxRegAttempts::Int = 14     # 正则化放大次数

    # 自适应边界位移子步
    maxSteps::Int = 20000      # 自适应连续求解允许的最大子步数
    minStep::Float64 = 1 / 16384  # 最小边界位移子步（占整个物理步的比例）

    verbose::Bool = true
end

function _checkBarrierOptions(opts::BarrierMeshOptions)
    (0.0 < opts.Jmin < opts.Jstop < opts.Jc < 1.0) || error(
        "屏障参数必须满足 0 < Jmin < Jstop < Jc < 1，当前为 " *
        "Jmin=$(opts.Jmin), Jstop=$(opts.Jstop), Jc=$(opts.Jc)")
    (opts.cA ≥ 0 && opts.cL ≥ 0 && opts.cT ≥ 0 && opts.μ > 0) ||
        error("能量权重必须非负，μ 必须为正")
    return nothing
end

# 当前状态已落入屏障不可行区时抛出，用于触发更小的边界子步
struct BarrierInfeasible <: Exception
    elem::Int
    J::Float64
end
Base.showerror(io::IO, e::BarrierInfeasible) =
    print(io, "单元 $(e.elem) 的有向面积比 J=$(e.J) ≤ Jmin，需要减小边界位移子步")

#------------------------------------------------------------------------------
#  网格预计算数据
#------------------------------------------------------------------------------
struct BarrierMeshData
    Points::Vector{Point}      # 当前（输入）节点
    Mesh::Vector{MeshUnit}     # 变形域单元
    nNode::Int
    ne::Int
    idxOfId::Vector{Int}       # 节点 id -> 点集索引
    gdofs::Matrix{Int}         # 6×ne 局部自由度对应的全局自由度编号
    Xe::Matrix{Float64}        # 6×ne 单元初始坐标 [x1,y1,x2,y2,x3,y3]
    A0::Vector{Float64}        # 单元初始有向面积（正）
    l0::Matrix{Float64}        # 3×ne 初始边长，边顺序 (1,2),(2,3),(3,1)
    θ0::Matrix{Float64}        # 3×ne 初始内角（弧度），顶点顺序 1,2,3
end

# 有向面积（逆时针为正）
@inline _signedArea(x1, y1, x2, y2, x3, y3) =
    0.5 * ((x2 - x1) * (y3 - y1) - (x3 - x1) * (y2 - y1))

# 顶点 m 处的内角（以 m 为顶点，j、k 为按逆时针顺序的相邻顶点）
@inline function _angleAt(xm, ym, xj, yj, xk, yk)
    ax = xj - xm; ay = yj - ym
    bx = xk - xm; by = yk - ym
    return atan(ax * by - ay * bx, ax * bx + ay * by)
end

"""
构建屏障法所需的初始几何数据。

注意：
- 按技术方案要求保证初始网格一致正向（A0>0）。若某单元为负向，
  自动交换局部顶点 2、3 并给出警告（仅影响单元自身拓扑方向）。
- 单元 PID 为点集索引；节点 Point.id 可以与其索引不同，内部统一通过
  idxOfId 映射边界点。
"""
function buildBarrierMeshData(Points::Vector{Point}, Mesh::Vector{MeshUnit},
                              freeMeshLabel::Integer=1)
    DeformMesh = filter(t -> t.did == freeMeshLabel, Mesh)
    isempty(DeformMesh) && error("未找到 did=$(freeMeshLabel) 的变形域单元")

    nNode = length(Points)
    ne = length(DeformMesh)

    idxOfId = zeros(Int, nNode + 1)
    for (i, p) in enumerate(Points)
        (1 <= p.id <= nNode) || error("节点 id=$(p.id) 超出 1:$nNode")
        idxOfId[p.id] = i
    end

    gdofs = Matrix{Int}(undef, 6, ne)
    Xe = Matrix{Float64}(undef, 6, ne)
    A0 = Vector{Float64}(undef, ne)
    l0 = Matrix{Float64}(undef, 3, ne)
    θ0 = Matrix{Float64}(undef, 3, ne)

    nFixed = 0
    for (e, tri) in enumerate(DeformMesh)
        i1, i2, i3 = tri.PID[1], tri.PID[2], tri.PID[3]
        x1, y1 = Points[i1].x, Points[i1].y
        x2, y2 = Points[i2].x, Points[i2].y
        x3, y3 = Points[i3].x, Points[i3].y

        A = _signedArea(x1, y1, x2, y2, x3, y3)
        if A < 0
            # 自动调整为逆时针，保证 A0>0
            tri.p2, tri.p3 = tri.p3, tri.p2
            tri.PID[2], tri.PID[3] = tri.PID[3], tri.PID[2]
            i2, i3 = i3, i2
            x2, y2, x3, y3 = x3, y3, x2, y2
            A = -A
            nFixed += 1
        end
        A <= 0 && error("单元 $e 初始面积为零或负，无法建立屏障能量")
        A0[e] = A

        gdofs[:, e] .= (2i1 - 1, 2i1, 2i2 - 1, 2i2, 2i3 - 1, 2i3)
        Xe[:, e] .= (x1, y1, x2, y2, x3, y3)

        l0[1, e] = hypot(x2 - x1, y2 - y1)
        l0[2, e] = hypot(x3 - x2, y3 - y2)
        l0[3, e] = hypot(x1 - x3, y1 - y3)
        (all(>(0.0), l0[:, e])) || error("单元 $e 存在零长度边")

        θ0[1, e] = _angleAt(x1, y1, x2, y2, x3, y3)
        θ0[2, e] = _angleAt(x2, y2, x3, y3, x1, y1)
        θ0[3, e] = _angleAt(x3, y3, x1, y1, x2, y2)
    end

    nFixed > 0 && @warn "检测到 $nFixed 个负向单元，已自动调整为逆时针顶点顺序"

    return BarrierMeshData(Points, DeformMesh, nNode, ne, idxOfId,
                           gdofs, Xe, A0, l0, θ0)
end

#------------------------------------------------------------------------------
#  屏障函数 Φ(J)
#------------------------------------------------------------------------------
"""
计算屏障函数及其一阶、二阶导数。

在激活区 Jmin < J < Jc 内，令 a=Jc-J，b=J-Jmin：
    Φ   = a^4 / b^2
    Φ'  = -4a^3/b^2 - 2a^4/b^3
    Φ'' = 12a^2/b^2 + 16a^3/b^3 + 6a^4/b^4

返回 (Φ, Φ', Φ'')。J≤Jmin 时返回 (+Inf, 0, 0)。
"""
@inline function barrierPhi(J::Float64, Jc::Float64, Jmin::Float64)
    if J >= Jc
        return 0.0, 0.0, 0.0
    elseif J <= Jmin
        return Inf, 0.0, 0.0
    else
        a = Jc - J
        b = J - Jmin
        a2 = a * a
        a3 = a2 * a
        a4 = a2 * a2
        b2 = b * b
        b3 = b2 * b
        b4 = b2 * b2
        Phi  = a4 / b2
        dPhi = -4.0 * a3 / b2 - 2.0 * a4 / b3
        d2Phi = 12.0 * a2 / b2 + 16.0 * a3 / b3 + 6.0 * a4 / b4
        return Phi, dPhi, d2Phi
    end
end

@inline function _barrierPhiOnly(J::Float64, Jc::Float64, Jmin::Float64)
    if J >= Jc
        return 0.0
    elseif J <= Jmin
        return Inf
    else
        a = Jc - J
        b = J - Jmin
        return (a * a * a * a) / (b * b)
    end
end

#------------------------------------------------------------------------------
#  局部的辅助函数：把 2×2 对称块加到局部 6×6 矩阵
#------------------------------------------------------------------------------
@inline function _addBlock2x2!(ke::Matrix{Float64}, ia::Int, ib::Int,
                               h11, h12, h22, f::Float64)
    r = 2ia - 1
    c = 2ib - 1
    ke[r,     c]     += f * h11
    ke[r,     c + 1] += f * h12
    ke[r + 1, c]     += f * h12
    ke[r + 1, c + 1] += f * h22
    if ia != ib
        r2 = 2ib - 1
        c2 = 2ia - 1
        ke[r2,     c2]     += f * h11
        ke[r2,     c2 + 1] += f * h12
        ke[r2 + 1, c2]     += f * h12
        ke[r2 + 1, c2 + 1] += f * h22
    end
    return nothing
end

#------------------------------------------------------------------------------
#  线弹簧单元贡献
#------------------------------------------------------------------------------
"""
单条边的线弹簧能量：
    E = kL * ((l-l0)/l0)^2
其梯度与 Hessian 按局部节点 ia、ib 写入 re/ke。

一阶导：dE/dq = (2 kL (l-l0)/l0^2) * dl/dq
二阶导：d²E/dq² = (2 kL/l0^2) g g^T + (2 kL (l-l0)/l0) H_l
其中 g=dl/dq，H_l=(1/l)[[P,-P],[-P,P]]，P=I-nn^T，n 为单位边向量。
"""
@inline function _addLineEdge!(re::Vector{Float64}, ke::Matrix{Float64},
                               ia::Int, ib::Int,
                               xa, ya, xb, yb, l0::Float64, kL::Float64)
    dx = xb - xa
    dy = yb - ya
    l = hypot(dx, dy)
    l <= 0.0 && return nothing

    gx = dx / l
    gy = dy / l
    rl = (l - l0) / l0

    # 一阶项
    c1r = 2.0 * kL * rl / l0
    re[2ia - 1] -= c1r * gx
    re[2ia]     -= c1r * gy
    re[2ib - 1] += c1r * gx
    re[2ib]     += c1r * gy

    # 二阶项：g g^T 部分
    cgg = 2.0 * kL / (l0 * l0)
    g4 = (-gx, -gy, gx, gy)
    idx = (2ia - 1, 2ia, 2ib - 1, 2ib)

    # 二阶项：H_l 部分
    ch = 2.0 * kL * rl / l0 / l
    P11 = 1.0 - gx * gx
    P12 = -gx * gy
    P22 = 1.0 - gy * gy

    @inbounds for p in 1:4
        sp = p <= 2 ? -1.0 : 1.0
        pp = p <= 2 ? p : p - 2
        for q in 1:4
            sq = q <= 2 ? -1.0 : 1.0
            qq = q <= 2 ? q : q - 2
            Pv = pp == 1 && qq == 1 ? P11 :
                 pp == 2 && qq == 2 ? P22 : P12
            ke[idx[p], idx[q]] += cgg * g4[p] * g4[q] + ch * sp * sq * Pv
        end
    end
    return nothing
end

#------------------------------------------------------------------------------
#  扭转弹簧单元贡献
#------------------------------------------------------------------------------
"""
顶点 m 的内角能量（m 为顶点，j、k 为逆时针顺序的另外两个顶点）：
    E = kT * (θ - θ0)^2

记 a = x_j - x_m，b = x_k - x_m，A = a×b，D = a·b，θ = atan2(A,D)。

一阶导：
    ∂θ/∂x_j = ( a_y, -a_x)/|a|²
    ∂θ/∂x_k = (-b_y,  b_x)/|b|²
    ∂θ/∂x_m = -(∂θ/∂x_j + ∂θ/∂x_k)

二阶导：
    ∂²θ/∂a² = [[-2a_x a_y, a_x²-a_y²],
               [ a_x²-a_y²,  2a_x a_y]]/|a|⁴
    ∂²θ/∂b² = [[ 2b_x b_y, b_y²-b_x²],
               [ b_y²-b_x², -2b_x b_y]]/|b|⁴
    其余交叉块为零；再经 a=x_j-x_m、b=x_k-x_m 链式法则组装。
"""
@inline function _addAngleVertex!(re::Vector{Float64}, ke::Matrix{Float64},
                                  im::Int, ij::Int, ik::Int,
                                  xm, ym, xj, yj, xk, yk,
                                  θ0::Float64, kT::Float64)
    ax = xj - xm; ay = yj - ym
    bx = xk - xm; by = yk - ym

    ra2 = ax * ax + ay * ay
    rb2 = bx * bx + by * by
    (ra2 > 0.0 && rb2 > 0.0) || return nothing

    cross = ax * by - ay * bx
    dotv = ax * bx + ay * by
    θ = atan(cross, dotv)
    dθ = θ - θ0

    # 一阶导
    gjx = ay / ra2;  gjy = -ax / ra2
    gkx = -by / rb2; gky = bx / rb2

    fg = 2.0 * kT * dθ
    re[2ij - 1] += fg * gjx
    re[2ij]     += fg * gjy
    re[2ik - 1] += fg * gkx
    re[2ik]     += fg * gky
    re[2im - 1] -= fg * (gjx + gkx)
    re[2im]     -= fg * (gjy + gky)

    # 二阶导：g g^T 部分
    # 局部顺序为 (j, k, m)，需映射到单元局部自由度顺序 (m, j, k)
    gv = (gjx, gjy, gkx, gky, -(gjx + gkx), -(gjy + gky))
    lmap = (2ij - 1, 2ij, 2ik - 1, 2ik, 2im - 1, 2im)
    fgg = 2.0 * kT
    @inbounds for p in 1:6
        gp = gv[p]
        ip = lmap[p]
        for q in 1:6
            ke[ip, lmap[q]] += fgg * gp * gv[q]
        end
    end

    # 二阶导：dθ * H 部分
    ra4 = ra2 * ra2
    rb4 = rb2 * rb2
    ha11 = -2.0 * ax * ay / ra4
    ha12 = (ax * ax - ay * ay) / ra4
    ha22 = 2.0 * ax * ay / ra4

    hb11 = 2.0 * bx * by / rb4
    hb12 = (by * by - bx * bx) / rb4
    hb22 = -2.0 * bx * by / rb4

    fh = 2.0 * kT * dθ
    if fh != 0.0
        _addBlock2x2!(ke, ij, ij, ha11, ha12, ha22, fh)
        _addBlock2x2!(ke, ik, ik, hb11, hb12, hb22, fh)
        _addBlock2x2!(ke, im, im, ha11 + hb11, ha12 + hb12, ha22 + hb22, fh)
        _addBlock2x2!(ke, im, ij, -ha11, -ha12, -ha22, fh)
        _addBlock2x2!(ke, im, ik, -hb11, -hb12, -hb22, fh)
    end
    return nothing
end

#------------------------------------------------------------------------------
#  面积屏障单元贡献
#------------------------------------------------------------------------------
"""
面积屏障能量：
    E_A^e = μ c_A A_e^0 Φ(J),   J = A/A0

    g_e = ∂J/∂q_e
        = 1/(2A0) [y_j-y_k, x_k-x_j, y_k-y_i, x_i-x_k, y_i-y_j, x_j-x_i]^T

    H_J = ∂²J/∂q_e²（常数矩阵，分量见下方组装）

    ∇E_A^e = μ c_A A0 Φ'(J) g_e
    ∇²E_A^e = μ c_A A0 [ Φ''(J) g_e g_e^T + Φ'(J) H_J ]
"""
@inline function _addAreaBarrier!(re::Vector{Float64}, ke::Matrix{Float64},
                                  x1, y1, x2, y2, x3, y3,
                                  A0::Float64, opts::BarrierMeshOptions)
    A = _signedArea(x1, y1, x2, y2, x3, y3)
    J = A / A0
    if J <= opts.Jmin
        throw(BarrierInfeasible(0, J))
    end

    Phi, dPhi, d2Phi = barrierPhi(J, opts.Jc, opts.Jmin)
    Phi == 0.0 && return nothing

    kB = opts.μ * opts.cA * A0

    # 面积梯度 g_e
    g1 = (y2 - y3) / (2.0 * A0)
    g2 = (x3 - x2) / (2.0 * A0)
    g3 = (y3 - y1) / (2.0 * A0)
    g4 = (x1 - x3) / (2.0 * A0)
    g5 = (y1 - y2) / (2.0 * A0)
    g6 = (x2 - x1) / (2.0 * A0)

    # 残量
    fg = kB * dPhi
    re[1] += fg * g1
    re[2] += fg * g2
    re[3] += fg * g3
    re[4] += fg * g4
    re[5] += fg * g5
    re[6] += fg * g6

    # Φ'' g g^T
    fgg = kB * d2Phi
    gv = (g1, g2, g3, g4, g5, g6)
    @inbounds for p in 1:6
        gp = gv[p]
        for q in 1:6
            ke[p, q] += fgg * gp * gv[q]
        end
    end

    # Φ' H_J
    h = kB * dPhi / (2.0 * A0)
    ke[1, 4] += h; ke[4, 1] += h
    ke[1, 6] -= h; ke[6, 1] -= h
    ke[2, 3] -= h; ke[3, 2] -= h
    ke[2, 5] += h; ke[5, 2] += h
    ke[3, 6] += h; ke[6, 3] += h
    ke[4, 5] -= h; ke[5, 4] -= h

    return nothing
end

#------------------------------------------------------------------------------
#  单元残量与切线
#------------------------------------------------------------------------------
function _elementTerms!(re::Vector{Float64}, ke::Matrix{Float64},
                        e::Int, q::Vector{Float64}, data::BarrierMeshData,
                        opts::BarrierMeshOptions)
    fill!(re, 0.0)
    fill!(ke, 0.0)

    gd = data.gdofs
    Xe = data.Xe
    i1 = gd[1, e]; i2 = gd[2, e]; i3 = gd[3, e]
    i4 = gd[4, e]; i5 = gd[5, e]; i6 = gd[6, e]

    x1 = Xe[1, e] + q[i1]; y1 = Xe[2, e] + q[i2]
    x2 = Xe[3, e] + q[i3]; y2 = Xe[4, e] + q[i4]
    x3 = Xe[5, e] + q[i5]; y3 = Xe[6, e] + q[i6]

    A0 = data.A0[e]

    # 线弹簧
    kL = opts.μ * opts.cL * A0 / 6.0
    _addLineEdge!(re, ke, 1, 2, x1, y1, x2, y2, data.l0[1, e], kL)
    _addLineEdge!(re, ke, 2, 3, x2, y2, x3, y3, data.l0[2, e], kL)
    _addLineEdge!(re, ke, 3, 1, x3, y3, x1, y1, data.l0[3, e], kL)

    # 扭转弹簧
    kT = opts.μ * opts.cT * A0 / 6.0
    _addAngleVertex!(re, ke, 1, 2, 3, x1, y1, x2, y2, x3, y3, data.θ0[1, e], kT)
    _addAngleVertex!(re, ke, 2, 3, 1, x2, y2, x3, y3, x1, y1, data.θ0[2, e], kT)
    _addAngleVertex!(re, ke, 3, 1, 2, x3, y3, x1, y1, x2, y2, data.θ0[3, e], kT)

    # 面积屏障
    if opts.cA > 0.0
        try
            _addAreaBarrier!(re, ke, x1, y1, x2, y2, x3, y3, A0, opts)
        catch err
            if err isa BarrierInfeasible
                throw(BarrierInfeasible(e, err.J))
            else
                rethrow()
            end
        end
    end

    return nothing
end

#------------------------------------------------------------------------------
#  单元/整体能量
#------------------------------------------------------------------------------
@inline function _elementEnergy(e::Int, q::Vector{Float64},
                               data::BarrierMeshData, opts::BarrierMeshOptions)
    gd = data.gdofs
    Xe = data.Xe
    i1 = gd[1, e]; i2 = gd[2, e]; i3 = gd[3, e]
    i4 = gd[4, e]; i5 = gd[5, e]; i6 = gd[6, e]

    x1 = Xe[1, e] + q[i1]; y1 = Xe[2, e] + q[i2]
    x2 = Xe[3, e] + q[i3]; y2 = Xe[4, e] + q[i4]
    x3 = Xe[5, e] + q[i5]; y3 = Xe[6, e] + q[i6]

    A0 = data.A0[e]
    E = 0.0

    # 线弹簧
    kL = opts.μ * opts.cL * A0 / 6.0
    l1 = hypot(x2 - x1, y2 - y1)
    l2 = hypot(x3 - x2, y3 - y2)
    l3 = hypot(x1 - x3, y1 - y3)
    E += kL * ((l1 - data.l0[1, e]) / data.l0[1, e])^2
    E += kL * ((l2 - data.l0[2, e]) / data.l0[2, e])^2
    E += kL * ((l3 - data.l0[3, e]) / data.l0[3, e])^2

    # 扭转弹簧
    kT = opts.μ * opts.cT * A0 / 6.0
    θ1 = _angleAt(x1, y1, x2, y2, x3, y3)
    θ2 = _angleAt(x2, y2, x3, y3, x1, y1)
    θ3 = _angleAt(x3, y3, x1, y1, x2, y2)
    E += kT * (θ1 - data.θ0[1, e])^2
    E += kT * (θ2 - data.θ0[2, e])^2
    E += kT * (θ3 - data.θ0[3, e])^2

    # 面积屏障
    if opts.cA > 0.0
        A = _signedArea(x1, y1, x2, y2, x3, y3)
        J = A / A0
        J <= opts.Jmin && return Inf
        Phi = _barrierPhiOnly(J, opts.Jc, opts.Jmin)
        E += opts.μ * opts.cA * A0 * Phi
    end
    return E
end

"""
整体总能量 E(q)=E_L+E_T+E_A。
若任意单元 J≤Jmin，返回 Inf。
"""
function barrierMeshEnergy(data::BarrierMeshData, q::Vector{Float64},
                           opts::BarrierMeshOptions)
    E = 0.0
    @inbounds for e in 1:data.ne
        Ee = _elementEnergy(e, q, data, opts)
        isfinite(Ee) || return Inf
        E += Ee
    end
    return E
end

"""
返回能量分量与诊断量：
    EL, ET, EA, ETotal, minJ, nBarrierActive, nFlip
"""
function barrierEnergyComponents(data::BarrierMeshData, q::Vector{Float64},
                                 opts::BarrierMeshOptions)
    EL = 0.0; ET = 0.0; EA = 0.0
    minJ = Inf
    nBarrierActive = 0
    nFlip = 0

    gd = data.gdofs; Xe = data.Xe
    @inbounds for e in 1:data.ne
        i1 = gd[1, e]; i2 = gd[2, e]; i3 = gd[3, e]
        i4 = gd[4, e]; i5 = gd[5, e]; i6 = gd[6, e]
        x1 = Xe[1, e] + q[i1]; y1 = Xe[2, e] + q[i2]
        x2 = Xe[3, e] + q[i3]; y2 = Xe[4, e] + q[i4]
        x3 = Xe[5, e] + q[i5]; y3 = Xe[6, e] + q[i6]

        A0 = data.A0[e]
        kL = opts.μ * opts.cL * A0 / 6.0
        l1 = hypot(x2 - x1, y2 - y1)
        l2 = hypot(x3 - x2, y3 - y2)
        l3 = hypot(x1 - x3, y1 - y3)
        EL += kL * ((l1 - data.l0[1, e]) / data.l0[1, e])^2
        EL += kL * ((l2 - data.l0[2, e]) / data.l0[2, e])^2
        EL += kL * ((l3 - data.l0[3, e]) / data.l0[3, e])^2

        kT = opts.μ * opts.cT * A0 / 6.0
        θ1 = _angleAt(x1, y1, x2, y2, x3, y3)
        θ2 = _angleAt(x2, y2, x3, y3, x1, y1)
        θ3 = _angleAt(x3, y3, x1, y1, x2, y2)
        ET += kT * (θ1 - data.θ0[1, e])^2
        ET += kT * (θ2 - data.θ0[2, e])^2
        ET += kT * (θ3 - data.θ0[3, e])^2

        A = _signedArea(x1, y1, x2, y2, x3, y3)
        J = A / A0
        minJ = min(minJ, J)
        J <= 0.0 && (nFlip += 1)
        if J < opts.Jc
            nBarrierActive += 1
            if J > opts.Jmin
                EA += opts.μ * opts.cA * A0 * _barrierPhiOnly(J, opts.Jc, opts.Jmin)
            else
                EA = Inf
            end
        end
    end
    return (EL=EL, ET=ET, EA=EA, total=EL + ET + EA,
            minJ=minJ, nBarrierActive=nBarrierActive, nFlip=nFlip)
end

#------------------------------------------------------------------------------
#  全局组装
#------------------------------------------------------------------------------
"""
组装自由自由度上的残量 r 与切线 K。

- freeMap[i] = 0 表示第 i 个全局自由度为约束自由度；
- 其余 freeMap[i]=1:nf 为压缩后的编号。
"""
function assembleBarrierSystem(data::BarrierMeshData, q::Vector{Float64},
                               opts::BarrierMeshOptions,
                               freeMap::Vector{Int}, nf::Int)
    ne = data.ne
    cap = 36 * ne
    I = Vector{Int}(undef, cap)
    J = Vector{Int}(undef, cap)
    V = Vector{Float64}(undef, cap)
    r = zeros(Float64, nf)

    re = zeros(Float64, 6)
    ke = zeros(Float64, 6, 6)
    gd = data.gdofs

    idx = 0
    @inbounds for e in 1:ne
        _elementTerms!(re, ke, e, q, data, opts)

        # 残量
        for a in 1:6
            ia = freeMap[gd[a, e]]
            ia != 0 && (r[ia] += re[a])
        end

        # 切线
        for a in 1:6
            ia = freeMap[gd[a, e]]
            ia == 0 && continue
            for b in 1:6
                ib = freeMap[gd[b, e]]
                ib == 0 && continue
                idx += 1
                I[idx] = ia
                J[idx] = ib
                V[idx] = ke[a, b]
            end
        end
    end

    resize!(I, idx)
    resize!(J, idx)
    resize!(V, idx)
    K = sparse(I, J, V, nf, nf)
    return r, K
end

#------------------------------------------------------------------------------
#  边界自由度
#------------------------------------------------------------------------------
function _buildFreeMap(nNode::Int, activeIds::Vector{Int},
                       fixedIds::Vector{Int}, moveIds::Vector{Int},
                       idxOfId::Vector{Int})
    n = 2 * nNode
    constrained = trues(n)
    # 只有变形域中的节点参与自由度
    for id in activeIds
        i = idxOfId[id]
        constrained[2i - 1] = false
        constrained[2i] = false
    end
    for id in fixedIds
        i = idxOfId[id]
        constrained[2i - 1] = true
        constrained[2i] = true
    end
    for id in moveIds
        i = idxOfId[id]
        constrained[2i - 1] = true
        constrained[2i] = true
    end

    freeMap = zeros(Int, n)
    freeIdx = Int[]
    k = 0
    for i in 1:n
        if !constrained[i]
            k += 1
            freeMap[i] = k
            push!(freeIdx, i)
        end
    end
    return freeMap, freeIdx, k
end

"""
把 movingPara 规范化为全节点位移向量 qb（仅边界非零）。
- movingPara 为长度 2 的向量：所有运动边界点施加相同平移；
- movingPara 为 N×2 矩阵：按 MoveBDYPoint 的顺序逐点给定位移。
"""
function _boundaryDisplacement(nNode::Int,
                               MoveBDYPoint::Vector{Point},
                               movingPara,
                               idxOfId::Vector{Int})
    qb = zeros(Float64, 2 * nNode)
    if movingPara isa AbstractVector && length(movingPara) == 2
        dx, dy = movingPara[1], movingPara[2]
        for p in MoveBDYPoint
            i = idxOfId[p.id]
            qb[2i - 1] = dx
            qb[2i] = dy
        end
    elseif movingPara isa AbstractMatrix
        size(movingPara, 2) == 2 || error("movingPara 矩阵必须为 N×2")
        size(movingPara, 1) == length(MoveBDYPoint) ||
            error("movingPara 行数必须等于运动边界点数")
        for (k, p) in enumerate(MoveBDYPoint)
            i = idxOfId[p.id]
            qb[2i - 1] = movingPara[k, 1]
            qb[2i] = movingPara[k, 2]
        end
    else
        error("movingPara 必须是长度 2 的向量或 N×2 矩阵")
    end
    return qb
end

@inline function _minJ(data::BarrierMeshData, q::Vector{Float64})
    gd = data.gdofs; Xe = data.Xe
    minJ = Inf
    @inbounds for e in 1:data.ne
        i1 = gd[1, e]; i2 = gd[2, e]; i3 = gd[3, e]
        i4 = gd[4, e]; i5 = gd[5, e]; i6 = gd[6, e]
        x1 = Xe[1, e] + q[i1]; y1 = Xe[2, e] + q[i2]
        x2 = Xe[3, e] + q[i3]; y2 = Xe[4, e] + q[i4]
        x3 = Xe[5, e] + q[i5]; y3 = Xe[6, e] + q[i6]
        A = _signedArea(x1, y1, x2, y2, x3, y3)
        J = A / data.A0[e]
        J < minJ && (minJ = J)
    end
    return minJ
end

#------------------------------------------------------------------------------
#  保向步长：J_e(α) 的二次方程求根
#------------------------------------------------------------------------------
"""
对每个单元，J_e(α) 是关于 α 的二次函数：

    J_e(α) = J_e^0 + α g_e·Δq_e
             + α²/(2A_e^0) det[Δx_j-Δx_i, Δx_k-Δx_i]

求出满足 J_e(α)=Jstop 的最小正根，所有单元中最小的正根即为步长上限。
当前若有单元 J_e≤Jstop，则返回 0（当前状态已过于接近屏障下界）。
"""
function _maxOrientationStep(data::BarrierMeshData, q::Vector{Float64},
                             dq::Vector{Float64}, Jstop::Float64)
    αlim = Inf
    gd = data.gdofs; Xe = data.Xe
    @inbounds for e in 1:data.ne
        i1 = gd[1, e]; i2 = gd[2, e]; i3 = gd[3, e]
        i4 = gd[4, e]; i5 = gd[5, e]; i6 = gd[6, e]

        x1 = Xe[1, e] + q[i1]; y1 = Xe[2, e] + q[i2]
        x2 = Xe[3, e] + q[i3]; y2 = Xe[4, e] + q[i4]
        x3 = Xe[5, e] + q[i5]; y3 = Xe[6, e] + q[i6]
        d1 = dq[i1]; d2 = dq[i2]
        d3 = dq[i3]; d4 = dq[i4]
        d5 = dq[i5]; d6 = dq[i6]

        A0 = data.A0[e]
        A = _signedArea(x1, y1, x2, y2, x3, y3)
        J0 = A / A0
        if J0 <= Jstop
            return 0.0
        end

        # 线性项系数
        c1 = ((y2 - y3) * d1 + (x3 - x2) * d2 +
              (y3 - y1) * d3 + (x1 - x3) * d4 +
              (y1 - y2) * d5 + (x2 - x1) * d6) / (2.0 * A0)

        # 二次项系数
        c2 = ((d3 - d1) * (d6 - d2) - (d5 - d1) * (d4 - d2)) / (2.0 * A0)

        δ0 = J0 - Jstop  # > 0
        if abs(c2) <= 1e-16
            if c1 < 0.0
                αlim = min(αlim, -δ0 / c1)
            end
        else
            disc = c1 * c1 - 4.0 * c2 * δ0
            if disc >= 0.0
                sq = sqrt(disc)
                # 数值稳定的求根
                qq = c1 <= 0.0 ? -0.5 * (c1 - sq) : -0.5 * (c1 + sq)
                if abs(qq) > 0.0
                    r1 = qq / c2
                    r2 = δ0 / qq
                    (r1 > 0.0 && isfinite(r1)) && (αlim = min(αlim, r1))
                    (r2 > 0.0 && isfinite(r2)) && (αlim = min(αlim, r2))
                else
                    r = -c1 / (2.0 * c2)
                    (r > 0.0 && isfinite(r)) && (αlim = min(αlim, r))
                end
            end
        end
    end
    return αlim
end

#------------------------------------------------------------------------------
#  线性方程求解（带回退正则化）
#------------------------------------------------------------------------------
# Pardiso 在当前环境下可能因版本兼容性报错；首次失败后自动回退到
# SparseArrays 自带的 UMFPACK 稀疏直接解。
const _pardisoState = Ref{Int}(0)   # 0=未知, 1=可用, -1=不可用

function _sparseSolve(K::SparseMatrixCSC{Float64,Int}, rhs::Vector{Float64})
    if _pardisoState[] >= 0
        try
            x = Solve(K, rhs)
            _pardisoState[] = 1
            return x
        catch
            _pardisoState[] = -1
        end
    end
    return K \ rhs
end

function _solveLinearSystem(K::SparseMatrixCSC{Float64,Int},
                            rhs::Vector{Float64},
                            opts::BarrierMeshOptions)
    diagK = abs.(diag(K))
    Kscale = maximum(diagK)
    isfinite(Kscale) && Kscale > 0.0 || (Kscale = 1.0)

    reg = opts.reg0 * Kscale
    for attempt in 1:opts.maxRegAttempts
        Δ = nothing
        try
            Δ = _sparseSolve(K + reg * I, rhs)
        catch
            Δ = nothing
        end
        if Δ !== nothing && all(isfinite, Δ)
            return Δ, true
        end
        reg *= 10.0
    end
    return zeros(Float64, length(rhs)), false
end

function _solveNewtonSystem(K::SparseMatrixCSC{Float64,Int},
                            r::Vector{Float64},
                            opts::BarrierMeshOptions)
    rhs = -r
    diagK = abs.(diag(K))
    Kscale = maximum(diagK)
    isfinite(Kscale) && Kscale > 0.0 || (Kscale = 1.0)

    reg = opts.reg0 * Kscale
    for attempt in 1:opts.maxRegAttempts
        Δ = nothing
        try
            Δ = _sparseSolve(K + reg * I, rhs)
        catch
            Δ = nothing
        end
        if Δ !== nothing && all(isfinite, Δ)
            slope = dot(r, Δ)
            if slope < 0.0
                return Δ, true
            end
        end
        reg *= 10.0
    end
    return zeros(Float64, length(r)), false
end

"""
线性预测步：在上一平衡状态 qPrev 的切线刚度上，施加边界位移增量
δq_c = (frac-fracPrev) qb，求解

    K_ff δq_f = -K_fc δq_c,

得到整个网格的预测位移，作为 Newton 迭代的初值。这样可避免
“边界动、内部不动”造成的局部单元瞬时翻转。

damp=true 时对预测方向做保向缩放。近奇异切线刚度可能给出极大的
自由节点位移，此时完整预测会翻转单元；缩放后实际达到的边界比例
为 fracEff = fracPrev + α(frac-fracPrev)，由第二个返回值给出。

返回 (ok, fracEff)。
"""
function _linearPredictor!(qPred::Vector{Float64}, qPrev::Vector{Float64},
                           data::BarrierMeshData, qb::Vector{Float64},
                           cBase::Vector{Float64},
                           frac::Float64, fracPrev::Float64,
                           freeMap::Vector{Int}, freeIdx::Vector{Int},
                           nf::Int, opts::BarrierMeshOptions;
                           damp::Bool = true)
    n = length(qb)
    δqc = zeros(Float64, n)
    for i in 1:n
        if freeMap[i] == 0
            δqc[i] = (frac - fracPrev) * (qb[i] - cBase[i])
        end
    end

    fullMap = collect(1:n)
    _, K = assembleBarrierSystem(data, qPrev, opts, fullMap, n)

    y = K * δqc
    Kff = K[freeIdx, freeIdx]
    rhs = -y[freeIdx]
    δf, ok = _solveLinearSystem(Kff, rhs, opts)

    fill!(qPred, 0.0)
    copyto!(qPred, qPrev)
    if ok
        for (k, gi) in enumerate(freeIdx)
            qPred[gi] += δf[k]
        end
    else
        opts.verbose && @warn "预测线性求解失败: size=$(size(Kff)), nnz=$(nnz(Kff)), ‖rhs‖=$(norm(rhs))"
    end
    for i in 1:n
        if freeMap[i] == 0
            qPred[i] = cBase[i] + frac * (qb[i] - cBase[i])
        end
    end

    fracEff = frac
    if ok && damp
        mj = _minJ(data, qPrev)
        if mj <= opts.Jmin
            return false, fracPrev
        end
        Jtarget = opts.Jstop
        if mj <= opts.Jstop
            Jtarget = opts.Jmin + 0.5 * (mj - opts.Jmin)
        end
        δq = qPred .- qPrev
        αmax = _maxOrientationStep(data, qPrev, δq, Jtarget)
        α = isfinite(αmax) ? min(1.0, opts.ηsafe * αmax) : 1.0
        if !(α > 0.0)
            return false, fracPrev
        end
        if α < 1.0
            copyto!(qPred, qPrev)
            @. qPred += α * δq
            fracEff = fracPrev + α * (frac - fracPrev)
        end
    end
    return ok, fracEff
end

#------------------------------------------------------------------------------
#  保向 + 降能线搜索
#------------------------------------------------------------------------------
function _orientationLineSearch(data::BarrierMeshData, q::Vector{Float64},
                                dq::Vector{Float64}, r::Vector{Float64},
                                Δ::Vector{Float64},
                                opts::BarrierMeshOptions)
    E0 = barrierMeshEnergy(data, q, opts)
    isfinite(E0) || return 0.0

    slope = dot(r, Δ)
    (isfinite(slope) && slope < 0.0) || return 0.0

    # 正常情况下以 Jstop 作为保向目标；若当前已有单元位于
    # (Jmin, Jstop]（例如边界位移刚施加时），则临时下调用目标值，
    # 仍严格保证更新后 J>Jmin。
    Jtarget = opts.Jstop
    mj = _minJ(data, q)
    if mj <= opts.Jstop
        mj <= opts.Jmin && return 0.0
        Jtarget = opts.Jmin + 0.5 * (mj - opts.Jmin)
    end

    αmax = _maxOrientationStep(data, q, dq, Jtarget)
    isfinite(αmax) || (αmax = 1.0)
    α = min(1.0, opts.ηsafe * αmax)
    α <= 0.0 && return 0.0

    qTrial = similar(q)
    for _ in 1:opts.maxLineSearch
        @. qTrial = q + α * dq

        if _minJ(data, qTrial) > opts.Jmin
            E1 = barrierMeshEnergy(data, qTrial, opts)
            if isfinite(E1) && E1 <= E0 + opts.armijo * α * slope
                return α
            end
        end
        α *= 0.5
    end
    return 0.0
end

#------------------------------------------------------------------------------
#  Newton 迭代
#------------------------------------------------------------------------------
"""
在当前边界位移下，从 q 出发做 Newton 迭代（q 在约束自由度上的值已给定）。
成功返回 (true, 迭代次数)；失败返回 (false, 迭代次数)。
"""
function _newtonSolve!(q::Vector{Float64}, data::BarrierMeshData,
                       freeMap::Vector{Int}, freeIdx::Vector{Int}, nf::Int,
                       opts::BarrierMeshOptions)
    r, K = assembleBarrierSystem(data, q, opts, freeMap, nf)
    normr0 = norm(r)
    if normr0 <= 1e-30
        return true, 0
    end

    δqfree = zeros(Float64, nf)
    dq = zeros(Float64, length(q))

    for iter in 1:opts.maxNewton
        if norm(r) <= opts.tolR * normr0
            return true, iter - 1
        end

        Δ, ok = _solveNewtonSystem(K, r, opts)
        if !ok
            opts.verbose && @warn "线性求解失败（第 $iter 次 Newton 迭代），‖r‖=$(norm(r))"
            return false, iter
        end

        copyto!(δqfree, Δ)
        fill!(dq, 0.0)
        for (k, gi) in enumerate(freeIdx)
            dq[gi] = δqfree[k]
        end

        α = _orientationLineSearch(data, q, dq, r, Δ, opts)
        gradientStep = false
        if α <= 0.0
            # Newton 方向非下降（切线刚度不定）时改用最速下降方向
            @. δqfree = -r
            fill!(dq, 0.0)
            for (k, gi) in enumerate(freeIdx)
                dq[gi] = δqfree[k]
            end
            α = _orientationLineSearch(data, q, dq, r, δqfree, opts)
            if α > 0.0
                gradientStep = true
                opts.verbose && @info "Newton 方向失效，改用梯度方向（第 $iter 次迭代）"
            else
                opts.verbose && @warn "保向线搜索失败（第 $iter 次 Newton 迭代）: ‖r‖=$(norm(r)), ‖r‖/‖r0‖=$(norm(r)/normr0), minJ=$(_minJ(data, q)), slope=$(dot(r, Δ))"
                return false, iter
            end
        end

        @inbounds for i in eachindex(q)
            q[i] += α * dq[i]
        end

        # 位移增量判据（梯度方向不适用）
        if !gradientStep && norm(α .* δqfree) <= opts.tolq * max(norm(q), 1.0)
            r, K = assembleBarrierSystem(data, q, opts, freeMap, nf)
            return norm(r) <= max(opts.tolR * normr0, 1e-12), iter
        end

        try
            r, K = assembleBarrierSystem(data, q, opts, freeMap, nf)
        catch err
            if err isa BarrierInfeasible
                return false, iter
            else
                rethrow()
            end
        end
    end

    opts.verbose && @warn "Newton 达到最大迭代次数 $(opts.maxNewton): ‖r‖/‖r0‖=$(norm(r)/normr0), minJ=$(_minJ(data, q))"
    return norm(r) <= opts.tolR * normr0, opts.maxNewton
end

"""
执行边界位移的连续求解。

- nsub > 0：固定均分为 nsub 个子步；
- nsub = 0：自适应子步，从整步开始，失败则减半，成功后尝试加倍。

返回 (ok, q, 完成子步数, minJ, 总 Newton 迭代数, 达到的边界比例)。
"""
function _runContinuation(data::BarrierMeshData, qb::Vector{Float64},
                          freeMap::Vector{Int}, freeIdx::Vector{Int}, nf::Int,
                          opts::BarrierMeshOptions, nsub::Int;
                          qStart::Union{Nothing,AbstractVector{Float64}} = nothing)
    n = length(qb)
    q = qStart === nothing ? zeros(Float64, n) : Vector{Float64}(qStart)
    length(q) == n ||
        error("qStart 长度必须为 $(n)，当前为 $(length(q))")
    qPred = zeros(Float64, n)

    # 热启动时，从 qStart 的边界位移出发，线性过渡到目标 qb。
    # 非约束自由度的初值直接沿用 qStart。
    cBase = zeros(Float64, n)
    if qStart !== nothing
        for i in 1:n
            freeMap[i] == 0 && (cBase[i] = q[i])
        end
        _minJ(data, q) > opts.Jmin ||
            error("qStart 状态已不可行（minJ=$(_minJ(data, q))）")
    end

    frac = 0.0
    totalIters = 0
    steps = 0

    if nsub > 0
        # ---- 固定子步数 ----
        qWork = zeros(Float64, n)
        for s in 1:nsub
            fracTry = s / nsub
            okPred, fracEff = _linearPredictor!(qPred, q, data, qb, cBase,
                                                fracTry, frac,
                                                freeMap, freeIdx, nf, opts;
                                                damp = true)
            if !okPred
                opts.verbose && @warn "线性预测失败（固定子步 $s/$nsub）"
                return false, q, steps, Inf, totalIters, frac
            end
            if _minJ(data, qPred) <= opts.Jmin
                opts.verbose && @warn "预测状态不可行（固定子步 $s/$nsub）"
                return false, q, steps, Inf, totalIters, frac
            end
            copyto!(qWork, qPred)
            ok, iters = _newtonSolve!(qWork, data, freeMap, freeIdx, nf, opts)
            totalIters += iters
            if !ok
                return false, q, steps, Inf, totalIters, frac
            end
            mj = _minJ(data, qWork)
            if mj <= opts.Jmin
                return false, q, steps, mj, totalIters, frac
            end
            copyto!(q, qWork)
            frac = fracEff
            steps += 1
            opts.verbose && @info "固定子步 $s/$nsub 完成: Newton=$iters, min J=$(round(mj, digits=6))"
        end
        return true, q, steps, _minJ(data, q), totalIters, frac
    end

    # ---- 自适应子步 ----
    # frac 从 0（热启动状态）推进到 1（本次目标）
    Δ = max(1.0 - frac, opts.minStep)
    maxItersCap = opts.maxNewton
    while frac < 1.0 - 1e-12
        fracTry = min(1.0, frac + Δ)
        okPred, fracPred = _linearPredictor!(qPred, q, data, qb, cBase,
                                             fracTry, frac,
                                             freeMap, freeIdx, nf, opts)
        feasible = okPred && _minJ(data, qPred) > opts.Jmin
        if !feasible
            # 近奇异切线刚度可能给出巨大的预测位移。此时退化为
            # “冻结内部节点、仅施加边界位移”的预测，再交给 Newton 修正。
            copyto!(qPred, q)
            for i in 1:n
                freeMap[i] == 0 && (qPred[i] = cBase[i] + fracTry * (qb[i] - cBase[i]))
            end
            fracPred = fracTry
            feasible = _minJ(data, qPred) > opts.Jmin
        end

        if feasible
            ok, iters = _newtonSolve!(qPred, data, freeMap, freeIdx, nf, opts)
            totalIters += iters
            if ok && _minJ(data, qPred) > opts.Jmin
                copyto!(q, qPred)
                frac = fracPred
                steps += 1
                mj = _minJ(data, q)
                opts.verbose && @info "自适应子步 $steps: 边界比例=$(round(frac, digits=6)), Δ=$(round(Δ, digits=6)), Newton=$iters, min J=$(round(mj, digits=6))"
                # 若当前步 Newton 迭代偏多，则主动缩小下一步，反之尝试增大
                Δ = iters > max(20, div(maxItersCap, 2)) ?
                    max(Δ / 2, opts.minStep) : min(2.0 * Δ, 1.0)
            else
                Δ /= 2
            end
        else
            opts.verbose && @warn "预测状态不可行: fracTry=$(round(fracTry, digits=8)), Δ=$(round(Δ, digits=8)), minJ=$(_minJ(data, qPred))"
            Δ /= 2
        end

        if Δ < opts.minStep
            opts.verbose && @warn "自适应子步已降至下限 $(opts.minStep)（边界比例 $(frac)），无法继续"
            return false, q, steps, _minJ(data, q), totalIters, frac
        end
        if steps > opts.maxSteps
            opts.verbose && @warn "子步数超过上限 $(opts.maxSteps)"
            return false, q, steps, _minJ(data, q), totalIters, frac
        end
    end

    return true, q, steps, _minJ(data, q), totalIters, frac
end

#------------------------------------------------------------------------------
#  主函数
#------------------------------------------------------------------------------
"""
基于线弹簧–扭转弹簧与有向面积屏障的保向网格变形主函数。

输入：
- Points, Mesh        : 当前网格
- freeMeshLabel       : 变形域编号
- MoveBDYPoint        : 运动边界节点
- fixedBDYPoint       : 固定边界节点
- movingPara          : 运动边界位移（长度 2 向量 = 整体平移；N×2 矩阵 = 逐点位移）

关键字：
- opts                : BarrierMeshOptions
- nSub                : 边界子步数。0 表示自适应（1,2,4,...,maxSub 依次尝试）
- Parallel            : 兼容旧接口（运动位移类型自动判断，参数本身不再使用）
- qStart              : 可选热启动。qStart 为相对当前参考网格的总位移，
                        求解从该状态连续过渡到本次 movingPara；仅供连续
                        加载的总拉格朗日式推进使用（要求 nSub=0）。

输出：
- PS, MS, info
    PS, MS 为变形后的节点与单元；info 为收敛信息与能量诊断，
    info.displacement 为相对输入参考网格的总位移，可用于下一步热启动。
"""
function MovingMesh_Barrier(Points::Vector{Point}, Mesh::Vector{MeshUnit},
                            freeMeshLabel::Integer,
                            MoveBDYPoint::Vector{Point},
                            fixedBDYPoint::Vector{Point},
                            movingPara;
                            opts::BarrierMeshOptions = BarrierMeshOptions(),
                            nSub::Int = 0,
                            Parallel::Bool = true,
                            qStart::Union{Nothing,AbstractVector{Float64}} = nothing)
    _checkBarrierOptions(opts)
    qStart !== nothing && nSub > 0 &&
        error("qStart 热启动仅支持 nSub=0（自适应子步）")
    data = buildBarrierMeshData(Points, Mesh, freeMeshLabel)
    qStart !== nothing && length(qStart) != 2 * data.nNode &&
        error("qStart 长度必须为 $(2 * data.nNode)，当前为 $(length(qStart))")

    moveIds  = [p.id for p in MoveBDYPoint]
    fixedIds = [p.id for p in fixedBDYPoint]
    overlap = intersect(moveIds, fixedIds)
    isempty(overlap) || error("运动边界与固定边界存在重叠节点: $(overlap)")

    qb = _boundaryDisplacement(data.nNode, MoveBDYPoint, movingPara, data.idxOfId)

    # 变形域中实际参与计算的节点
    active = falses(data.nNode)
    for tri in data.Mesh
        active[tri.PID[1]] = true
        active[tri.PID[2]] = true
        active[tri.PID[3]] = true
    end
    activeIds = [Points[i].id for i in findall(active)]

    freeMap, freeIdx, nf = _buildFreeMap(data.nNode, activeIds, fixedIds,
                                          moveIds, data.idxOfId)
    nf == 0 && error("没有自由自由度，无法求解")

    # nSub=0 为自适应子步；nSub>0 为固定均分子步
    ok, q, nsDone, minJ, iters, frac = _runContinuation(
        data, qb, freeMap, freeIdx, nf, opts, nSub; qStart = qStart)

    if !ok
        opts.verbose && @error "屏障法未能得到可行网格（完成边界比例 $(round(frac, digits=4))）"
        # 返回未变形的网格；q 不应用
        info = (
            converged = false,
            nSub = nsDone,
            finalFraction = frac,
            newtonIters = iters,
            minJ = isfinite(minJ) ? minJ : NaN,
            maxFlip = NaN,
            barrierActive = NaN,
            energies = nothing,
            options = opts,
            displacement = q,
        )
        return deepcopy(Points), deepcopy(Mesh), info
    end

    PS = deepcopy(Points)
    @inbounds for (i, p) in enumerate(PS)
        p.x += q[2i - 1]
        p.y += q[2i]
    end

    MS = deepcopy(Mesh)
    for ele in MS
        ele.p1 = PS[ele.PID[1]]
        ele.p2 = PS[ele.PID[2]]
        ele.p3 = PS[ele.PID[3]]
    end

    comp = barrierEnergyComponents(data, q, opts)
    info = (
        converged = true,
        nSub = nsDone,
        finalFraction = frac,
        newtonIters = iters,
        minJ = minJ,
        maxFlip = comp.nFlip,
        barrierActive = comp.nBarrierActive,
        energies = comp,
        options = opts,
        displacement = q,
    )
    opts.verbose && @info "屏障法完成: 子步=$(nsDone), Newton=$(iters), minJ=$(round(minJ, digits=6)), 激活屏障单元=$(comp.nBarrierActive)"
    return PS, MS, info
end

#------------------------------------------------------------------------------
#  面积比、屏障诊断的便捷接口
#------------------------------------------------------------------------------
"""
计算当前网格的有向面积比 J_e 与屏障激活情况。
"""
function barrierDiagnostics(Points::Vector{Point}, Mesh::Vector{MeshUnit},
                            freeMeshLabel::Integer,
                            opts::BarrierMeshOptions = BarrierMeshOptions())
    data = buildBarrierMeshData(Points, Mesh, freeMeshLabel)
    q = zeros(Float64, 2 * data.nNode)
    return barrierEnergyComponents(data, q, opts)
end
