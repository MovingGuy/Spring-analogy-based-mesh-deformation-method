#=
  论文算例 2：P30N30 尾翼旋转
------------------------------------------------------------------------------
#  模型：model/P30N30/v1（16,512 节点，32,439 单元）
#  边界：index 4 = 运动襟翼边界；index 1,2,3 = 固定边界
#  旋转中心：(1650, 320)
#  运动：
#      single     —— 单步顺时针旋转（默认 -1.38 rad，论文单步极限）
#      continuous —— 逐步顺时针旋转（默认每步 -0.05 rad，总角度 -1.9 rad）
#                    始终以初始网格为参考并热启动；论文中的增量 -0.01 rad 也支持，
#                    实测总耗时 203 s（-0.05 为 113 s，同为 Pardiso 路径），末态 minJ 更高（0.1057 vs 0.0995）。
#
#  用法：
#      julia --startup-file=no examples/case2_p30n30.jl
#      julia --startup-file=no examples/case2_p30n30.jl single -1.38
#      julia --startup-file=no examples/case2_p30n30.jl continuous -1.9 -0.05
#      julia --startup-file=no examples/case2_p30n30.jl continuous -1.9 -0.01
#
#  输出：
#      result/barrier/case2_p30n30/...
=#

include(joinpath(@__DIR__, "case_common.jl"))

const CASE_NAME = "case2_p30n30"
const MODEL_PATH = joinpath(REPO_ROOT, "model", "P30N30", "v1")
const OUT_ROOT = joinpath(REPO_ROOT, "result", "barrier", CASE_NAME)
const CENTER = (1650.0, 320.0)

function case_options()
    return BarrierMeshOptions(
        μ = 1.0, cL = 1.0, cT = 1.0, cA = 1.0,
        Jc = 0.5, Jmin = 1e-3, Jstop = 2e-3,
        maxNewton = 60, tolR = 1e-4, tolq = 1e-10,
        verbose = true,
    )
end

function radians_tag(θ::Float64)
    return "angle_" * replace(string(round(θ, digits = 3)), "-" => "m")
end

function print_info(info, stats, elapsed)
    println("converged      = $(info.converged)")
    println("boundary frac  = $(round(info.finalFraction, digits = 6))")
    println("substeps       = $(info.nSub)")
    println("Newton iters   = $(info.newtonIters)")
    println("min J          = $(info.minJ)")
    println("barrier active = $(info.barrierActive)")
    println("flips          = $(stats.nFlip)")
    println("quality min/mean = $(round(stats.qmin, digits = 4)) / $(round(stats.qmean, digits = 4))")
    println("elapsed        = $(round(elapsed, digits = 1)) s")
end

function save_result(outdir, tag, θ, PS, MS, info, stats, elapsed)
    save_mesh(outdir, tag, PS, MS)
    lines = [
        "case = P30N30 rotation",
        "total_angle_rad = $θ",
        "center = $(CENTER)",
        "converged = $(info.converged)",
        "final_fraction = $(info.finalFraction)",
        "substeps = $(info.nSub)",
        "newton_iters = $(info.newtonIters)",
        "min_J = $(info.minJ)",
        "barrier_active = $(info.barrierActive)",
        "quality_min = $(stats.qmin)",
        "quality_mean = $(stats.qmean)",
        "elements_below_0.2 = $(stats.nBelow02)",
        "elements_below_0.1 = $(stats.nBelow01)",
        "flips = $(stats.nFlip)",
        "elapsed_s = $elapsed",
    ]
    if info.energies !== nothing
        append!(lines, [
            "E_L = $(info.energies.EL)",
            "E_T = $(info.energies.ET)",
            "E_A = $(info.energies.EA)",
            "E_total = $(info.energies.total)",
        ])
    end
    save_summary(outdir, lines)
    println("结果已保存到: $(outdir)")
end

function run_single(Points, Mesh, MoveBDYPoint, fixedBDYPoint, θ::Float64)
    println("\n=== P30N30 单步旋转 θ = $(round(θ, digits = 3)) rad ===")
    movingPara = rotation_displacements(MoveBDYPoint, CENTER[1], CENTER[2], θ)
    opts = case_options()
    t0 = time()
    PS, MS, info = MovingMesh_Barrier(Points, Mesh, 1, MoveBDYPoint, fixedBDYPoint,
                                      movingPara; opts = opts, nSub = 0)
    elapsed = time() - t0
    stats = mesh_quality_stats(PS, MS)
    print_info(info, stats, elapsed)

    outdir = joinpath(OUT_ROOT, "single_" * radians_tag(θ))
    save_result(outdir, "p30n30", θ, PS, MS, info, stats, elapsed)
    return PS, MS, info, stats
end

function run_continuous(Points, Mesh, MoveBDYPoint, fixedBDYPoint,
                        θtotal::Float64, dθ::Float64)
    println("\n=== P30N30 连续旋转: 总角度 $(round(θtotal, digits = 3)) rad, ",
            "每步 $(round(dθ, digits = 4)) rad ===")
    opts = case_options()
    nstep = max(1, round(Int, abs(θtotal) / abs(dθ)))
    dθeff = θtotal / nstep

    # 连续加载始终以初始网格为参考（总拉格朗日），并用上一步的总位移热启动。
    # 若每一步都重建参考几何，增量误差会累积，网格质量在小角度后快速退化。
    P0, M0 = Points, Mesh
    mb0 = MoveBDYPoint
    P, M = Points, Mesh
    qPrev = nothing
    θprev = 0.0
    t0 = time()
    history = ["step,angle_rad,converged,final_fraction,substeps,newton_iters,min_J,quality_min,quality_mean,wall_s"]
    okAll = true
    lastStats = mesh_quality_stats(Points, Mesh)
    lastInfo = nothing

    for k in 1:nstep
        θk = k * dθeff
        disp = rotation_displacements(mb0, CENTER[1], CENTER[2], θk)
        PS, MS, info = MovingMesh_Barrier(P0, M0, 1, mb0, fixedBDYPoint, disp;
                                          opts = opts, nSub = 0, qStart = qPrev)
        if !info.converged
            okAll = false
            println("第 $(k) 步失败：完成边界比例 $(round(info.finalFraction, digits = 6))，",
                    "累计角度 $(round(θprev, digits = 4)) rad")
            lastInfo = info
            break
        end
        P, M = PS, MS
        qPrev = info.displacement
        θprev = θk
        lastStats = mesh_quality_stats(P, M)
        lastInfo = info
        push!(history, join(((k, θk, info.converged, info.finalFraction,
                              info.nSub, info.newtonIters, info.minJ,
                              lastStats.qmin, lastStats.qmean, round(time() - t0, digits = 1))), ","))
        if mod(k, 10) == 0 || k == nstep
            println("step $(k)/$(nstep): angle=$(round(θk, digits = 3)), ",
                    "substeps=$(info.nSub), Newton=$(info.newtonIters), ",
                    "minJ=$(round(info.minJ, digits = 5)), qmin=$(round(lastStats.qmin, digits = 4)), ",
                    "t=$(round(time() - t0, digits = 1))s")
            flush(stdout)
        end
    end

    elapsed = time() - t0
    reached = θprev
    println("完成角度 = $(round(reached, digits = 4)) rad, 全轨迹收敛 = $(okAll)")
    print_info(lastInfo, lastStats, elapsed)

    # 默认增量 -0.05 沿用历史目录名；其它增量加后缀，避免与主结果互相覆盖。
    inc_tag = abs(abs(dθ) - 0.05) < 1e-9 ? "" :
              "_d" * replace(string(round(abs(dθ), digits = 3)), "." => "p")
    outdir = joinpath(OUT_ROOT, "continuous_" * radians_tag(θtotal) * inc_tag)
    save_result(outdir, "p30n30", reached, P, M, lastInfo, lastStats, elapsed)
    open(joinpath(outdir, "history.csv"), "w") do io
        for row in history
            println(io, row)
        end
    end
    return P, M, lastInfo, lastStats
end

function main()
    Points, Mesh, sepBDYLines, sepBDYNodes = load_model(MODEL_PATH)
    MoveBDYPoint = boundary_points(sepBDYNodes, [4])
    fixedBDYPoint = boundary_points(sepBDYNodes, [1, 2, 3])
    println("P30N30: nodes=$(length(Points)), elements=$(length(Mesh)), ",
            "moving=$(length(MoveBDYPoint)), fixed=$(length(fixedBDYPoint))")

    mode = get(ARGS, 1, "single")
    if mode == "continuous"
        θtotal = parse(Float64, get(ARGS, 2, "-1.9"))
        dθ = parse(Float64, get(ARGS, 3, "-0.05"))
        run_continuous(Points, Mesh, MoveBDYPoint, fixedBDYPoint, θtotal, dθ)
    else
        θ = mode == "single" ? parse(Float64, get(ARGS, 2, "-1.38")) : parse(Float64, mode)
        run_single(Points, Mesh, MoveBDYPoint, fixedBDYPoint, θ)
    end
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    main()
end
