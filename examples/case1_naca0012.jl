#=
  论文算例 1：NACA0012 翼型单步旋转
------------------------------------------------------------------------------
#  模型：model/NACA0012（15,623 节点，30,851 单元）
#  边界：index 2 = 运动翼型边界，index 1 = 固定远场边界
#  运动：翼型绕 (0,0) 单步逆时针旋转 θ（默认 1.6 rad）
#
#  用法：
#      julia --startup-file=no examples/case1_naca0012.jl
#      julia --startup-file=no examples/case1_naca0012.jl 2.2
#      julia --startup-file=no examples/case1_naca0012.jl sweep 1.6,2.0,2.2
#
#  输出：
#      result/barrier/case1_naca0012/angle_<θ>/...
#      - *_nodes.csv / *_elements.csv / *_quality.csv
#      - summary.txt；若设置环境变量 BARRIER_PLOT=1 还会输出 png
=#

include(joinpath(@__DIR__, "case_common.jl"))

const CASE_NAME = "case1_naca0012"
const MODEL_PATH = joinpath(REPO_ROOT, "model", "NACA0012")
const OUT_ROOT = joinpath(REPO_ROOT, "result", "barrier", CASE_NAME)

function case_options()
    return BarrierMeshOptions(
        μ = 1.0, cL = 1.0, cT = 1.0, cA = 1.0,
        Jc = 0.5, Jmin = 0.05, Jstop = 0.10,
        maxNewton = 60, tolR = 1e-4, tolq = 1e-10,
        verbose = true,
    )
end

function angle_tag(θ::Float64)
    return "angle_" * replace(string(round(θ, digits = 3)), "-" => "m")
end

function run_one(Points, Mesh, MoveBDYPoint, fixedBDYPoint, θ::Float64;
                 save::Bool = true, plot::Bool = false)
    movingPara = rotation_displacements(MoveBDYPoint, 0.0, 0.0, θ)
    opts = case_options()
    println("\n=== NACA0012 单步旋转 θ = $(round(θ, digits = 3)) rad ===")

    t0 = time()
    PS, MS, info = MovingMesh_Barrier(Points, Mesh, 1, MoveBDYPoint, fixedBDYPoint,
                                      movingPara; opts = opts, nSub = 0)
    elapsed = time() - t0

    stats = mesh_quality_stats(PS, MS)
    println("converged      = $(info.converged)")
    println("boundary frac  = $(round(info.finalFraction, digits = 6))")
    println("substeps       = $(info.nSub)")
    println("Newton iters   = $(info.newtonIters)")
    println("min J          = $(info.minJ)")
    println("barrier active = $(info.barrierActive)")
    println("flips          = $(stats.nFlip)")
    println("quality min/mean = $(round(stats.qmin, digits = 4)) / $(round(stats.qmean, digits = 4))")
    println("elapsed        = $(round(elapsed, digits = 1)) s")

    if save
        outdir = joinpath(OUT_ROOT, angle_tag(θ))
        tag = "naca0012"
        save_mesh(outdir, tag, PS, MS)
        lines = [
            "case = NACA0012 single-step rotation",
            "angle_rad = $θ",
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
            "options = $(opts)",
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
        plot && plot_mesh(outdir, tag, PS, MS)
        println("结果已保存到: $(outdir)")
    end

    return info, stats, elapsed
end

function main()
    Points, Mesh, sepBDYLines, sepBDYNodes = load_model(MODEL_PATH)
    MoveBDYPoint = boundary_points(sepBDYNodes, [2])
    fixedBDYPoint = boundary_points(sepBDYNodes, [1])
    println("NACA0012: nodes=$(length(Points)), elements=$(length(Mesh)), ",
            "moving=$(length(MoveBDYPoint)), fixed=$(length(fixedBDYPoint))")

    plot = get(ENV, "BARRIER_PLOT", "0") == "1"
    mode = get(ARGS, 1, "single")

    if mode == "sweep"
        angles = parse.(Float64, split(get(ARGS, 2, "1.6,2.0,2.2"), ","))
        mkpath(OUT_ROOT)
        rows = ["angle_rad,converged,final_fraction,substeps,newton_iters,min_J,quality_min,flips,elapsed_s"]
        for θ in angles
            info, stats, elapsed = run_one(Points, Mesh, MoveBDYPoint, fixedBDYPoint,
                                           θ; save = true, plot = plot)
            push!(rows, join((θ, info.converged, info.finalFraction, info.nSub,
                              info.newtonIters, info.minJ, stats.qmin,
                              stats.nFlip, elapsed), ","))
        end
        open(joinpath(OUT_ROOT, "sweep.csv"), "w") do io
            for row in rows
                println(io, row)
            end
        end
        println("\n扫描结果已保存到: $(joinpath(OUT_ROOT, "sweep.csv"))")
    else
        θ = mode == "single" ? parse(Float64, get(ARGS, 2, "1.6")) : parse(Float64, mode)
        run_one(Points, Mesh, MoveBDYPoint, fixedBDYPoint, θ; save = true, plot = plot)
    end
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    main()
end
