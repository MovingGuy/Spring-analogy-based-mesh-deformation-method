#=
  论文算例 2 的对比基线：扭转弹簧法（torsional spring method, TSM）
------------------------------------------------------------------------------------------
  用途：为算例 2（NACA0012 单步旋转）复现「扭转弹簧法」一侧的数据 ——
        1.6 rad 变形后的逐单元质量（图 4）与 1.6~2.7 rad 的翻转单元数（图 5）。
  模型与边界同 examples/case1_naca0012.jl：model/NACA0012，index 2 运动，index 1 固定。

  用法：
      julia --startup-file=no examples/torsion_naca0012.jl            # 1.6 rad 单步
      julia --startup-file=no examples/torsion_naca0012.jl 2.2        # 指定角度
      julia --startup-file=no examples/torsion_naca0012.jl sweep      # 1.6:0.05:2.7 扫描

  输出：result/torsion/case1_naca0012/angle_<θ>/{nodes,elements,quality}.csv + summary.txt
        sweep 模式另存 result/torsion/case1_naca0012/sweep.csv
=#

include(joinpath(@__DIR__, "case_common.jl"))
include(joinpath(REPO_ROOT, "src", "methods", "MovingMesh", "MovingMeshMethod.jl"))
include(joinpath(REPO_ROOT, "scripts", "linear", "comper.jl"))

const CASE_NAME = "case1_naca0012"
const MODEL_PATH = joinpath(REPO_ROOT, "model", "NACA0012")
const OUT_ROOT = joinpath(REPO_ROOT, "result", "torsion", CASE_NAME)

angle_tag(θ::Float64) = "angle_" * replace(string(round(θ, digits = 3)), "-" => "m")

"单步旋转 θ，返回 (stats, elapsed)；save 为真时写网格、质量与汇总。"
function run_one(Points, Mesh, MoveBDYPoint, fixedBDYPoint, θ::Float64; save::Bool = true)
    movingPara = rotation_displacements(MoveBDYPoint, 0.0, 0.0, θ)
    println("\n=== TSM：NACA0012 单步旋转 θ = $(round(θ, digits = 3)) rad ===")

    t0 = time()
    PS, MS = MovingMesh_Torsion(Points, Mesh, 1, MoveBDYPoint, fixedBDYPoint,
                                movingPara; Parallel = false)
    elapsed = time() - t0

    stats = mesh_quality_stats(PS, MS)
    println("flips            = $(stats.nFlip)")
    println("quality min/mean = $(round(stats.qmin, digits = 4)) / $(round(stats.qmean, digits = 4))")
    println("elapsed          = $(round(elapsed, digits = 1)) s")

    if save
        outdir = joinpath(OUT_ROOT, angle_tag(θ))
        save_mesh(outdir, "naca0012_tsm", PS, MS)
        save_summary(outdir, [
            "case = NACA0012 single-step rotation (torsional spring baseline)",
            "angle_rad = $θ",
            "quality_min = $(stats.qmin)",
            "quality_mean = $(stats.qmean)",
            "elements_below_0.2 = $(stats.nBelow02)",
            "elements_below_0.1 = $(stats.nBelow01)",
            "flips = $(stats.nFlip)",
            "elapsed_s = $elapsed",
        ])
        println("结果已保存到: $(outdir)")
    end
    return stats, elapsed
end

function main()
    Points, Mesh, _, sepBDYNodes = load_model(MODEL_PATH)
    MoveBDYPoint = boundary_points(sepBDYNodes, [2])
    fixedBDYPoint = boundary_points(sepBDYNodes, [1])
    println("NACA0012: nodes=$(length(Points)), elements=$(length(Mesh)), ",
            "moving=$(length(MoveBDYPoint)), fixed=$(length(fixedBDYPoint))")

    mode = get(ARGS, 1, "single")
    if mode == "sweep"
        mkpath(OUT_ROOT)
        angles = 1.6:0.05:2.7
        rows = ["angle_rad,flips,quality_min,quality_mean,elapsed_s"]
        for θ in angles
            stats, elapsed = run_one(Points, Mesh, MoveBDYPoint, fixedBDYPoint, θ; save = false)
            push!(rows, join((round(θ, digits = 3), stats.nFlip, stats.qmin,
                              stats.qmean, round(elapsed, digits = 2)), ","))
        end
        path = joinpath(OUT_ROOT, "sweep.csv")
        open(path, "w") do io
            for row in rows
                println(io, row)
            end
        end
        println("\n扫描结果已保存到: $(path)")
    else
        θ = mode == "single" ? parse(Float64, get(ARGS, 2, "1.6")) : parse(Float64, mode)
        run_one(Points, Mesh, MoveBDYPoint, fixedBDYPoint, θ; save = true)
    end
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    main()
end
