#=
  论文算例 3 的对比基线：扭转弹簧法（torsional spring method, TSM）
------------------------------------------------------------------------------------------
  用途：为算例 3（P30N30 襟翼旋转）复现「扭转弹簧法」一侧的数据 ——
        单步无翻转的最大旋转角（论文称 0.36 rad）。
  模型与边界同 examples/case2_p30n30.jl：model/P30N30/v1，index 4 运动，index 1,2,3 固定，
  旋转中心 (1650, 320)。

  用法：
      julia --startup-file=no examples/torsion_p30n30.jl            # 0.36 rad 单步
      julia --startup-file=no examples/torsion_p30n30.jl 0.40       # 指定角度
      julia --startup-file=no examples/torsion_p30n30.jl sweep      # 0.30:0.01:0.50 扫描

  输出：result/torsion/case2_p30n30/angle_<θ>/{nodes,elements,quality}.csv + summary.txt
        sweep 模式另存 result/torsion/case2_p30n30/sweep.csv
=#

include(joinpath(@__DIR__, "case_common.jl"))
include(joinpath(REPO_ROOT, "src", "methods", "MovingMesh", "MovingMeshMethod.jl"))
include(joinpath(REPO_ROOT, "scripts", "linear", "comper.jl"))

const CASE_NAME = "case2_p30n30"
const MODEL_PATH = joinpath(REPO_ROOT, "model", "P30N30", "v1")
const OUT_ROOT = joinpath(REPO_ROOT, "result", "torsion", CASE_NAME)
const CENTER = (1650.0, 320.0)

angle_tag(θ::Float64) = "angle_" * replace(string(round(θ, digits = 3)), "-" => "m")

"单步旋转 θ，返回 (stats, elapsed)；save 为真时写网格、质量与汇总。"
function run_one(Points, Mesh, MoveBDYPoint, fixedBDYPoint, θ::Float64; save::Bool = true)
    movingPara = rotation_displacements(MoveBDYPoint, CENTER[1], CENTER[2], θ)
    println("\n=== TSM：P30N30 单步旋转 θ = $(round(θ, digits = 3)) rad ===")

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
        save_mesh(outdir, "p30n30_tsm", PS, MS)
        save_summary(outdir, [
            "case = P30N30 single-step rotation (torsional spring baseline)",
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
    MoveBDYPoint = boundary_points(sepBDYNodes, [4])
    fixedBDYPoint = boundary_points(sepBDYNodes, [1, 2, 3])
    println("P30N30: nodes=$(length(Points)), elements=$(length(Mesh)), ",
            "moving=$(length(MoveBDYPoint)), fixed=$(length(fixedBDYPoint))")

    mode = get(ARGS, 1, "single")
    if mode == "sweep"
        mkpath(OUT_ROOT)
        angles = 0.30:0.01:0.50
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
        θ = mode == "single" ? parse(Float64, get(ARGS, 2, "0.36")) : parse(Float64, mode)
        run_one(Points, Mesh, MoveBDYPoint, fixedBDYPoint, θ; save = true)
    end
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    main()
end
