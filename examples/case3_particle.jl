#=
  论文算例 3：金属颗粒连续平移（含质量阈值触发重构）
------------------------------------------------------------------------------
#  模型：model/particalCapture（1,320 节点，2,466 单元）
#  边界：index 2 = 颗粒运动边界；其余边界固定
#  轨迹：data/particalMove.txt，总位移约 49.5 mm
#  策略：与论文一致，当最小单元质量低于阈值时调用 Gmsh 全局重构：
#        阈值 = 0.15（论文取值；原 scripts/linear 脚本取 0.2），
#        重构参数 min_size = 0.2, max_size = 2.5。
#
#  用法：
#      julia --startup-file=no examples/case3_particle.jl
#      julia --startup-file=no examples/case3_particle.jl 0.2
#      julia --startup-file=no examples/case3_particle.jl 0.15
#
#  输出：
#      result/barrier/case3_particle/...
#      history.csv                 逐步变形/重构/墙钟记录
#      origin_trajectory.csv        Origin 轨迹与累计墙钟
#      origin_quality.csv           Origin 质量曲线（含重构前/后）
#      origin_remesh.csv            Origin 重构事件表
#      origin_summary.csv           关键指标汇总
=#

# 先加载 Gmsh，再加载 PyPlot（AddIns），避免 Windows 下 libssl DLL 冲突
using Gmsh

include(joinpath(@__DIR__, "case_common.jl"))
include(joinpath(REPO_ROOT, "src", "methods", "getGeoData", "GetGeoInfo.jl"))
include(joinpath(REPO_ROOT, "src", "methods", "generateMesh", "GenerateMesh.jl"))
include(joinpath(REPO_ROOT, "src", "DataLoading.jl"))

const CASE_NAME = "case3_particle"
const MODEL_PATH = joinpath(REPO_ROOT, "model", "particalCapture")
const STL_PATH = joinpath(REPO_ROOT, "model", "particle_stl")
const OUT_ROOT = joinpath(REPO_ROOT, "result", "barrier", CASE_NAME)
const REMESH_MIN_SIZE = 0.2
const REMESH_MAX_SIZE = 2.5

const HISTORY_HEADER = "step,time_s,dx_mm,dy_mm,cumulative_distance_mm," *
    "converged,final_fraction,substeps,newton_iters,min_J," *
    "qmin_before,qmean_before,qmin_after,qmean_after," *
    "nremesh,remeshed,wall_deform_s,wall_remesh_s,wall_step_s,wall_cum_s"

const TRAJECTORY_HEADER = "step,time_s,dx_mm,dy_mm,cumulative_distance_mm," *
    "remeshed,nremesh,wall_cum_s"

const QUALITY_HEADER = "step,time_s,qmin_before,qmean_before," *
    "qmin_after,qmean_after,min_J,remeshed,nremesh,wall_step_s"

const REMESH_HEADER = "remesh_index,step,time_s,cumulative_distance_mm," *
    "qmin_before,wall_remesh_s,nodes_after,elements_after"

function case_options()
    return BarrierMeshOptions(
        μ = 1.0, cL = 1.0, cT = 1.0, cA = 1.0,
        Jc = 0.5, Jmin = 0.05, Jstop = 0.10,
        maxNewton = 60, tolR = 1e-4, tolq = 1e-10,
        verbose = false,
    )
end

function write_csv(path::String, header::String, rows::Vector{String})
    open(path, "w") do io
        println(io, header)
        for row in rows
            println(io, row)
        end
    end
    return nothing
end

"""
运行颗粒连续平移算例，并记录逐步墙钟时间。

墙钟字段说明：
- wall_deform_s：当前步 `MovingMesh_Barrier` 的墙钟；
- wall_remesh_s：当前步 Gmsh 全局重构的墙钟（未重构为 0）；
- wall_step_s：当前步“变形 + 可能的重构”总墙钟；
- wall_cum_s：从循环开始到当前步结束的累计墙钟。
"""
function run_particle(Points, Mesh, MoveBDYPoint, fixedBDYPoint, particalMove,
                      qThreshold::Float64; maxSteps::Int = 0)
    opts = case_options()
    P, M = Points, Mesh
    mb, fb = MoveBDYPoint, fixedBDYPoint

    GeoPolygon, domInfo = getDomainBDY(STL_PATH)
    global domainInfo = domInfo   # BdyMeshMethods 读取该全局量

    nstep = size(particalMove, 1) - 1
    maxSteps > 0 && (nstep = min(nstep, maxSteps))
    nremesh = 0
    dist = 0.0
    done = 0
    t_start = time()

    outdir = joinpath(OUT_ROOT, "threshold_" * replace(string(qThreshold), "." => "p"))
    mkpath(outdir)

    history = String[]
    trajectory = String[]
    quality = String[]
    remesh_events = String[]
    wall_deform_total = 0.0
    wall_remesh_total = 0.0

    Gmsh.initialize()
    t_loop_start = time()
    wall_gmsh_init = t_loop_start - t_start
    try
        for m in 2:nstep + 1
            step = m - 1
            time_s = particalMove[m, 1]
            dx, dy = particalMove[m, 2], particalMove[m, 3]
            step_start = time()

            PS, MS, info = MovingMesh_Barrier(P, M, 1, mb, fb, [dx, dy];
                                              opts = opts, nSub = 0)
            wall_deform = time() - step_start

            if !info.converged
                wall_step = time() - step_start
                wall_cum = time() - t_loop_start
                push!(history, join((step, time_s, dx, dy, dist, false,
                                     info.finalFraction, info.nSub, info.newtonIters,
                                     info.minJ, NaN, NaN, NaN, NaN, nremesh, false,
                                     wall_deform, 0.0, wall_step, wall_cum), ","))
                println("第 $(step) 步变形失败：边界比例 $(round(info.finalFraction, digits = 6))，",
                        "累计位移 $(round(dist, digits = 3)) mm")
                break
            end

            P, M = PS, MS
            dist += hypot(dx, dy)
            done += 1
            for p in GeoPolygon[1].Points
                p.x += dx
                p.y += dy
            end

            stats_before = mesh_quality_stats(P, M)
            qmin_before = stats_before.qmin
            qmean_before = stats_before.qmean
            remeshed = false
            wall_remesh = 0.0
            stats = stats_before

            if stats_before.qmin < qThreshold
                nremesh += 1
                remesh_start = time()
                P, M, fb, mb = generate_mesh(GeoPolygon;
                                             min_size = REMESH_MIN_SIZE,
                                             max_size = REMESH_MAX_SIZE)
                wall_remesh = time() - remesh_start
                fb = unique(fb)
                mb = unique(mb)
                remeshed = true
                stats = mesh_quality_stats(P, M)
                push!(remesh_events, join((nremesh, step, time_s, dist,
                                           qmin_before, wall_remesh,
                                           length(P), length(M)), ","))
                println("step $(step): 重构 #$(nremesh)，累计位移 $(round(dist, digits = 2)) mm，",
                        "重构后 nodes=$(length(P)), elements=$(length(M)), qmin=$(round(stats.qmin, digits = 3)), ",
                        "remesh_wall=$(round(wall_remesh, digits = 3)) s")
                flush(stdout)
            end

            wall_step = time() - step_start
            wall_cum = time() - t_loop_start
            wall_deform_total += wall_deform
            wall_remesh_total += wall_remesh

            push!(history, join((step, time_s, dx, dy, dist, true,
                                 info.finalFraction, info.nSub, info.newtonIters,
                                 info.minJ, qmin_before, qmean_before,
                                 stats.qmin, stats.qmean, nremesh, remeshed,
                                 wall_deform, wall_remesh, wall_step, wall_cum), ","))
            push!(trajectory, join((step, time_s, dx, dy, dist, remeshed,
                                    nremesh, wall_cum), ","))
            push!(quality, join((step, time_s, qmin_before, qmean_before,
                                 stats.qmin, stats.qmean, info.minJ,
                                 remeshed, nremesh, wall_step), ","))

            if mod(step, 5) == 0 || step == nstep
                println("step $(step)/$(nstep): 累计位移=$(round(dist, digits = 2)) mm, ",
                        "minJ=$(round(info.minJ, digits = 4)), qmin=$(round(stats.qmin, digits = 4)), ",
                        "重构=$(nremesh), step_wall=$(round(wall_step, digits = 2))s, ",
                        "t=$(round(wall_cum, digits = 1))s")
                flush(stdout)
            end
        end
    finally
        Gmsh.finalize()
    end

    wall_loop = time() - t_loop_start
    wall_total = time() - t_start
    stats = mesh_quality_stats(P, M)
    println("\n完成 $(done) 个时间步，累计位移 $(round(dist, digits = 3)) mm")
    println("网格重构次数 = $(nremesh)")
    println("final nodes=$(length(P)), elements=$(length(M))")
    println("quality min/mean = $(round(stats.qmin, digits = 4)) / $(round(stats.qmean, digits = 4)), flips=$(stats.nFlip)")
    println("wall: gmsh_init=$(round(wall_gmsh_init, digits = 1))s, ",
            "loop=$(round(wall_loop, digits = 1))s, total=$(round(wall_total, digits = 1))s")

    save_mesh(outdir, "particle", P, M)
    write_csv(joinpath(outdir, "history.csv"), HISTORY_HEADER, history)
    write_csv(joinpath(outdir, "origin_trajectory.csv"), TRAJECTORY_HEADER, trajectory)
    write_csv(joinpath(outdir, "origin_quality.csv"), QUALITY_HEADER, quality)
    write_csv(joinpath(outdir, "origin_remesh.csv"), REMESH_HEADER, remesh_events)

    summary_lines = [
        "case = particle continuous translation with remeshing",
        "quality_threshold = $qThreshold",
        "remesh_min_size = $REMESH_MIN_SIZE",
        "remesh_max_size = $REMESH_MAX_SIZE",
        "completed_steps = $done",
        "distance_mm = $dist",
        "remesh_count = $nremesh",
        "final_nodes = $(length(P))",
        "final_elements = $(length(M))",
        "quality_min = $(stats.qmin)",
        "quality_mean = $(stats.qmean)",
        "flips = $(stats.nFlip)",
        "wall_gmsh_init_s = $wall_gmsh_init",
        "wall_loop_s = $wall_loop",
        "wall_total_s = $wall_total",
        "wall_deform_s = $wall_deform_total",
        "wall_remesh_s = $wall_remesh_total",
        "wall_per_step_mean_s = $(done > 0 ? wall_loop / done : NaN)",
        "wall_per_mm_s = $(dist > 0 ? wall_loop / dist : NaN)",
        "elapsed_s = $wall_total",
    ]
    save_summary(outdir, summary_lines)
    summary_rows = [
        "metric,value",
        "quality_threshold,$qThreshold",
        "completed_steps,$done",
        "distance_mm,$dist",
        "remesh_count,$nremesh",
        "final_nodes,$(length(P))",
        "final_elements,$(length(M))",
        "quality_min,$(stats.qmin)",
        "quality_mean,$(stats.qmean)",
        "flips,$(stats.nFlip)",
        "wall_gmsh_init_s,$wall_gmsh_init",
        "wall_loop_s,$wall_loop",
        "wall_total_s,$wall_total",
        "wall_deform_s,$wall_deform_total",
        "wall_remesh_s,$wall_remesh_total",
        "wall_per_step_mean_s,$(done > 0 ? wall_loop / done : NaN)",
        "wall_per_mm_s,$(dist > 0 ? wall_loop / dist : NaN)",
    ]
    open(joinpath(outdir, "origin_summary.csv"), "w") do io
        for row in summary_rows
            println(io, row)
        end
    end

    plot = get(ENV, "BARRIER_PLOT", "0") == "1"
    plot && plot_mesh(outdir, "particle", P, M)
    println("结果已保存到: $(outdir)")
    return P, M, nremesh, dist
end

function main()
    Points, Mesh, sepBDYLines, sepBDYNodes = load_model(MODEL_PATH)
    MoveBDYPoint = boundary_points(sepBDYNodes, [2])
    fixedBDYPoint = boundary_points(sepBDYNodes, [i for i in 1:length(sepBDYNodes) if i != 2])
    particalMove, traceLine = gettrace()
    qThreshold = parse(Float64, get(ARGS, 1, "0.15"))
    maxSteps = parse(Int, get(ARGS, 2, "0"))

    println("particle: nodes=$(length(Points)), elements=$(length(Mesh)), ",
            "moving=$(length(MoveBDYPoint)), fixed=$(length(fixedBDYPoint))")
    println("trajectory steps = $(size(particalMove, 1) - 1), quality threshold = $(qThreshold)")
    flush(stdout)
    run_particle(Points, Mesh, MoveBDYPoint, fixedBDYPoint, particalMove, qThreshold;
                 maxSteps = maxSteps)
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    main()
end
