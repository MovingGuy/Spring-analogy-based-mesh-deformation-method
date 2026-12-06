#=
  论文图 10 数据导出：颗粒平移算例的逐步最低网格质量
------------------------------------------------------------------------------
#  目的：
#     图 10 需要「本文方法」每一步结束时的全网格最低质量 min_quality，
#     以及该步是否触发重构 remesh_flag。本脚本独立重跑
#     examples/case3_particle.jl 的同一算例（同一模型、同一轨迹、同一阈值、
#     同一重构参数），逐步记录并写出 step_quality.csv，不改变
#     case3_particle.jl 的默认行为，也不覆盖其输出文件。
#
#  指标与 particle_quality.csv 完全一致：
#     TriangleQuality(tri::MeshUnit)（三角形偏度，1 = 等边，0 = 退化），
#     即 case_common.jl 的 mesh_quality_stats(...).qmin。
#     min_quality 取「该步结束时当前网格」的最小值：若该步发生重构，
#     则为重构后网格的最小值（因此末步值与最终网格逐单元最小值一致）。
#
#  用法（参数与 case3_particle.jl 相同）：
#      julia --startup-file=no examples/case3_step_quality.jl 0.15 0
#        ARGS[1] = 质量阈值（默认 0.15）
#        ARGS[2] = 最大步数，0 表示全部（默认 0）
#        注意：ARGS[2] > 0 的 smoke test 会写同一路径 step_quality.csv，
#        会覆盖 46 步的完整结果；需要完整序列时请用 ARGS[2] = 0。
#
#  输出：
#      result/barrier/case3_particle/threshold_<T>/step_quality.csv
#      列：step,disp_mm,min_quality,remesh_flag
#      （remesh_flag 由循环内的重构分支直接给出，不是事后估算）
#   另：写入 step_quality_meta.txt 记录参数与耗时（不覆盖已有文件）。
=#

# 先加载 Gmsh，再加载其余依赖（与 case3_particle.jl 保持一致，避免 DLL 冲突）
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
const STEP_QUALITY_HEADER = "step,disp_mm,min_quality,remesh_flag"

function case_options()
    return BarrierMeshOptions(
        μ = 1.0, cL = 1.0, cT = 1.0, cA = 1.0,
        Jc = 0.5, Jmin = 0.05, Jstop = 0.10,
        maxNewton = 60, tolR = 1e-4, tolq = 1e-10,
        verbose = false,
    )
end

"""
逐步记录 min_quality 的主循环（与 case3_particle.jl 的 run_particle 同构）。
返回 (rows, done, dist, nremesh, wall_loop, wall_total, final_stats)。
"""
function run_step_quality(Points, Mesh, MoveBDYPoint, fixedBDYPoint, particalMove,
                          qThreshold::Float64; maxSteps::Int = 0)
    opts = case_options()
    P, M = Points, Mesh
    mb, fb = MoveBDYPoint, fixedBDYPoint

    GeoPolygon, domInfo = getDomainBDY(STL_PATH)
    global domainInfo = domInfo

    nstep = size(particalMove, 1) - 1
    maxSteps > 0 && (nstep = min(nstep, maxSteps))
    nremesh = 0
    dist = 0.0
    done = 0

    outdir = joinpath(OUT_ROOT, "threshold_" * replace(string(qThreshold), "." => "p"))
    mkpath(outdir)

    rows = String[]
    t_start = time()

    Gmsh.initialize()
    t_loop_start = time()
    try
        for m in 2:nstep + 1
            step = m - 1
            dx, dy = particalMove[m, 2], particalMove[m, 3]

            PS, MS, info = MovingMesh_Barrier(P, M, 1, mb, fb, [dx, dy];
                                              opts = opts, nSub = 0)
            if !info.converged
                println("第 $(step) 步变形失败：边界比例 ",
                        round(info.finalFraction, digits = 6),
                        "，累计位移 $(round(dist, digits = 3)) mm")
                break
            end

            P, M = PS, MS
            dist += hypot(dx, dy)
            done += 1
            for p in GeoPolygon[1].Points
                p.x += dx
                p.y += dy
            end

            remesh_flag = 0
            qmin_before = mesh_quality_stats(P, M).qmin
            if qmin_before < qThreshold
                nremesh += 1
                remesh_flag = 1
                P, M, fb, mb = generate_mesh(GeoPolygon;
                                             min_size = REMESH_MIN_SIZE,
                                             max_size = REMESH_MAX_SIZE)
                fb = unique(fb)
                mb = unique(mb)
            end

            # 该步结束、可能重构之后的最小质量（与最终网格逐单元最小值同口径）
            qmin_after = mesh_quality_stats(P, M).qmin
            push!(rows, join((step, dist, qmin_after, remesh_flag), ","))

            if remesh_flag == 1 || mod(step, 5) == 0 || step == nstep
                println("step $(step)/$(nstep): disp=$(round(dist, digits = 2)) mm, ",
                        "qmin_before=$(round(qmin_before, digits = 4)), ",
                        "qmin_end=$(round(qmin_after, digits = 4)), ",
                        "remesh=$(remesh_flag), nremesh=$(nremesh), ",
                        "t=$(round(time() - t_loop_start, digits = 1))s")
                flush(stdout)
            end
        end
    finally
        Gmsh.finalize()
    end

    wall_loop = time() - t_loop_start
    wall_total = time() - t_start
    return rows, done, dist, nremesh, wall_loop, wall_total, mesh_quality_stats(P, M)
end

function main()
    Points, Mesh, sepBDYLines, sepBDYNodes = load_model(MODEL_PATH)
    MoveBDYPoint = boundary_points(sepBDYNodes, [2])
    fixedBDYPoint = boundary_points(sepBDYNodes,
                                    [i for i in 1:length(sepBDYNodes) if i != 2])
    particalMove, traceLine = gettrace()
    qThreshold = parse(Float64, get(ARGS, 1, "0.15"))
    maxSteps = parse(Int, get(ARGS, 2, "0"))

    println("step_quality: nodes=$(length(Points)), elements=$(length(Mesh)), ",
            "moving=$(length(MoveBDYPoint)), fixed=$(length(fixedBDYPoint)), ",
            "threshold=$(qThreshold)")
    flush(stdout)

    rows, done, dist, nremesh, wall_loop, wall_total, stats =
        run_step_quality(Points, Mesh, MoveBDYPoint, fixedBDYPoint, particalMove,
                         qThreshold; maxSteps = maxSteps)

    outdir = joinpath(OUT_ROOT, "threshold_" * replace(string(qThreshold), "." => "p"))
    csv_path = joinpath(outdir, "step_quality.csv")
    open(csv_path, "w") do io
        println(io, STEP_QUALITY_HEADER)
        for row in rows
            println(io, row)
        end
    end
    meta_path = joinpath(outdir, "step_quality_meta.txt")
    open(meta_path, "w") do io
        println(io, "quality_threshold = $qThreshold")
        println(io, "remesh_min_size = $REMESH_MIN_SIZE")
        println(io, "remesh_max_size = $REMESH_MAX_SIZE")
        println(io, "completed_steps = $done")
        println(io, "distance_mm = $dist")
        println(io, "remesh_count = $nremesh")
        println(io, "final_min_quality = $(stats.qmin)")
        println(io, "final_mean_quality = $(stats.qmean)")
        println(io, "wall_loop_s = $wall_loop")
        println(io, "wall_total_s = $wall_total")
    end

    nremesh_flag = count(row -> endswith(row, ",1"), rows)
    println("\n完成 $(done) 个时间步，累计位移 $(round(dist, digits = 3)) mm")
    println("重构次数 = $(nremesh)（CSV 中 remesh_flag=1 的行数 = $(nremesh_flag)）")
    println("final min/mean quality = $(round(stats.qmin, digits = 6)) / ",
            round(stats.qmean, digits = 6))
    println("wall: loop=$(round(wall_loop, digits = 1))s, total=$(round(wall_total, digits = 1))s")
    println("step_quality.csv 行数（不含表头） = $(length(rows))")
    println("结果已保存到: $(csv_path)")
    return nothing
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    main()
end
