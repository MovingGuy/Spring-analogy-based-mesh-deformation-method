#=
  论文图 10「本文方法」列：颗粒平移算例的逐时刻网格快照
------------------------------------------------------------------------------
#  目的：
#     图 10 需要 t = 0.01 / 0.10 / 0.19 / 0.27 / 0.34 / 0.46 s 六个时刻的
#     颗粒算例三角网格（按单元质量填色）。现有 run 只落盘末态网格，本脚本
#     独立重跑 examples/case3_particle.jl 的同一算例（同一模型、同一轨迹、
#     同一阈值 0.15、同一重构参数 min_size=0.2 / max_size=2.5），只在指定
#     步把当前网格与逐单元质量写盘：
#
#       result/reports/fig10_thispaper/snapshots/
#           index.csv                   step,time_s,min_quality,nremesh,nodes,elements,file
#           stepNNN_nodes.csv           id,x,y
#           stepNNN_elements.csv        elem,node1,node2,node3
#           stepNNN_quality.csv         elem,quality
#           snapshots_meta.txt          参数与耗时
#
#  口径（与 case3_step_quality.jl / particle_quality.csv 完全一致）：
#     - 质量 = TriangleQuality(tri::MeshUnit)（三角形偏度，1 = 等边，0 = 退化）；
#     - 快照取「该步变形结束、可能的重构之后」的网格，min_quality 即该步
#       step_quality.csv 的 min_quality（逐位一致，用同一 string 表示写出）；
#     - nremesh 为该步结束时的累计重构次数。
#
#  注意：step 37–46 的轨迹增量 dx = dy = 0（位移已停在 49.5014068 mm），
#        因此 t = 0.46 的快照与 step 36 的网格完全相同，这是算例本身的
#        空转重复，不是脚本问题（README.md 中已说明）。
#
#  本脚本不修改 src/** 的任何求解逻辑，也不覆盖 case3_particle.jl /
#  case3_step_quality.jl 的输出。
#
#  用法：
#      julia --startup-file=no examples/case3_snapshots.jl
#      julia --startup-file=no examples/case3_snapshots.jl 0.15
#
=#

# 先加载 Gmsh，再加载其余依赖（与 case3_particle.jl 保持一致，避免 DLL 冲突）
using Gmsh
using Printf

include(joinpath(@__DIR__, "case_common.jl"))
include(joinpath(REPO_ROOT, "src", "methods", "getGeoData", "GetGeoInfo.jl"))
include(joinpath(REPO_ROOT, "src", "methods", "generateMesh", "GenerateMesh.jl"))
include(joinpath(REPO_ROOT, "src", "DataLoading.jl"))

const CASE_NAME = "case3_particle"
const MODEL_PATH = joinpath(REPO_ROOT, "model", "particalCapture")
const STL_PATH = joinpath(REPO_ROOT, "model", "particle_stl")
const SNAP_ROOT = joinpath(REPO_ROOT, "result", "reports", "fig10_thispaper", "snapshots")
const REMESH_MIN_SIZE = 0.2
const REMESH_MAX_SIZE = 2.5

# 论文图 10 选定的 6 个时刻（step => 输出图名中的时间标签）
const SNAPSHOT_STEPS = Dict{Int,String}(
    1  => "t0.01",
    10 => "t0.10",
    19 => "t0.19",
    27 => "t0.27",
    34 => "t0.34",
    46 => "t0.46",
)

function case_options()
    return BarrierMeshOptions(
        μ = 1.0, cL = 1.0, cT = 1.0, cA = 1.0,
        Jc = 0.5, Jmin = 0.05, Jstop = 0.10,
        maxNewton = 60, tolR = 1e-4, tolq = 1e-10,
        verbose = false,
    )
end

"""写一个快照的节点/单元/单元质量三个 CSV，返回节点文件相对路径。"""
function write_snapshot(snapdir::String, step::Int, tag::String,
                        P::Vector{Point}, M::Vector{MeshUnit})
    stem = @sprintf("step%03d", step)
    open(joinpath(snapdir, stem * "_nodes.csv"), "w") do io
        println(io, "id,x,y")
        for p in P
            println(io, "$(p.id),$(p.x),$(p.y)")
        end
    end
    open(joinpath(snapdir, stem * "_elements.csv"), "w") do io
        println(io, "elem,node1,node2,node3")
        for (e, tri) in enumerate(M)
            println(io, "$(e),$(tri.PID[1]),$(tri.PID[2]),$(tri.PID[3])")
        end
    end
    open(joinpath(snapdir, stem * "_quality.csv"), "w") do io
        println(io, "elem,quality")
        for (e, q) in enumerate(quality_vector(M))
            println(io, "$(e),$q")
        end
    end
    return stem * "_nodes.csv"
end

"""
与 case3_particle.jl 的 run_particle 同构的主循环，只在 SNAPSHOT_STEPS
指定的步落盘网格快照。返回 (index_rows, done, dist, nremesh, wall_loop,
wall_total, final_stats)。
"""
function run_snapshots(Points, Mesh, MoveBDYPoint, fixedBDYPoint, particalMove,
                       qThreshold::Float64)
    opts = case_options()
    P, M = Points, Mesh
    mb, fb = MoveBDYPoint, fixedBDYPoint

    GeoPolygon, domInfo = getDomainBDY(STL_PATH)
    global domainInfo = domInfo   # BdyMeshMethods 读取该全局量

    nstep = size(particalMove, 1) - 1
    nremesh = 0
    dist = 0.0
    done = 0

    mkpath(SNAP_ROOT)
    index_rows = String[]

    t_start = time()
    Gmsh.initialize()
    t_loop_start = time()
    try
        for m in 2:nstep + 1
            step = m - 1
            time_s = particalMove[m, 1]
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

            qmin_before = mesh_quality_stats(P, M).qmin
            if qmin_before < qThreshold
                nremesh += 1
                P, M, fb, mb = generate_mesh(GeoPolygon;
                                             min_size = REMESH_MIN_SIZE,
                                             max_size = REMESH_MAX_SIZE)
                fb = unique(fb)
                mb = unique(mb)
                println("step $(step): 重构 #$(nremesh)，累计位移 ",
                        round(dist, digits = 2), " mm，重构后 nodes=$(length(P)), ",
                        "elements=$(length(M))")
                flush(stdout)
            end

            # 该步结束、可能重构之后的最小质量（与 step_quality.csv 同口径）
            qmin_after = mesh_quality_stats(P, M).qmin

            if haskey(SNAPSHOT_STEPS, step)
                tag = SNAPSHOT_STEPS[step]
                rel = write_snapshot(SNAP_ROOT, step, tag, P, M)
                push!(index_rows, join((step, time_s, qmin_after, nremesh,
                                        length(P), length(M), rel, tag), ","))
                println("snapshot $(tag): step=$(step), t=$(round(time_s, digits = 4)) s, ",
                        "nodes=$(length(P)), elements=$(length(M)), ",
                        "min_quality=$(qmin_after), nremesh=$(nremesh)")
                flush(stdout)
            end
        end
    finally
        Gmsh.finalize()
    end

    wall_loop = time() - t_loop_start
    wall_total = time() - t_start
    return index_rows, done, dist, nremesh, wall_loop, wall_total,
           mesh_quality_stats(P, M)
end

function main()
    Points, Mesh, sepBDYLines, sepBDYNodes = load_model(MODEL_PATH)
    MoveBDYPoint = boundary_points(sepBDYNodes, [2])
    fixedBDYPoint = boundary_points(sepBDYNodes,
                                    [i for i in 1:length(sepBDYNodes) if i != 2])
    particalMove, traceLine = gettrace()
    qThreshold = parse(Float64, get(ARGS, 1, "0.15"))

    println("snapshots: nodes=$(length(Points)), elements=$(length(Mesh)), ",
            "moving=$(length(MoveBDYPoint)), fixed=$(length(fixedBDYPoint)), ",
            "threshold=$(qThreshold)")
    println("snapshot steps = ", sort(collect(keys(SNAPSHOT_STEPS))))
    flush(stdout)

    index_rows, done, dist, nremesh, wall_loop, wall_total, stats =
        run_snapshots(Points, Mesh, MoveBDYPoint, fixedBDYPoint, particalMove,
                      qThreshold)

    open(joinpath(SNAP_ROOT, "index.csv"), "w") do io
        println(io, "step,time_s,min_quality,nremesh,nodes,elements,file,tag")
        for row in index_rows
            println(io, row)
        end
    end
    open(joinpath(SNAP_ROOT, "snapshots_meta.txt"), "w") do io
        println(io, "quality_threshold = $qThreshold")
        println(io, "remesh_min_size = $REMESH_MIN_SIZE")
        println(io, "remesh_max_size = $REMESH_MAX_SIZE")
        println(io, "completed_steps = $done")
        println(io, "distance_mm = $dist")
        println(io, "remesh_count = $nremesh")
        println(io, "final_nodes = $(length(Points))")
        println(io, "final_min_quality = $(stats.qmin)")
        println(io, "snapshot_steps = $(sort(collect(keys(SNAPSHOT_STEPS))))")
        println(io, "wall_loop_s = $wall_loop")
        println(io, "wall_total_s = $wall_total")
    end

    println("\n完成 $(done) 个时间步，累计位移 $(round(dist, digits = 3)) mm")
    println("重构次数 = $(nremesh)")
    println("快照数 = $(length(index_rows))（应为 $(length(SNAPSHOT_STEPS))）")
    println("wall: loop=$(round(wall_loop, digits = 1))s, total=$(round(wall_total, digits = 1))s")
    println("快照已保存到: $(SNAP_ROOT)")
    return nothing
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    main()
end
