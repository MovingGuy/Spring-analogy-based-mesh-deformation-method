# 算例 1：典型网格变形模式（压缩/拉伸/剪切）下的稳健性对比
#
# 三个算法跑同一组单步边界位移：
#   old —— 修订前的面积能量（面积势能 S_e/S_0 + 预变形面积梯度惩罚 + 三个自适应调节函数），
#          即 MovingMesh_init → paramsInit → MovingMesh
#   new —— 修订后的面积能量，即面积屏障 Φ(J)（BarrierMeshMethod.jl）
#   tsm —— 扭转弹簧法（外部基线）
#
# 用法：
#   julia --startup-file=no examples/case0_benchmark.jl
#   julia --startup-file=no examples/case0_benchmark.jl right up
#
# 输出：result/benchmark/case0/<case>/<method>_{nodes,elements}.csv
#       result/benchmark/case0/summary.csv

using Printf

include(joinpath(@__DIR__, "case_common.jl"))
include(joinpath(@__DIR__, "..", "src", "methods", "MovingMesh", "movingMesh.jl"))
include(joinpath(@__DIR__, "..", "src", "methods", "MovingMesh", "MovingMeshMethod.jl"))
include(joinpath(@__DIR__, "..", "src", "methods", "MovingMesh", "backup", "NACA0012backup.jl"))
include(joinpath(@__DIR__, "..", "scripts", "linear", "comper.jl"))
include(joinpath(@__DIR__, "benchmark_model.jl"))   # build_benchmark / BENCH_CASES / BENCH_METHODS

const OUTROOT = joinpath(REPO_ROOT, "result", "benchmark", "case0")

case_options() = BarrierMeshOptions(μ = 1.0, cL = 1.0, cT = 1.0, cA = 1.0,
                                    Jc = 0.5, Jmin = 0.05, Jstop = 0.10,
                                    maxNewton = 60, tolR = 1e-4, tolq = 1e-10)

"""把单元顶点重新指向解算后的节点数组，避免 countFlipTri 读到旧坐标。"""
function relink!(pts::Vector{Point}, mesh::Vector{MeshUnit})
    for tri in mesh
        tri.p1 = pts[tri.PID[1]]
        tri.p2 = pts[tri.PID[2]]
        tri.p3 = pts[tri.PID[3]]
    end
    return mesh
end

"""最小/平均面积比 J = A/A0（按有向面积，翻转单元为负）。"""
function area_ratio_stats(pts::Vector{Point}, mesh::Vector{MeshUnit},
                          refmesh::Vector{MeshUnit})
    J = Float64[]
    for (e, tri) in enumerate(mesh)
        A = 0.5 * ((tri.p2.x - tri.p1.x) * (tri.p3.y - tri.p1.y) -
                   (tri.p3.x - tri.p1.x) * (tri.p2.y - tri.p1.y))
        r = refmesh[e]
        A0 = 0.5 * ((r.p2.x - r.p1.x) * (r.p3.y - r.p1.y) -
                    (r.p3.x - r.p1.x) * (r.p2.y - r.p1.y))
        push!(J, A0 > 0 ? A / A0 : Inf)
    end
    return minimum(J), sum(J) / length(J)
end

function run_one(cname::String, disp::Vector{Float64}, note::String)
    pts, tris = build_benchmark()
    ref = deepcopy(tris)
    moving = [pts[3]]
    fixed = [pts[1], pts[2]]
    free = 1

    println("\n=== $(cname)（$(note)）：节点 3 位移 $(disp) ===")
    rows = Any[]

    # ---- old：修订前的面积能量 ----
    t0 = time()
    Pinit, Minit, uinit, K1, K2, K3 =
        MovingMesh_init(deepcopy(pts), deepcopy(tris), free, moving, fixed, disp; Parallel = true)
    initParams = paramsInit(deepcopy(tris), Minit, Pinit, uinit, K1, K2, K3)
    Pold, Mold = MovingMesh(deepcopy(pts), deepcopy(tris), moving, fixed, disp, initParams; Parallel = true)
    told = time() - t0
    relink!(Pold, Mold)
    C = mesh_quality_stats(Pold, Mold)
    Jmin, Jmean = area_ratio_stats(Pold, Mold, ref)
    push!(rows, ("old", true, Jmin, Jmean, C.qmin, C.qmean, C.nFlip, told))

    # ---- new：面积屏障 ----
    t0 = time()
    Pnew, Mnew, info = MovingMesh_Barrier(deepcopy(pts), deepcopy(tris), free, moving, fixed, disp;
                                          opts = case_options(), nSub = 0, Parallel = true)
    tnew = time() - t0
    relink!(Pnew, Mnew)
    C = mesh_quality_stats(Pnew, Mnew)
    Jmin, Jmean = area_ratio_stats(Pnew, Mnew, ref)
    push!(rows, ("new", info.converged, Jmin, Jmean, C.qmin, C.qmean, C.nFlip, tnew))

    # ---- tsm：扭转弹簧法 ----
    t0 = time()
    Ptsm, Mtsm = MovingMesh_Torsion(deepcopy(pts), deepcopy(tris), free, moving, fixed, disp; Parallel = true)
    ttsm = time() - t0
    relink!(Ptsm, Mtsm)
    C = mesh_quality_stats(Ptsm, Mtsm)
    Jmin, Jmean = area_ratio_stats(Ptsm, Mtsm, ref)
    push!(rows, ("tsm", true, Jmin, Jmean, C.qmin, C.qmean, C.nFlip, ttsm))

    outdir = joinpath(OUTROOT, cname)
    for (meth, conv, Jmin, Jmean, qmin, qmean, nfl, t) in rows
        P, M = meth == "old" ? (Pold, Mold) : meth == "new" ? (Pnew, Mnew) : (Ptsm, Mtsm)
        save_mesh(outdir, meth, P, M)
        @printf("  %-3s conv=%-5s Jmin=%9.5f Jmean=%8.5f qmin=%7.4f qmean=%7.4f flips=%d  %.2fs\n",
                meth, conv, Jmin, Jmean, qmin, qmean, nfl, t)
    end
    return rows
end

function main(args)
    names = isempty(args) ? [c[1] for c in BENCH_CASES] : args
    mkpath(OUTROOT)
    allrows = Any[]
    for (cname, disp, note) in BENCH_CASES
        cname in names || continue
        push!(allrows, (cname, run_one(cname, disp, note)))
    end
    open(joinpath(OUTROOT, "summary.csv"), "w") do io
        println(io, "case,method,converged,Jmin,Jmean,qmin,qmean,flips,elapsed_s")
        for (cname, rows) in allrows
            for (meth, conv, Jmin, Jmean, qmin, qmean, nfl, t) in rows
                @printf(io, "%s,%s,%s,%.5f,%.5f,%.4f,%.4f,%d,%.2f\n",
                        cname, meth, conv, Jmin, Jmean, qmin, qmean, nfl, t)
            end
        end
    end
    println("\n汇总已写入 $(joinpath(OUTROOT, "summary.csv"))")
end

main(ARGS)
