#=
  修订前方法（面积势能 + 预变形流程）在 NACA0012 上的单步旋转扫描
------------------------------------------------------------------------------
  说明：修订前的"本文方法"用的是面积势能 S_e/S_0 型的面积能量，配合三个
        自适应调节函数与预变形（MovingMesh_init → paramsInit → MovingMesh）。
        修订后把面积能量换成式(5) 的屏障 Φ(J)，即本仓库的屏障法。
        本脚本把修订前的处理跑一遍，给算例 2 的图 5 补一条对照曲线。

  用法：
      julia --startup-file=no examples/areapotential_naca0012.jl sweep
      julia --startup-file=no examples/areapotential_naca0012.jl 2.2

  输出：
      result/areapotential/case1_naca0012/sweep.csv
=#

include(joinpath(@__DIR__, "case_common.jl"))
include(joinpath(REPO_ROOT, "src", "methods", "MovingMesh", "movingMesh.jl"))
include(joinpath(REPO_ROOT, "src", "methods", "MovingMesh", "MovingMeshMethod.jl"))
include(joinpath(REPO_ROOT, "src", "methods", "MovingMesh", "backup", "NACA0012backup.jl"))

const CASE_NAME = "case1_naca0012"
const MODEL_PATH = joinpath(REPO_ROOT, "model", "NACA0012")
const OUT_ROOT = joinpath(REPO_ROOT, "result", "areapotential", CASE_NAME)

"""把单元顶点重新指向解算后的节点数组，避免质量统计读到旧坐标。"""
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

function run_one(Points, Mesh, MoveBDYPoint, fixedBDYPoint, θ::Float64)
    q = rotation_displacements(MoveBDYPoint, 0.0, 0.0, θ)

    t0 = time()
    PS, MS, u_init, K1, K2, K3 =
        MovingMesh_init(Points, Mesh, 1, MoveBDYPoint, fixedBDYPoint, q; Parallel = false)
    initParams = paramsInit(MS, Mesh, PS, u_init, K1, K2, K3)
    PS2, MS2 = MovingMesh(PS, MS, MoveBDYPoint, fixedBDYPoint, q, initParams;
                          Parallel = false, α = 1.0, β = 1.0, γ = 1.0)
    elapsed = time() - t0

    relink!(PS2, MS2)
    Jmin, _ = area_ratio_stats(PS2, MS2, Mesh)
    stats = mesh_quality_stats(PS2, MS2)
    println("  θ = $(round(θ, digits = 2)) rad  Jmin = $(round(Jmin, digits = 4))" *
            "  qmin = $(round(stats.qmin, digits = 4))  flips = $(stats.nFlip)" *
            "  ($(round(elapsed, digits = 1)) s)")
    return (Jmin = Jmin, qmin = stats.qmin, flips = stats.nFlip, elapsed = elapsed)
end

function main()
    Points, Mesh, sepBDYLines, sepBDYNodes = load_model(MODEL_PATH)
    MoveBDYPoint = boundary_points(sepBDYNodes, [2])
    fixedBDYPoint = boundary_points(sepBDYNodes, [1])
    println("NACA0012: nodes=$(length(Points)), elements=$(length(Mesh))")

    mode = get(ARGS, 1, "sweep")
    mkpath(OUT_ROOT)

    if mode == "sweep"
        angles = 1.6:0.05:2.7
        rows = ["angle_rad,min_J,quality_min,flips,elapsed_s"]
        for θ in angles
            r = run_one(Points, Mesh, MoveBDYPoint, fixedBDYPoint, θ)
            push!(rows, join((round(θ, digits = 3), r.Jmin, r.qmin, r.flips,
                              round(r.elapsed, digits = 2)), ","))
        end
        open(joinpath(OUT_ROOT, "sweep.csv"), "w") do io
            for row in rows
                println(io, row)
            end
        end
        println("\n扫描结果已保存到: $(joinpath(OUT_ROOT, "sweep.csv"))")
    else
        θ = parse(Float64, mode)
        run_one(Points, Mesh, MoveBDYPoint, fixedBDYPoint, θ)
    end
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    main()
end
