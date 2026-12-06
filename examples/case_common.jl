#=
  论文算例公共工具
------------------------------------------------------------------------------
#  功能：
#      - 统一加载仓库依赖与模型；
#      - 提取分离边界并生成运动/固定边界点集；
#      - 生成旋转增量位移、按 id 刷新边界点对象；
#      - 保存网格、质量与汇总信息；
#      - 可选的网格/质量绘图。
#
#  说明：
#      所有算例脚本通过 include("case_common.jl") 使用本文件。
=#

using LinearAlgebra, SparseArrays, DelimitedFiles, Pardiso, Random

const REPO_ROOT = normpath(joinpath(@__DIR__, ".."))

include(joinpath(REPO_ROOT, "src", "AddIns.jl"))
include(joinpath(REPO_ROOT, "src", "methods", "readMesh", "readMesh.jl"))
include(joinpath(REPO_ROOT, "src", "methods", "getGeoData", "BDYIdentification.jl"))
include(joinpath(REPO_ROOT, "src", "BoundCo.jl"))
include(joinpath(REPO_ROOT, "src", "methods", "BarrierMesh", "BarrierMeshMethod.jl"))

"""
读取模型并完成边界分离。

返回 (Points, Mesh, sepBDYLines, sepBDYNodes)。
"""
function load_model(modelPath::String)
    Points, Mesh, OriginBDY = readInitMesh_direct(modelPath)
    sepBDYLines = getsepBDYLines(OriginBDY)
    RegionIndex, BDYs, sepBDYNodes = BoundCo(Mesh, sepBDYLines)
    return Points, Mesh, sepBDYLines, sepBDYNodes
end

"""
取出指定边界编号对应的全部节点（去重）。
"""
function boundary_points(sepBDYNodes, indices)
    return unique(vcat(sepBDYNodes[indices]...))
end

"""
按当前坐标计算绕 (cx, cy) 旋转 dθ（弧度，逆时针为正）的逐点增量位移。
返回 N×2 矩阵，可直接作为 MovingMesh_Barrier 的 movingPara。
"""
function rotation_displacements(pts::Vector{Point}, cx::Float64, cy::Float64, dθ::Float64)
    disp = zeros(Float64, length(pts), 2)
    c = cos(dθ)
    s = sin(dθ)
    @inbounds for (i, p) in enumerate(pts)
        dx = p.x - cx
        dy = p.y - cy
        nx = c * dx - s * dy + cx
        ny = s * dx + c * dy + cy
        disp[i, 1] = nx - p.x
        disp[i, 2] = ny - p.y
    end
    return disp
end

"""
用变形后的节点表按 id 刷新一组边界点对象（保持 id 不变）。
用于连续旋转时按当前位置重新计算下一步的增量位移。
"""
function refresh_points(PS::Vector{Point}, ref::Vector{Point})
    byId = Dict{Int, Point}(p.id => p for p in PS)
    return Point[byId[p.id] for p in ref]
end

"""
逐单元质量（三角形偏度，1 为理想单元，0 为退化单元）。
"""
function quality_vector(Meshs::Vector{MeshUnit})
    return Float64[TriangleQuality(tri) for tri in Meshs]
end

"""
网格质量统计。
"""
function mesh_quality_stats(Points::Vector{Point}, Meshs::Vector{MeshUnit})
    q = quality_vector(Meshs)
    return (
        qmin = minimum(q),
        qmean = sum(q) / length(q),
        nBelow02 = count(<(0.2), q),
        nBelow01 = count(<(0.1), q),
        nFlip = countFlipTri(Points, Meshs),
    )
end

"""
保存节点、单元与逐单元质量到 outdir/tag_*.csv。
"""
function save_mesh(outdir::String, tag::String,
                   Points::Vector{Point}, Meshs::Vector{MeshUnit})
    mkpath(outdir)
    open(joinpath(outdir, "$(tag)_nodes.csv"), "w") do io
        println(io, "id,x,y")
        for p in Points
            println(io, "$(p.id),$(p.x),$(p.y)")
        end
    end
    open(joinpath(outdir, "$(tag)_elements.csv"), "w") do io
        println(io, "elem,domain,node1,node2,node3")
        for (e, tri) in enumerate(Meshs)
            println(io, "$(e),$(tri.did),$(tri.PID[1]),$(tri.PID[2]),$(tri.PID[3])")
        end
    end
    q = quality_vector(Meshs)
    open(joinpath(outdir, "$(tag)_quality.csv"), "w") do io
        println(io, "elem,quality")
        for (e, qe) in enumerate(q)
            println(io, "$(e),$(qe)")
        end
    end
    return nothing
end

"""
将若干行汇总信息写入 outdir/summary.txt。
"""
function save_summary(outdir::String, lines::Vector{String})
    mkpath(outdir)
    open(joinpath(outdir, "summary.txt"), "w") do io
        for line in lines
            println(io, line)
        end
    end
    return nothing
end

"""
可选的绘图：变形网格图与单元质量云图。
"""
function plot_mesh(outdir::String, tag::String,
                   Points::Vector{Point}, Meshs::Vector{MeshUnit})
    mkpath(outdir)
    q = quality_vector(Meshs)
    xs = [p.x for p in Points]
    ys = [p.y for p in Points]
    pad = 0.04 * max(maximum(xs) - minimum(xs), maximum(ys) - minimum(ys))
    enlarge = [minimum(xs) - pad, maximum(xs) + pad,
               minimum(ys) - pad, maximum(ys) + pad]
    try
        plt.figure(figsize = (8.0, 6.0), dpi = 300)
        showWholeMesh(Points, Meshs, color = "#5C565C", enlarge = enlarge,
                      linewidth = 0.25, showticks = false,
                      margins = [0.02, 0.02, 0.98, 0.98])
        plt.savefig(joinpath(outdir, "$(tag)_mesh.png"), dpi = 300,
                    bbox_inches = "tight")
        plt.close("all")

        fig = showTriQuality(Points, Meshs, q, figerSize = [8.0, 6.0],
                             enlarge = enlarge, fontsize = 10,
                             showticks = false, linewidth = 0.1,
                             dpi = 300, figName = "Quality")
        fig.savefig(joinpath(outdir, "$(tag)_quality.png"), dpi = 300,
                    bbox_inches = "tight")
        plt.close("all")
    catch err
        @warn "绘图失败（不影响计算结果）" exception = err
        try
            plt.close("all")
        catch
        end
    end
    return nothing
end
