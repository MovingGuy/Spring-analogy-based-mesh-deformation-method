#=
  论文图 4（fig03.png）：NACA0012 单步旋转 1.6 rad 的网格变形与质量分布
------------------------------------------------------------------------------
  三列：(a) 初始计算网格、(b) 本文方法（面积屏障）、(c) 扭转弹簧法。
  上排为全局视图，下排为翼型附近局部放大。单元用其偏斜度着色，网格线为黑色。

  数据来源（由脚本先生成，本脚本只读取）：
      result/barrier/case1_naca0012/angle_1.6/naca0012_{nodes,elements,quality}.csv
      result/torsion/case1_naca0012/angle_1.6/naca0012_tsm_{nodes,elements,quality}.csv

  用法：
      julia --startup-file=no examples/plot_case2_mesh.jl
=#

using Printf
using PyPlot

const REPO = normpath(joinpath(@__DIR__, ".."))
const FIG_DIR = joinpath(REPO, "result", "barrier", "case1_naca0012", "figs")

"读节点坐标，返回 x、y 两个向量（按 id 顺序）。"
function read_nodes(path::String)
    xs = Float64[]
    ys = Float64[]
    for line in Iterators.drop(eachline(path), 1)
        isempty(strip(line)) && continue
        s = split(line, ',')
        push!(xs, parse(Float64, s[2]))
        push!(ys, parse(Float64, s[3]))
    end
    return xs, ys
end

"读单元连通表（1 基节点编号的 3×n 矩阵）与单元质量。"
function read_elements(path::String)
    conn = Vector{Int}[]
    for line in Iterators.drop(eachline(path), 1)
        isempty(strip(line)) && continue
        s = split(line, ',')
        push!(conn, [parse(Int, s[3]), parse(Int, s[4]), parse(Int, s[5])])
    end
    return conn
end

function read_quality(path::String)
    q = Float64[]
    for line in Iterators.drop(eachline(path), 1)
        isempty(strip(line)) && continue
        s = split(line, ',')
        push!(q, parse(Float64, s[end]))
    end
    return q
end

"把节点与单元画到给定坐标轴上；fill=true 时按质量着色。"
function draw_mesh!(ax, xs, ys, conn, q; fill::Bool, enlarge, linewidth)
    xl = (enlarge[1], enlarge[2])
    yl = (enlarge[3], enlarge[4])
    if fill
        # 逐单元多边形填充，颜色由偏斜度经 colormap 映射；只为窗口内的单元绘制。
        for (e, tri) in enumerate(conn)
            pxs = [xs[i] for i in tri]
            pys = [ys[i] for i in tri]
            cx = sum(pxs) / 3
            cy = sum(pys) / 3
            (xl[1] - 1 <= cx <= xl[2] + 1 && yl[1] - 1 <= cy <= yl[2] + 1) || continue
            ax.fill(pxs, pys, color = _quality_color(q[e]), linewidth = 0)
        end
    end
    for tri in conn
        pxs = [xs[i] for i in tri]
        pys = [ys[i] for i in tri]
        cx = sum(pxs) / 3
        cy = sum(pys) / 3
        (xl[1] - 1 <= cx <= xl[2] + 1 && yl[1] - 1 <= cy <= yl[2] + 1) || continue
        ax.plot([pxs; pxs[1]], [pys; pys[1]], color = "black", linewidth = linewidth)
    end
    ax.set_xlim(xl...)
    ax.set_ylim(yl...)
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ("top", "right", "bottom", "left")
        ax.spines[s].set_linewidth(0.6)
    end
    return ax
end

"偏斜度 0→1 映射到蓝→红（低质量偏蓝，与论文原图一致）。"
function _quality_color(q::Float64)
    t = clamp(q, 0.0, 1.0)
    # 简单色带：#B4C7E7（低）→ #8FA9D0 → #C9B79C → #E8C07A（高）
    c1 = (0.706, 0.780, 0.906)
    c2 = (0.910, 0.753, 0.478)
    r = c1[1] + (c2[1] - c1[1]) * t
    g = c1[2] + (c2[2] - c1[2]) * t
    b = c1[3] + (c2[3] - c1[3]) * t
    return (r, g, b)
end

function main()
    base = joinpath(REPO, "result", "barrier", "case1_naca0012", "angle_1.6")
    tsm = joinpath(REPO, "result", "torsion", "case1_naca0012", "angle_1.6")

    x0, y0 = read_nodes(joinpath(base, "naca0012_nodes.csv"))
    conn = read_elements(joinpath(base, "naca0012_elements.csv"))
    q0 = read_quality(joinpath(base, "naca0012_quality.csv"))

    xb, yb = read_nodes(joinpath(base, "naca0012_nodes.csv"))
    qb = read_quality(joinpath(base, "naca0012_quality.csv"))

    xt, yt = read_nodes(joinpath(tsm, "naca0012_tsm_nodes.csv"))
    qt = read_quality(joinpath(tsm, "naca0012_tsm_quality.csv"))

    GLOBAL = (-20.0, 20.0, -20.0, 18.0)
    ZOOM = (-3.0, 2.0, -3.0, 2.0)

    plt.rc("font", family = "Times New Roman", size = 10)
    fig, axs = plt.subplots(2, 3, figsize = (7.2, 5.4), dpi = 300,
                            gridspec_kw = Dict("hspace" => 0.08, "wspace" => 0.08))

    for (i, (xs, ys, q, fill)) in enumerate(((x0, y0, q0, false),
                                             (xb, yb, qb, true),
                                             (xt, yt, qt, true)))
        draw_mesh!(axs[1, i], xs, ys, conn, q; fill = fill, enlarge = GLOBAL,
                   linewidth = 0.12)
        draw_mesh!(axs[2, i], xs, ys, conn, q; fill = fill, enlarge = ZOOM,
                   linewidth = 0.25)
    end
    for (i, lab) in enumerate(("(a) Computational mesh", "(b) This paper",
                                "(c) Torsion spring"))
        axs[2, i].set_xlabel(lab, fontsize = 10, labelpad = 6)
    end

    colors_mod = matplotlib.colors
    cmap = colors_mod.LinearSegmentedColormap.from_list(
        "q", [(0.706, 0.780, 0.906), (0.910, 0.753, 0.478)])
    sm = matplotlib.cm.ScalarMappable(cmap = cmap,
                                      norm = colors_mod.Normalize(vmin = 0.0, vmax = 1.0))
    sm.set_array(Float64[])
    cb = fig.colorbar(sm, ax = axs[2, :], orientation = "horizontal",
                      fraction = 0.06, pad = 0.12, aspect = 45)
    cb.set_label("Skewness", fontsize = 9)
    cb.ax.tick_params(labelsize = 8)

    mkpath(FIG_DIR)
    out = joinpath(FIG_DIR, "fig03.png")
    fig.savefig(out, dpi = 300, bbox_inches = "tight")
    plt.close(fig)
    println("已写出: $(out)")
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    main()
end
