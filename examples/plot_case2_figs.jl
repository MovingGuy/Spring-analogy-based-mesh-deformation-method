#=
  算例 1（NACA0012 单步旋转）的论文图 4、图 5 —— 两处理对照版
------------------------------------------------------------------------------------------
  作者口径（§4）：本文方法（面积屏障，area-barrier） vs 扭转弹簧法（TSM）。
  不再出现「面积势能法」，因此图 4 只有两组柱、图 5 只有两条曲线。

  数据来源（全部取自当前 run，不重跑力学计算）：
      图 4(a) 逐单元三角形质量
          result/barrier/case1_naca0012/angle_1.6/quality.csv             本文方法
          result/torsion/case1_naca0012/angle_1.6/naca0012_tsm_quality.csv   TSM
      图 4(b) 逐单元面积比 J_e = A_e / A_e^0
          当前 run 只保存了节点，未保存 J_e；这里用「当前 run 的节点 CSV + model/NACA0012
          参考网格」按定义算 J_e（纯几何后处理，不重新求解）。校验：算出的 min J_e
          与同目录 summary.txt 的 min_J 逐位相同 → 属于当前 run，不是旧 run 数据。
      图 5 翻转单元数
          本文方法：各 angle_*/summary.txt 的 flips（只取 converged = true 且 θ ≥ 1.5）
          TSM     ：result/torsion/case1_naca0012/sweep.csv

  输出：
      result/barrier/case1_naca0012/figs/fig04.png   (a) 三角形质量分布 (b) 面积比分布
      result/barrier/case1_naca0012/figs/fig05.png   翻转单元数随单步旋转角度的变化
      然后复制到论文 figures/（旧图先备份为 *.old.png）

  版式：600 dpi、宽 17.0 cm（图 4，对应 0.94\linewidth）与 15.9 cm（图 5，对应 0.88\linewidth）；
        Times New Roman、内向刻度、无网格、白底、图内文字全英文。

  用法：julia --startup-file=no examples/plot_case2_figs.jl
=#

include(joinpath(@__DIR__, "case_common.jl"))
using PyPlot

const CASE_DIR = joinpath(REPO_ROOT, "result", "barrier", "case1_naca0012")
const TSM_DIR = joinpath(REPO_ROOT, "result", "torsion", "case1_naca0012")
const MODEL_PATH = joinpath(REPO_ROOT, "model", "NACA0012")
const FIG_DIR = joinpath(CASE_DIR, "figs")
const PAPER_FIG_DIR = "D:/system_default/onedrive/PhD _Research_Topics/" *
                      "DoctoralAchievements/paper1_Mesh_deformation_methods/" *
                      "Latex版本/elsarticle_latest/figures"

# 两处理统一配色，图 4 与图 5 一致
const C_THIS = "#3B7FB5"   # 本文方法
const C_TSM = "#C0392B"    # 扭转弹簧法（TSM）

const PANEL_A_YLIM = 11_000.0    # 峰值 9 817
const PANEL_B_YLIM = 17_500.0    # 峰值 15 389（TSM 在 J ≈ 1.0）

"三角形有向面积的两倍。"
signed_area2(p1::Point, p2::Point, p3::Point) =
    (p2.x - p1.x) * (p3.y - p1.y) - (p3.x - p1.x) * (p2.y - p1.y)

"逐单元质量 CSV（elem,quality）→ Vector{Float64}，按 elem 顺序。"
function read_quality(path::String)
    q = Float64[]
    for line in Iterators.drop(eachline(path), 1)
        s = strip(line)
        isempty(s) && continue
        push!(q, parse(Float64, split(s, ',')[2]))
    end
    return q
end

"节点 CSV（id,x,y）→ Dict{Int,Point}。"
function read_nodes(path::String)
    pts = Dict{Int,Point}()
    for line in Iterators.drop(eachline(path), 1)
        s = strip(line)
        isempty(s) && continue
        f = split(s, ',')
        length(f) < 3 && continue
        id = parse(Int, f[1])
        pts[id] = Point(parse(Float64, f[2]), parse(Float64, f[3]), id)
    end
    return pts
end

"summary.txt 的 key = value 行 → Dict。"
function read_summary(path::String)
    d = Dict{String,String}()
    isfile(path) || return d
    for line in eachline(path)
        parts = split(line, '=')
        length(parts) == 2 && (d[strip(parts[1])] = strip(parts[2]))
    end
    return d
end

"按参考网格 A0 与当前节点算逐单元 J_e = A_e / A0_e。"
function area_ratios(nodes_path::String, Mesh::Vector{MeshUnit}, A0::Vector{Float64})
    byId = read_nodes(nodes_path)
    return Float64[0.5 * signed_area2(byId[e.p1.id], byId[e.p2.id], byId[e.p3.id]) / A0[i]
                   for (i, e) in enumerate(Mesh)]
end

"固定宽度分箱：返回 (逐 bin 计数, 上溢计数)，[lo, hi) 共 n 个 bin。"
function hist_counts(values::Vector{Float64}, lo::Float64, hi::Float64, w::Float64)
    n = round(Int, (hi - lo) / w)
    counts = zeros(Int, n)
    over = 0
    for v in values
        if v < lo
            counts[1] += 1
        elseif v >= hi
            over += 1
        else
            counts[min(floor(Int, (v - lo) / w) + 1, n)] += 1
        end
    end
    return counts, over
end

"读 TSM 扫描表（angle_rad,flips,...）→ (角度, 翻转单元数)。"
function read_flip_sweep(path::String)
    a = Float64[]
    f = Int[]
    for line in Iterators.drop(eachline(path), 1)
        s = strip(line)
        isempty(s) && continue
        c = split(s, ',')
        push!(a, parse(Float64, c[1]))
        push!(f, parse(Int, c[2]))
    end
    return a, f
end

"本文方法各角度的 flips：只保留已收敛、且落在论文扫描区间内的算例。"
function read_barrier_flips(case_dir::String; lo::Float64 = 1.5)
    a = Float64[]
    f = Int[]
    for dir in sort(readdir(case_dir))
        startswith(dir, "angle_") || continue
        d = read_summary(joinpath(case_dir, dir, "summary.txt"))
        (haskey(d, "flips") && haskey(d, "converged") && haskey(d, "angle_rad")) ||
            continue
        d["converged"] == "true" || continue
        θ = parse(Float64, d["angle_rad"])
        θ < lo && continue
        push!(a, θ)
        push!(f, parse(Int, d["flips"]))
    end
    order = sortperm(a)
    return a[order], f[order]
end

"PNG 的像素尺寸与 dpi（读 IHDR / pHYs，unit = 1 表示按米计）。"
function png_size_dpi(path::String)
    b = read(path)
    w = 0
    h = 0
    dpi = 0.0
    i = 9
    while i + 11 <= length(b)
        len = Int((UInt32(b[i]) << 24) | (UInt32(b[i+1]) << 16) |
                  (UInt32(b[i+2]) << 8) | UInt32(b[i+3]))
        ctype = String(b[i+4:i+7])
        if ctype == "IHDR"
            w = Int((UInt32(b[i+8]) << 24) | (UInt32(b[i+9]) << 16) |
                    (UInt32(b[i+10]) << 8) | UInt32(b[i+11]))
            h = Int((UInt32(b[i+12]) << 24) | (UInt32(b[i+13]) << 16) |
                    (UInt32(b[i+14]) << 8) | UInt32(b[i+15]))
        elseif ctype == "pHYs"
            ppux = Int((UInt32(b[i+8]) << 24) | (UInt32(b[i+9]) << 16) |
                       (UInt32(b[i+10]) << 8) | UInt32(b[i+11]))
            dpi = b[i+16] == 0x01 ? ppux * 0.0254 : 0.0
        end
        i += 12 + len
    end
    return w, h, dpi
end

"把生成图复制到论文目录；第一次覆盖前留下 *.old.png。"
function install_to_paper(src::String, name::String)
    mkpath(PAPER_FIG_DIR)
    dst = joinpath(PAPER_FIG_DIR, name)
    backup = joinpath(PAPER_FIG_DIR, replace(name, ".png" => ".old.png"))
    if isfile(dst) && !isfile(backup)
        cp(dst, backup; force = true)
        println("  备份: $(backup)")
    end
    cp(src, dst; force = true)
    println("  复制: $(dst)")
    return nothing
end

function style_axes!(ax)
    ax.tick_params(direction = "in", top = true, right = true, width = 0.7,
                   length = 3.5, labelsize = 8)
    ax.grid(false)
    return ax
end

"图 4：(a) 三角形质量分布 (b) 面积比分布，两处理对照。"
function make_fig04(Qb, Qt, Jb, Jt)
    w = 0.05
    qb, qov = hist_counts(Qb, 0.0, 1.0, w)
    qt, _ = hist_counts(Qt, 0.0, 1.0, w)
    jb, jov = hist_counts(Jb, 0.0, 1.2, w)
    jt, _ = hist_counts(Jt, 0.0, 1.2, w)
    @assert qov == 0 && length(qb) == 20

    qx = [(i - 1) * w + w / 2 for i in 1:length(qb)]
    jx = [(i - 1) * w + w / 2 for i in 1:length(jb)]
    jx_ov = 1.265   # 「≥ 1.2」单独一柱，与常规 bin 之间留出断轴间隙

    fig = figure(figsize = (6.6929, 2.85))   # 17.0 cm 宽
    ax1 = fig.add_subplot(1, 2, 1)
    ax2 = fig.add_subplot(1, 2, 2)

    barw = 0.022
    off = 0.012
    for (ax, xs, c1, c2) in ((ax1, qx, qb, qt), (ax2, jx, jb, jt))
        ax.bar(xs .- off, c1, width = barw, color = C_THIS, edgecolor = "black",
               linewidth = 0.35, label = "This paper", zorder = 2)
        ax.bar(xs .+ off, c2, width = barw, color = C_TSM, edgecolor = "black",
               linewidth = 0.35, label = "Torsional springs (TSM)", zorder = 2)
        style_axes!(ax)
    end
    ax2.bar([jx_ov - off], [jov], width = barw, color = C_THIS, edgecolor = "black",
            linewidth = 0.35, zorder = 2)
    ax2.bar([jx_ov + off], [count(>=(1.2), Jt)], width = barw, color = C_TSM,
            edgecolor = "black", linewidth = 0.35, zorder = 2)

    ax1.set_xlim(-0.01, 1.01)
    ax1.set_ylim(0.0, PANEL_A_YLIM)
    ax1.set_xticks(0.0:0.2:1.0)
    ax1.set_xticklabels(["0.0", "0.2", "0.4", "0.6", "0.8", "1.0"])
    ax1.set_xlabel("Triangle quality", fontsize = 9)
    ax1.set_ylabel("Number of elements", fontsize = 9)
    ax1.legend(loc = "upper left", fontsize = 7.5, frameon = true, fancybox = false,
               edgecolor = "black", borderpad = 0.35, handlelength = 1.3,
               labelspacing = 0.25)

    ax2.set_xlim(-0.01, 1.34)
    ax2.set_ylim(0.0, PANEL_B_YLIM)
    ax2.set_xticks(vcat(collect(0.0:0.2:1.0), jx_ov))
    ax2.set_xticklabels(["0.0", "0.2", "0.4", "0.6", "0.8", "1.0", "≥1.2"])
    ax2.axvline(1.0, color = "#7F7F7F", linestyle = ":", linewidth = 0.8, zorder = 1)
    ax2.set_xlabel("Area ratio  \$J_e\$", fontsize = 9)
    ax2.set_ylabel("Number of elements", fontsize = 9)

    fig.subplots_adjust(left = 0.085, right = 0.985, top = 0.965, bottom = 0.235,
                        wspace = 0.255)
    ax1.text(0.5, -0.29, "(a)", transform = ax1.transAxes, fontsize = 9, ha = "center",
             va = "center")
    ax2.text(0.5, -0.29, "(b)", transform = ax2.transAxes, fontsize = 9, ha = "center",
             va = "center")

    out = joinpath(FIG_DIR, "fig04.png")
    fig.savefig(out, dpi = 600, facecolor = "white")
    fig.savefig(joinpath(FIG_DIR, "fig04.pdf"), facecolor = "white")
    close(fig)
    return out, (qb, qt, qov), (jb, jt, jov)
end

"图 5：翻转单元数随单步旋转角度的变化。"
function make_fig05(ba, bf, ta, tf, stall_angle)
    fig = figure(figsize = (6.26, 3.45))   # 15.9 cm 宽
    ax = fig.add_subplot(1, 1, 1)

    ax.plot(ta, tf, "-o", color = C_TSM, markersize = 3.6, linewidth = 1.1,
            markerfacecolor = "white", markeredgewidth = 0.9,
            label = "Torsional springs (TSM)", zorder = 3)
    ax.plot(ba, bf, "-o", color = C_THIS, markersize = 4.0, linewidth = 1.5,
            label = "This paper", zorder = 4)

    ax.axvline(stall_angle, color = "#7F7F7F", linestyle = "--", linewidth = 0.8,
               zorder = 1)

    ax.annotate("1,175", xy = (ta[end], tf[end]), xytext = (ta[end] - 0.155, tf[end] - 105),
                fontsize = 7.5, ha = "center",
                arrowprops = Dict("arrowstyle" => "->", "linewidth" => 0.7))
    i_first = findfirst(>(0), tf)
    if i_first !== nothing
        ax.annotate("first flipped\nelement at $(ta[i_first]) rad",
                    xy = (ta[i_first], tf[i_first]), xytext = (ta[i_first] + 0.10, 330),
                    fontsize = 7.5, ha = "left", va = "center",
                    arrowprops = Dict("arrowstyle" => "->", "linewidth" => 0.7,
                                      "connectionstyle" => "arc3,rad=0.18"))
    end
    ax.annotate("2.7 rad: not converged\n(stalls at $(round(stall_angle, digits = 2)) rad)",
                xy = (stall_angle, 0.0), xytext = (2.775, 235), fontsize = 7.5,
                ha = "right", va = "center",
                arrowprops = Dict("arrowstyle" => "->", "linewidth" => 0.7))

    ax.set_xlim(1.55, 2.80)
    ax.set_ylim(-60.0, 1250.0)
    ax.set_xticks(1.6:0.2:2.8)
    ax.set_xlabel("Rotation angle (rad)", fontsize = 9)
    ax.set_ylabel("Number of flipped elements", fontsize = 9)
    style_axes!(ax)
    ax.legend(loc = "upper left", fontsize = 7.5, frameon = true, fancybox = false,
              edgecolor = "black", borderpad = 0.35, handlelength = 1.6,
              labelspacing = 0.25)

    fig.subplots_adjust(left = 0.105, right = 0.975, top = 0.965, bottom = 0.145)
    out = joinpath(FIG_DIR, "fig05.png")
    fig.savefig(out, dpi = 600, facecolor = "white")
    fig.savefig(joinpath(FIG_DIR, "fig05.pdf"), facecolor = "white")
    close(fig)
    return out
end

function main()
    rc("font", family = "Times New Roman", size = 9)
    rc("axes", linewidth = 0.7)
    rc("mathtext", fontset = "stix")
    rc("savefig", facecolor = "white")

    Points, Mesh, _, _ = load_model(MODEL_PATH)
    A0 = Float64[0.5 * signed_area2(e.p1, e.p2, e.p3) for e in Mesh]

    bdir = joinpath(CASE_DIR, "angle_1.6")
    tdir = joinpath(TSM_DIR, "angle_1.6")
    Qb = read_quality(joinpath(bdir, "quality.csv"))
    Qt = read_quality(joinpath(tdir, "naca0012_tsm_quality.csv"))
    Jb = area_ratios(joinpath(bdir, "nodes.csv"), Mesh, A0)
    Jt = area_ratios(joinpath(tdir, "naca0012_tsm_nodes.csv"), Mesh, A0)

    bs = read_summary(joinpath(bdir, "summary.txt"))
    min_J_summary = parse(Float64, bs["min_J"])

    mkpath(FIG_DIR)
    fig04, (qb, qt, qov), (jb, jt, jov) = make_fig04(Qb, Qt, Jb, Jt)

    ba, bf = read_barrier_flips(CASE_DIR)
    ta, tf = read_flip_sweep(joinpath(TSM_DIR, "sweep.csv"))
    s27 = read_summary(joinpath(CASE_DIR, "angle_2.7", "summary.txt"))
    stall_angle = parse(Float64, s27["final_fraction"]) * parse(Float64, s27["angle_rad"])
    fig05 = make_fig05(ba, bf, ta, tf, stall_angle)

    println("\n[写出]")
    println("  ", fig04)
    println("  ", fig05)
    println("[复制到论文目录]")
    install_to_paper(fig04, "fig04.png")
    install_to_paper(fig05, "fig05.png")

    # ---- 验收数字 ----
    println("\n[验收] 图 4(a) 三角形质量分布（bin 宽 0.05，0–1）")
    println("  This paper : T<0.2 = $(sum(qb[1:4]))   T<0.1 = $(sum(qb[1:2]))   ",
            "total = $(sum(qb) + qov)")
    println("  TSM        : T<0.2 = $(sum(qt[1:4]))   T<0.1 = $(sum(qt[1:2]))   ",
            "total = $(sum(qt))")

    println("\n[验收] 图 4(b) 面积比 J_e（bin 宽 0.05，0–1.2，末柱 ≥1.2）")
    println("  This paper : min J = $(minimum(Jb))   J<0.1 = $(count(<(0.1), Jb))   ",
            "Jmax = $(maximum(Jb))   ≥1.2 = $(jov)   n = $(length(Jb))")
    println("  TSM        : min J = $(minimum(Jt))   J<0.1 = $(count(<(0.1), Jt))   ",
            "Jmax = $(maximum(Jt))   ≥1.2 = $(count(>=(1.2), Jt))   n = $(length(Jt))")
    println("  summary.txt min_J = $(min_J_summary)  → 与节点重算一致: ",
            minimum(Jb) == min_J_summary)
    println("  bin 合计: this paper $(sum(jb) + jov) / TSM $(sum(jt))")

    println("\n[验收] 图 5 翻转单元数")
    for (a, f) in zip(ba, bf)
        println("  This paper  θ = ", a, "  flips = ", f)
    end
    for θ in (1.6, 2.7)
        k = findfirst(==(θ), ta)
        println("  TSM         θ = ", θ, "  flips = ", k === nothing ? "NA" : tf[k])
    end
    println("  2.7 rad 本文方法: converged = ", s27["converged"],
            "  final_fraction = ", s27["final_fraction"],
            "  → 图上止于 ", round(stall_angle, digits = 3), " rad")

    println("\n[验收] PNG 规格")
    for path in (fig04, fig05)
        wpx, hpx, dpi = png_size_dpi(path)
        println("  ", basename(path), ": ", wpx, " x ", hpx, " px, ", round(dpi, digits = 1),
                " dpi, ", round(wpx / dpi * 2.54, digits = 2), " x ",
                round(hpx / dpi * 2.54, digits = 2), " cm")
    end
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    main()
end
