# 算例 1 的图：5 个工况 × 3 种算法（修订前 / 修订后 / 扭转弹簧法）
#
# 每个子图画变形后的网格（深色实线），叠加参考网格（灰色虚线），翻转单元填红。
#
# 用法：julia --startup-file=no examples/plot_case0_figs.jl [输出目录] [选项]
#   [输出目录]              默认 result/benchmark/case0/
#   --methods new,tsm       选择列（默认 new,old,tsm，即修订前三列图）
#   --out fig02.png         输出文件名（默认 fig02.png，不会覆盖别的文件）
#   --tags                  在每格左上角加 (a)(b)... 面板标签（默认关）
#   --dpi N                 输出分辨率（默认 300，保持旧行为）
# 输出：<输出目录>/<--out>
#
# 论文返修用的两列图：
#   julia --startup-file=no examples/plot_case0_figs.jl \
#         --methods new,tsm --out fig02_two_panel.png --tags

using Printf

include(joinpath(@__DIR__, "..", "src", "AddIns.jl"))
include(joinpath(@__DIR__, "benchmark_model.jl"))

const REPO = normpath(joinpath(@__DIR__, ".."))
const OUTROOT = joinpath(REPO, "result", "benchmark", "case0")

read_nodes(path) = begin
    d = readdlm(path, ',', Float64; skipstart = 1)
    [(d[i, 2], d[i, 3]) for i in 1:size(d, 1)]
end

read_elements(path) = begin
    d = readdlm(path, ',', Float64; skipstart = 1)
    [Int.(d[k, 3:5]) for k in 1:size(d, 1)]
end

function signed_area(p, ids)
    (x1, y1) = p[ids[1]]; (x2, y2) = p[ids[2]]; (x3, y3) = p[ids[3]]
    return 0.5 * ((x2 - x1) * (y3 - y1) - (x3 - x1) * (y2 - y1))
end

function draw_panel!(ax, P0, tris, P, flipped)
    for ids in tris
        n1, n2, n3 = ids
        xs = [P[n1][1], P[n2][1], P[n3][1]]
        ys = [P[n1][2], P[n2][2], P[n3][2]]
        ids in flipped && ax.fill(xs, ys, color = "#ff9c9c", zorder = 1)
        ax.plot([xs[1], xs[2], xs[3], xs[1]], [ys[1], ys[2], ys[3], ys[1]],
                color = "#1f3b57", lw = 0.6, zorder = 3)
    end
    for ids in tris
        n1, n2, n3 = ids
        ax.plot([P0[n1][1], P0[n2][1], P0[n3][1], P0[n1][1]],
                [P0[n1][2], P0[n2][2], P0[n3][2], P0[n1][2]],
                color = "#c9c9c9", lw = 0.5, ls = "--", zorder = 2)
    end
    ax.set_aspect("equal")
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ("top", "right", "bottom", "left")
        ax.spines[sp].set_visible(false)
    end
    return ax
end

"""解析命令行：位置参数（输出目录）+ --methods / --out / --tags / --dpi。"""
function parse_args(args)
    outdir = OUTROOT
    outname = "fig02.png"
    methods = [m for (m, _) in BENCH_METHODS]
    tags = false
    dpi = 300
    i = 1
    while i <= length(args)
        a = args[i]
        if a == "--methods"
            i += 1
            i <= length(args) || error("--methods 需要一个值，例如 new,tsm")
            methods = String.(split(args[i], ","))
        elseif a == "--out"
            i += 1
            i <= length(args) || error("--out 需要一个文件名")
            outname = args[i]
        elseif a == "--tags"
            tags = true
        elseif a == "--dpi"
            i += 1
            i <= length(args) || error("--dpi 需要一个整数，例如 600")
            dpi = tryparse(Int, args[i])
            dpi === nothing && error("--dpi 需要一个整数，例如 600（收到 $(args[i])）")
            dpi > 0 || error("--dpi 必须为正整数（收到 $(dpi)）")
        elseif startswith(a, "--")
            error("未知参数 $(a)；可用：--methods new,tsm  --out 文件名  --tags  --dpi N")
        else
            outdir = a
        end
        i += 1
    end
    known = [m for (m, _) in BENCH_METHODS]
    for m in methods
        m in known || error("未知方法 $(m)；可用：$(join(known, ", "))")
    end
    isempty(methods) && error("--methods 不能为空")
    return outdir, outname, methods, tags, dpi
end

function main(args)
    outdir, outname, methods, tags, dpi = parse_args(args)
    fig_dir = joinpath(outdir)
    panel = [(m, h) for (m, h) in BENCH_METHODS if m in methods]

    P0pts, tris = build_benchmark()
    P0 = [(p.x, p.y) for p in P0pts]
    dids = [t.PID for t in tris]
    A0 = [signed_area(P0, ids) for ids in dids]

    nrow, ncol = length(BENCH_CASES), length(panel)
    # 列数变化时按比例缩宽度，保持单格物理尺寸与旧三列图一致
    figw = 3.2 * ncol
    fig, axes = plt.subplots(nrow, ncol, figsize = (figw, 8.4),
                             squeeze = false);

    tagletter(k) = string('(', Char('a' + (k - 1)), ')')

    for (r, (cname, disp, label)) in enumerate(BENCH_CASES)
        dir = joinpath(OUTROOT, cname)
        meshes = Dict{String, Vector{Tuple{Float64, Float64}}}()
        Js = Dict{String, Vector{Float64}}()
        for (meth, _) in panel
            P = read_nodes(joinpath(dir, "$(meth)_nodes.csv"))
            meshes[meth] = P
            Js[meth] = signed_area.(Ref(P), dids) ./ A0
        end
        # 行内统一坐标范围（只统计显示出来的列）
        allpts = copy(P0)
        for m in keys(meshes)
            allpts = vcat(allpts, meshes[m])
        end
        xlim = (minimum(first.(allpts)) - 0.4, maximum(first.(allpts)) + 0.4)
        ylim = (minimum(last.(allpts)) - 0.4, maximum(last.(allpts)) + 0.4)

        for (c, (meth, header)) in enumerate(panel)
            ax = axes[r, c]
            P = meshes[meth]
            J = Js[meth]
            flipped = Set(dids[k] for k in eachindex(J) if J[k] < 0)
            draw_panel!(ax, P0, dids, P, flipped)
            ax.set_xlim(xlim...); ax.set_ylim(ylim...)

            x1, y1 = P0[3]; x2, y2 = P[3]
            ax.annotate("", xy = (x2, y2), xytext = (x1, y1),
                        arrowprops = Dict("arrowstyle" => "-|>", "color" => "#d62728",
                                          "lw" => 1.8, "shrinkA" => 0, "shrinkB" => 0),
                        zorder = 5)
            ax.plot([x1], [y1], "o", ms = 3.5, color = "#d62728", zorder = 6)

            r == 1 && ax.set_title(header, fontsize = 9.5, pad = 6)
            if c == 1
                ax.text(ncol == 2 ? -0.13 : -0.20, 0.5, label, transform = ax.transAxes,
                        rotation = 90, va = "center", ha = "center", fontsize = 9)
            end
            if tags
                ax.text(0.02, 0.98, tagletter((r - 1) * ncol + c), transform = ax.transAxes,
                        va = "top", ha = "left", fontsize = 9, fontweight = "bold",
                        color = "#333333")
            end
        end
    end

    fig.tight_layout(h_pad = 0.55, w_pad = 0.3)
    mkpath(fig_dir)
    out = joinpath(fig_dir, outname)
    fig.savefig(out, dpi = dpi, bbox_inches = "tight")
    println("已写出: ", out)
    println("dpi: ", dpi)
    println("列: ", join([h for (_, h) in panel], " | "))
end

main(ARGS)
