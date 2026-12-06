#=
  网格变形可视化
------------------------------------------------------------------------------------------
  两个用途，都不参与计算：
    * 逐步动画：open_live_figure + update_live!，求解每推进一步就重画一次窗口
    * 最终对比图：plot_deformation，变形前后四宫格存 PNG
  依赖 src/utils/utils.jl 的 showWholeMesh + DrawSurface（已由 AddIns.jl 加载）。
=#

"""
运动边界在初始位置与变形后位置的包围盒（外扩 25%）。用来给聚焦视图定窗口。
"""
function deformation_window(moved::Vector{Point}, Pafter::Vector{Point})
    ids = Set(p.id for p in moved)
    after = [p for p in Pafter if p.id in ids]
    xs = vcat([p.x for p in moved], [p.x for p in after])
    ys = vcat([p.y for p in moved], [p.y for p in after])
    pad = 0.25 * max(maximum(xs) - minimum(xs), maximum(ys) - minimum(ys))
    return [minimum(xs) - pad, maximum(xs) + pad, minimum(ys) - pad, maximum(ys) + pad]
end

"""
打开一个复用的交互窗口（逐步动画用），返回 fig。
"""
function open_live_figure(; figsize = (13.0, 5.2), dpi = 100)
    plt.ion()
    plt.close("all")     # 重复运行时先关掉上一轮的窗口，避免堆积
    return plt.figure(figsize = figsize, dpi = dpi)
end

"""
把当前网格画进交互窗口：左边全局，右边运动物体局部放大。停顿 delay 秒后返回。

局部窗口随运动边界扩大，不会缩回去。
"""
function update_live!(fig, P::Vector{Point}, M::Vector{MeshUnit}, moved::Vector{Point};
                      label::String = "", delay::Float64 = 0.0, linewidth::Float64 = 0.3)
    plt.figure(fig.number)
    plt.clf()

    plt.subplot(1, 2, 1)
    showWholeMesh(P, M; color = "#2E6FB5", linewidth = linewidth,
                  showticks = false, cover = false)
    plt.title(label == "" ? "global" : "global  |  " * label, fontsize = 10)

    plt.subplot(1, 2, 2)
    showWholeMesh(P, M; color = "#2E6FB5", linewidth = 2 * linewidth,
                  showticks = false, cover = false, enlarge = deformation_window(moved, P))
    plt.title("local", fontsize = 10)

    # 用 draw + flush_events 而不是 plt.pause：pause 在 Windows/Tk 上单帧要 3~10 s
    fig.canvas.draw()
    fig.canvas.flush_events()
    delay > 0 && sleep(delay)
    return nothing
end

"""
变形前后对比图：上排整体视图，下排聚焦运动边界。返回保存路径。

- P0, M0：变形前网格；P1, M1：变形后网格
- moved：运动的边界点（变形前的坐标），用来决定聚焦框
"""
function plot_deformation(outdir::String, tag::String,
                          P0::Vector{Point}, M0::Vector{MeshUnit},
                          P1::Vector{Point}, M1::Vector{MeshUnit},
                          moved::Vector{Point};
                          dpi::Int = 200, linewidth::Float64 = 0.15)
    mkpath(outdir)
    zoom = deformation_window(moved, P1)

    fig = plt.figure(figsize = (11.0, 8.4), dpi = dpi)
    panels = ((P0, M0, "#8C8C8C", "initial"), (P1, M1, "#2E6FB5", "deformed"))
    for (k, (P, M, color, title)) in enumerate(panels)
        plt.subplot(2, 2, k)
        showWholeMesh(P, M; color = color, linewidth = linewidth,
                      showticks = false, cover = false, dpi = dpi)
        plt.title(title, fontsize = 11)

        plt.subplot(2, 2, k + 2)
        showWholeMesh(P, M; color = color, linewidth = 2 * linewidth,
                      showticks = true, cover = false, enlarge = zoom, dpi = dpi)
    end
    path = joinpath(outdir, "$(tag)_deform.png")
    plt.savefig(path, dpi = dpi, bbox_inches = "tight")
    plt.close(fig)       # 只关自己的图，保留逐步动画的窗口
    return path
end
