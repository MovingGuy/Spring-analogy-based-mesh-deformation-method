#############################
#         工具函数         #
#############################
using PyPlot,LinearAlgebra
colorMap = ["#4472C4", "red", "green", "cyan", "magenta", "gray", "darkblue", "darkred", "darkgreen", "darkcyan", "darkmagenta","blue", "orange", "brown", "pink", "purple", "lightblue", "lightgreen", "lightgray", "violet", "maroon", "teal","sandybrown", "darkorchid", "papayawhip", "chocolate", "palevioletred",  "lightcoral", "lightsteelblue", "tomato", "blueviolet", "beige", "lavenderblush"]
colorMap = ["#4A7BB6","#FED082",  "#FF00FF", "#800000", "#808000", "#800080", "#008080", "#000080", "#FF4500", "#DA70D6", "#FFD700", "#2E8B57", "#4B0082", "#8B4513", "#00FF00"]
domainColor = ["Blues","Greens","Greys","Oranges","Purples","Reds"]#域颜色绘
# 绘制线段
function DrawLine(L::Line;Text=0,color="black", linewidth=1.0, linestyle="-",showLineIndex=false,shouArrow=false)
    plt.axis("equal")
    plt.plot([L.p1.x,L.p2.x],[L.p1.y,L.p2.y],color=color, linewidth=linewidth, linestyle=linestyle)
    if showLineIndex==true
        midpoint=[L.p1.x+L.p2.x,L.p1.y+L.p2.y]/2
        plt.text(midpoint[1],midpoint[2],"$(Text)")        
    end
    if shouArrow==true
        midpoint=[L.p1.x+L.p2.x,L.p1.y+L.p2.y]/2
        annotate("", xy=midpoint, xytext=[L.p1.x,L.p1.y], arrowprops=Dict(:arrowstyle=>"->"))
    end    
    return nothing
end
function DrawLine(L::Front;Text=0,color="black", linewidth=1.0, linestyle="-",showLineIndex=false,shouArrow=false,showNormal=false)
    plt.axis("equal")
    plt.plot([L.p1.x,L.p2.x],[L.p1.y,L.p2.y],color=color, linewidth=linewidth, linestyle=linestyle)
    if showLineIndex==true
        midpoint=[L.p1.x+L.p2.x,L.p1.y+L.p2.y]/2
        plt.text(midpoint[1],midpoint[2],"$(Text)")        
    end
    if shouArrow==true
        midpoint=[L.p1.x+L.p2.x,L.p1.y+L.p2.y]/2
        annotate("", xy=midpoint, xytext=[L.p1.x,L.p1.y], arrowprops=Dict(:arrowstyle=>"->"))
    end    
    if showNormal==true
        arrow(L.p1,L.p2,L.fn)
    end
    return nothing
end

function DrawLine(Lines::Union{Vector{Line},Vector{Front}};color="black", linewidth=1.0, linestyle="-",shouArrow=false,showLineIndex=false,showNormal=false)
    plt.axis("equal")
    p1x,p2x=map(l->l.p1.x,Lines),map(l->l.p2.x,Lines)
    p1y,p2y=map(l->l.p1.y,Lines),map(l->l.p2.y,Lines)
    # 创建用于传入 plt.plot 的坐标序列
    x_vals = vcat(p1x', p2x', fill(NaN, length(p1x))') |> vec
    y_vals = vcat(p1y', p2y', fill(NaN, length(p1y))') |> vec#为了避免绘制连续的折线，可以在每条线段之间插入一个 NaN 来中断绘图。这是为了告诉 plt.plot 不要将不同线段连接在一起
    plt.plot(x_vals,y_vals,color=color,linewidth=linewidth,linestyle=linestyle)
    if showLineIndex == true
        for (index,line) in enumerate(Lines) 
            midpoint=[line.p1.x+line.p2.x,line.p1.y+line.p2.y]/2
            plt.text(midpoint[1],midpoint[2],"$(index)",color="red")
        end
    end
    if showNormal == true
        for (index,line) in enumerate(Lines) 
            arrow(line.p1,line.p2,line.fn)
        end
        
    end
    if shouArrow == true
        for (index,line) in enumerate(Lines) 
            midpoint=[line.p1.x+line.p2.x,line.p1.y+line.p2.y]/2
            annotate("", xy=midpoint, xytext=[line.p1.x,line.p1.y], arrowprops=Dict(:arrowstyle=>"->"))
        end
        
    end
    return nothing
end
function DrawLine(Lines::Set{Front};color="black", linewidth=1.0, linestyle="-",shouArrow=false,showLineIndex=false,showNormal=false)
    plt.axis("equal")
    for (index,line) in enumerate(Lines) 
        plt.plot([line.p1.x,line.p2.x],[line.p1.y,line.p2.y],color=color, linewidth=linewidth, linestyle=linestyle)
        if showNormal==true
            arrow(line.p1,line.p2,line.fn)
        end
        if showLineIndex==true
            midpoint=[line.p1.x+line.p2.x,line.p1.y+line.p2.y]/2
            plt.text(midpoint[1],midpoint[2],"$(index)",color="red")
        end        
        if shouArrow==true
            midpoint=[line.p1.x+line.p2.x,line.p1.y+line.p2.y]/2
            annotate("", xy=midpoint, xytext=[line.p1.x,line.p1.y], arrowprops=Dict(:arrowstyle=>"->"))
        end
    end
    return nothing
end
function DrawLine(Lines::Matrix{Int64},node::Matrix{Float64};color="black", linewidth=1.0, linestyle="-",showbdyIndex=false)
    plt.axis("equal")
    p1x,p2x=node[Lines[:,1],1],node[Lines[:,2],1]
    p1y,p2y=node[Lines[:,1],2],node[Lines[:,2],2]
    # 创建用于传入 plt.plot 的坐标序列
    x_vals = vcat(p1x', p2x', fill(NaN, length(p1x))') |> vec
    y_vals = vcat(p1y', p2y', fill(NaN, length(p1y))') |> vec#为了避免绘制连续的折线，可以在每条线段之间插入一个 NaN 来中断绘图。这是为了告诉 plt.plot 不要将不同线段连接在一起
    plt.plot(x_vals,y_vals,color=color,linewidth=linewidth,linestyle=linestyle)
    return nothing
end
# 绘制点
function DrawPoint(P::Point;Text=0,color="black", linewidth=1.0, linestyle="-",showPointIndex=false,markersize=20)
    plt.axis("equal")
    plt.scatter(P.x,P.y,color=color, linewidth=linewidth, linestyle=linestyle,s=markersize)
    if Text!=0
        plt.text(P.x,P.y,"$(Text)")
    end
    if showPointIndex==true
        plt.text(P.x,P.y,"$(P.id)")        
    end
    return nothing
end
function DrawPoint(Points::Vector{Point};color="black", linewidth=1.0, linestyle="-",markersize=20,showNumIndex=false,showPointIndex=false)
    plt.axis("equal")
    for (index,point) in enumerate(Points)
        if color=="black"
            if index>length(colorMap)
                push!(colorMap,colorMap[Int64(round(rand()*10)+1)])
            end
            plt.scatter(point.x,point.y,color=colorMap[index], linewidth=linewidth, linestyle=linestyle,s=markersize)
        else
            plt.scatter(point.x,point.y,color=color, linewidth=linewidth, linestyle=linestyle,s=markersize)
        end
        
        if showNumIndex==true
            plt.text(point.x,point.y,"$(index)")            
        end
        if showPointIndex==true
            plt.text(point.x,point.y,"$(point.id)")                        
        end
    end
    return nothing
end

#绘制三角形面
function DrawSurface(Ttris::Triangle;color="black", linewidth=1.0, linestyle="-")
    Ttri=Ttris
    plt.axis("equal")
    DrawLine(Line(Ttri.p1,Ttri.p2,[],[]),color=color, linewidth=linewidth, linestyle=linestyle)
    DrawLine(Line(Ttri.p2,Ttri.p3,[],[]),color=color, linewidth=linewidth, linestyle=linestyle)
    DrawLine(Line(Ttri.p3,Ttri.p1,[],[]),color=color, linewidth=linewidth, linestyle=linestyle)  
    return nothing
end
function DrawSurface(Ttris::Vector{Triangle};color="black", linewidth=1.0, linestyle="-",showtriIndex=false)
    plt.axis("equal")
    # 设置边界距离
    for (index,Ttri) in enumerate(Ttris) 
        DrawLine(Line(Ttri.p1,Ttri.p2,[],[]),color=color, linewidth=linewidth, linestyle=linestyle)
        DrawLine(Line(Ttri.p2,Ttri.p3,[],[]),color=color, linewidth=linewidth, linestyle=linestyle)
        DrawLine(Line(Ttri.p3,Ttri.p1,[],[]),color=color, linewidth=linewidth, linestyle=linestyle)
        if showtriIndex==true
            midpoint=[Ttri.p1.x+Ttri.p2.x+Ttri.p3.x,Ttri.p1.y+Ttri.p2.y+Ttri.p3.y]/3
            plt.text(midpoint[1],midpoint[2],"$(index)")
        end        
    end
    return nothing
end
function DrawSurface(Ttri::opTriangle;color="black", linewidth=1.0, linestyle="-",showtriIndex=false)
    plt.axis("equal")
    plt.triplot([Ttri.p1.x,Ttri.p2.x,Ttri.p3.x],[Ttri.p1.y,Ttri.p2.y,Ttri.p3.y], [1 2 3].-1, linestyle, lw=linewidth,color=color) 
    if showtriIndex==true
        midpoint=[Ttri.p1.x+Ttri.p2.x+Ttri.p3.x,Ttri.p1.y+Ttri.p2.y+Ttri.p3.y]/3
        plt.text(midpoint[1],midpoint[2],"$(Ttri.id),$(Ttri.Near)")
    end
    return nothing
end
function DrawSurface(Ttris::Vector{opTriangle};color="black", linewidth=1.0, linestyle="-",showNumIndex=false,showtriIndex=false)
    plt.axis("equal")
    for (index,Ttri) in enumerate(Ttris) 
        plt.triplot([Ttri.p1.x,Ttri.p2.x,Ttri.p3.x],[Ttri.p1.y,Ttri.p2.y,Ttri.p3.y], [1 2 3].-1, linestyle, lw=linewidth,color=color)
        if showNumIndex==true
            midpoint=[Ttri.p1.x+Ttri.p2.x+Ttri.p3.x,Ttri.p1.y+Ttri.p2.y+Ttri.p3.y]/3
            plt.text(midpoint[1],midpoint[2],"$(index)")
        end        
        if showtriIndex==true
            midpoint=[Ttri.p1.x+Ttri.p2.x+Ttri.p3.x,Ttri.p1.y+Ttri.p2.y+Ttri.p3.y]/3
            plt.text(midpoint[1],midpoint[2],"$(Ttri.id),$(Ttri.Near)")
        end
    end
    return nothing
end
function DrawSurface(Ttris::Vector{MeshUnit};color="black", linewidth=1.0, linestyle="-",showNumIndex=false)
    plt.axis("equal")
    for (index,Ttri) in enumerate(Ttris) 
        plt.triplot([Ttri.p1.x,Ttri.p2.x,Ttri.p3.x],[Ttri.p1.y,Ttri.p2.y,Ttri.p3.y], [1 2 3].-1, linestyle, lw=linewidth,color=color)
        if showNumIndex==true
            midpoint=[Ttri.p1.x+Ttri.p2.x+Ttri.p3.x,Ttri.p1.y+Ttri.p2.y+Ttri.p3.y]/3
            plt.text(midpoint[1],midpoint[2],"$(index)")
        end        
    end
    return nothing
end
using PyCall
@pyimport matplotlib.font_manager as fm
@pyimport matplotlib.tri as tri
@pyimport matplotlib.colors as co 
@pyimport matplotlib.ticker as ticker
function DrawSurface(node::Matrix{Float64}, element::Matrix{Int64};
                     showtext=false, color="black", linewidth=1.0,
                     showPoint=true, regin="0", fontsize=18,
                     showticks=true, showborder=true,
                     margins=[0.05,0.05,0.95,0.95],
                     max_tick_bins=5,
                     xlabel="", ylabel="", 
                     labelsize=10) # New parameter for controlling tick numbers
    shape = size(element, 2)
    if shape == 3
        ax = plt.gca()
        ax.set_aspect("equal", adjustable="box")

        if showPoint == true
            ax.triplot(node[:, 1], node[:, 2], element .- 1, "ko-", lw=linewidth, color=color, label=regin)
        else
            ax.triplot(node[:, 1], node[:, 2], element .- 1, "-", lw=linewidth, color=color, label=regin)
        end

        for i = 1:size(node, 1)
            if showtext == true
                ax.text(node[i, 1], node[i, 2], "$(i)")
            end
        end

        if regin != "0"
            ax.legend()
        end

        if showticks == true
            font_prop = fm.FontProperties(family="Times New Roman", size=fontsize)

            # Set ticks to be inward and apply font properties
            ax.tick_params(axis="x", labelsize=fontsize, direction="in")
            ax.tick_params(axis="y", labelsize=fontsize, direction="in")

            # Control the number of ticks
            # MaxNLocator(nbins=N) tries to create N intervals (N+1 ticks)
            # but prioritizes "nice" numbers.
            # nbins=4 typically gives 4-5 ticks.
            # nbins=5 typically gives 5-6 ticks.
            # We aim for 4-6 ticks, so nbins=5 is a good choice.
            x_locator = ticker.MaxNLocator(nbins=max_tick_bins, prune="both") # prune removes ticks at the edges if too close
            y_locator = ticker.MaxNLocator(nbins=max_tick_bins, prune="both")
            ax.xaxis.set_major_locator(x_locator)
            ax.yaxis.set_major_locator(y_locator)

            # Apply font properties to tick labels (after locators are set, as locators might change tick instances)
            plt.draw() # Ensure ticks are generated before trying to get labels
            for label in ax.get_xticklabels()
                label.set_fontproperties(font_prop)
            end
            for label in ax.get_yticklabels()
                label.set_fontproperties(font_prop)
            end
        else
            # plt.axis("off") # 这会隐藏边框和刻度
            ax.set_xticks([])
            ax.set_yticks([])
        end
         # 设置坐标轴标签
        if xlabel != "" || ylabel != ""
            # 确定标签字体大小
            label_fontsize = labelsize > 0 ? labelsize : fontsize
            label_font_prop = fm.FontProperties(family="Times New Roman", size=label_fontsize)
            if xlabel != ""
                ax.set_xlabel(xlabel, fontproperties=label_font_prop)
            end
            if ylabel != ""
                ax.set_ylabel(ylabel, fontproperties=label_font_prop)
            end
        end

        if !showborder
            ax.spines["top"].set_visible(false)
            ax.spines["right"].set_visible(false)
            ax.spines["bottom"].set_visible(false)
            ax.spines["left"].set_visible(false)
        end
        plt.subplots_adjust(left=margins[1], bottom=margins[2], right=margins[3], top=margins[4])
    else
        @info("当前网格信息数为：$shape, 请检查是否为三角形网格，或者element中包含域标签")
    end
end

"""
按照统一设置显示完整网格
"""
function showWholeMesh(Points::Vector{Point},Meshs::Union{Vector{MeshUnit},Vector{Triangle}};color="",enlarge=[],linewidth=1.0,name="",showPoints=false,diff=false,markersize=20,c="",cover=true,figerSize=[],margins=[0.05,0.05,0.95,0.95],fontsize=12,showticks=true,ticklabel=[],labelsize=10,showborder=true,dpi=300)
    if figerSize!=[]
        plt.figure(figsize=(figerSize[1], figerSize[2]),dpi=dpi)
    end
    if cover 
        plt.clf()
    end
    nodeNew,elementNew=TurnMeshToElement(Points,Meshs)
    if diff==false
        for i in unique(elementNew[:,end])
            index=findall(x->x[end]==i,eachrow(elementNew))
            if ticklabel!=[]
                if color==""
                    DrawSurface(nodeNew,elementNew[index,1:end-1],color=colorMap[i],linewidth=linewidth,showPoint=false,fontsize=fontsize,showborder=showborder,showticks=showticks,xlabel=ticklabel[1],ylabel=ticklabel[2],labelsize=labelsize,margins=margins)
                else
                    DrawSurface(nodeNew,elementNew[index,1:end-1],color=color,linewidth=linewidth,showPoint=false,fontsize=fontsize,showborder=showborder,showticks=showticks,xlabel=ticklabel[1],ylabel=ticklabel[2],labelsize=labelsize,margins=margins)
                end
            else
                if color==""
                    DrawSurface(nodeNew,elementNew[index,1:end-1],color=colorMap[i],linewidth=linewidth,showPoint=false,fontsize=fontsize,showborder=showborder,showticks=showticks,margins=margins)
                else
                    DrawSurface(nodeNew,elementNew[index,1:end-1],color=color,linewidth=linewidth,showPoint=false,fontsize=fontsize,showborder=showborder,showticks=showticks,margins=margins)
                end
            end
        end 
    end
    if showPoints==true
        if c==""
            plt.scatter(nodeNew[:,1],nodeNew[:,2], linewidth=linewidth, s=markersize)
        else
            plt.scatter(nodeNew[:,1],nodeNew[:,2], linewidth=linewidth, s=markersize,c=c)
        end
    end
    
    if enlarge!=[]
        plt.xlim(enlarge[1], enlarge[2])
        plt.ylim(enlarge[3], enlarge[4])
    end

    
    if name!=""
        plt.text(0.95, 0.05, name, ha="right", va="bottom", transform=plt.gca().transAxes, fontsize=12, color="black")
    end   
    return nothing
end
"""
根据三角形质量显示三角形质量域图
输入：Points网格节点，mesh网格，q与网格对应的质量向量，figerSize绘图尺寸，cmap颜色表
"""
function showTriQuality(Points::Vector{Point},Meshs::Vector{MeshUnit},q;figerSize=[],cmap="",enlarge=[],figName="",fontsize=12,showticks=true,showMesh=true,Reversal=false,dpi=300,linewidth=linewidth)
    #数据处理
    min_q=minimum(q)#获取最小质量
    max_q=maximum(q)#获取最大质量
    # 提取点的 x 和 y 坐标
    x = [p.x for p in Points]
    y = [p.y for p in Points]

    triangles = hcat([m.PID .- 1 for m in Meshs]...)'#提取网格PID，适应python
    #绘图
    if figerSize!=[]
        plt.figure(figsize=(figerSize[1], figerSize[2]),dpi=dpi)
    end
    # 定义颜色
    if cmap==""
        if Reversal
            colors = ["#00C500", "#FEFF00", "#B40000"]  # 红 -> 黄 -> 绿
        else
            colors = ["#B40000", "#FEFF00", "#00C500"]  # 绿 -> 黄 -> 红
        end
        
        # 创建自定义色表
        cmap = co.LinearSegmentedColormap.from_list("custom_cmap", colors, N=256)  # N=256 表示256级渐变
    end
    
    plt.tripcolor(x, y, triangles, q, cmap=cmap)# 添加颜色条，显示质量值与颜色的对应关系
    
    cbar=plt.colorbar(location="right", pad=0.01)#添加图例
    if figName!=""
        cbar.set_label(figName, fontsize=fontsize, family="Times new Roman")# 设置图例的名、字号、字体
    end
    
    ticks = range(min_q, stop=max_q, length=8)#设置图例刻度范围和数量
    cbar.set_ticks(ticks)
    cbar.set_ticklabels([string(round(t, digits=2)) for t in ticks])
    
    font_prop = fm.FontProperties(family="Times new Roman", size=fontsize)  # 设置图例刻度的字体、字号
    for label in cbar.ax.get_yticklabels()
        label.set_fontproperties(font_prop)# 应用字体到每个刻度标签
    end
    if showMesh == true
        showWholeMesh(Points,Meshs,cover=false,color="black",enlarge=enlarge,showticks=showticks,fontsize=fontsize,linewidth=linewidth)
    end
    
    fig = plt.gcf()
    return fig
end
function drawTriQuality(Points::Vector{Point}, Meshs::Vector{MeshUnit}, q;
    # 图形设置
    figsize=[], cmap="", enlarge=[],
    
    # 云图设置  
    figName="", colorbarTicks=8,Reversal=false,
    
    # 网格设置
    showMesh=true, meshColor="black", linewidth=1.0, 
    showPoint=false, showText=false,dpi=300,
    
    # 坐标轴设置
    fontsize=12, showticks=true,
    
    # 网格线控制（新增）
    showGrid=false, gridColor="gray", gridAlpha=0.3, gridLinewidth=0.5,
    margins=[0.02,0.02,0.98,0.98]
)
    # 数据处理
    min_q, max_q = extrema(q)
    x = [p.x for p in Points]
    y = [p.y for p in Points]
    triangles = hcat([m.PID .- 1 for m in Meshs]...)'
    
    # 创建图形
    figsize != [] && plt.figure(figsize=(figsize[1], figsize[2]),dpi=dpi)
    
    # 设置颜色映射
    if cmap == ""
        if Reversal
            colors = ["#00C500", "#FEFF00", "#B40000"]#红 -> 黄 -> 绿
        else
            colors = ["#B40000", "#FEFF00", "#00C500"]#绿 -> 黄 -> 红
        end
        
        cmap = co.LinearSegmentedColormap.from_list("custom_cmap", colors, N=256)
    end
    
    # 绘制云图
    plt.tripcolor(x, y, triangles, q, cmap=cmap)
    plt.axis("equal")
    
    # 添加颜色条
    cbar = plt.colorbar(location="right", pad=0.01)
    figName != "" && cbar.set_label(figName, fontsize=fontsize, family="Times New Roman")
    
    # 设置颜色条刻度
    ticks = range(min_q, stop=max_q, length=colorbarTicks)
    cbar.set_ticks(ticks)
    cbar.set_ticklabels([string(round(t, digits=2)) for t in ticks])
    
    font_prop = fm.FontProperties(family="Times New Roman", size=fontsize)
    for label in cbar.ax.get_yticklabels()
        label.set_fontproperties(font_prop)
    end
    
    # 绘制网格
    if showMesh
        marker = showPoint ? "ko-" : "-"
        plt.triplot(x, y, triangles, marker, lw=linewidth, color=meshColor)
        
        # 显示节点文本
        if showText
            for i in 1:length(Points)
                plt.text(x[i], y[i], "$(i)")
            end
        end
    end
    
    # 网格线控制（新增功能）
    if showGrid
        plt.grid(true, color=gridColor, alpha=gridAlpha, linewidth=gridLinewidth)
    end
    
    # 坐标轴设置
    if showticks
        plt.xticks(fontproperties=font_prop)
        plt.yticks(fontproperties=font_prop)
    else
        plt.axis("off")
        plt.xticks([])
        plt.yticks([])
    end
    
    # 设置显示范围
    enlarge != [] && (plt.xlim(enlarge[1], enlarge[2]); plt.ylim(enlarge[3], enlarge[4]))
    
    plt.subplots_adjust(left=margins[1], bottom=margins[2], right=margins[3], top=margins[4])
    
    return plt.gcf()
end

"""
绘制平滑无网格云图
"""
function drawSmoothContour(Points::Vector{Point}, Meshs::Vector{MeshUnit}, q;
    figsize=[], cmap="", figName="", 
    contourLevels=20, colorbarTicks=8,Reversal=false,
    fontsize=12, showticks=true, enlarge=[],dpi=300
)
    # 数据处理
    x = [p.x for p in Points]
    y = [p.y for p in Points]
    triangles = hcat([m.PID .- 1 for m in Meshs]...)'
    
    # 自动判断数据类型并转换
    nNodes = length(Points)
    nElements = length(Meshs)
    
    if length(q) == nElements
        # 基于单元的数据，转换为基于节点的数据
        q_nodal = elementValueToNode(Points, Meshs, q)
    elseif length(q) == nNodes
        # 基于节点的数据，直接使用
        q_nodal = q
    else
        error("q 数组长度 ($(length(q))) 既不匹配节点数 ($nNodes) 也不匹配单元数 ($nElements)")
    end
    
    min_q, max_q = extrema(q_nodal)
    
    # 创建图形
    figsize != [] && plt.figure(figsize=(figsize[1], figsize[2]),dpi=dpi)
    
    # 设置颜色映射
    if cmap == ""
        if Reversal
            colors = ["#00C500", "#FEFF00", "#B40000"]#红 -> 黄 -> 绿
        else
            colors = ["#B40000", "#FEFF00", "#00C500"]#绿 -> 黄 -> 红
        end
        
        cmap = co.LinearSegmentedColormap.from_list("custom_cmap", colors, N=256)
    end
    
    # 绘制平滑云图
    levels = range(min_q, stop=max_q, length=contourLevels)
    plt.tricontourf(x, y, triangles, q_nodal, levels=levels, cmap=cmap)
    plt.axis("equal")
    
    # 添加颜色条
    cbar = plt.colorbar(location="right", pad=0.01)
    figName != "" && cbar.set_label(figName, fontsize=fontsize, family="Times New Roman")
    
    # 设置颜色条刻度
    ticks = range(min_q, stop=max_q, length=colorbarTicks)
    cbar.set_ticks(ticks)
    cbar.set_ticklabels([string(round(t, digits=2)) for t in ticks])
    
    # 设置字体
    font_prop = fm.FontProperties(family="Times New Roman", size=fontsize)
    for label in cbar.ax.get_yticklabels()
        label.set_fontproperties(font_prop)
    end
    
    # 坐标轴设置
    if showticks
        plt.xticks(fontproperties=font_prop)
        plt.yticks(fontproperties=font_prop)
    else
        plt.xticks([])
        plt.yticks([])
    end
    
    # 设置显示范围
    enlarge != [] && (plt.xlim(enlarge[1], enlarge[2]); plt.ylim(enlarge[3], enlarge[4]))
    
    plt.subplots_adjust(left=0.05, bottom=0.05, right=0.95, top=0.95)
    
    return plt.gcf()
end

# 辅助函数：将基于单元的数据转换为基于节点的数据
function elementValueToNode(Points::Vector{Point}, Meshs::Vector{MeshUnit}, elemData::Vector)
    nNodes = length(Points)
    nodeData = zeros(nNodes)
    nodeCount = zeros(Int, nNodes)
    
    # 将单元数据分配到节点（加权平均）
    for (i, mesh) in enumerate(Meshs)
        for nodeId in mesh.PID
            nodeData[nodeId] += elemData[i]
            nodeCount[nodeId] += 1
        end
    end
    
    # 计算节点平均值
    for i in 1:nNodes
        if nodeCount[i] > 0
            nodeData[i] /= nodeCount[i]
        end
    end
    
    return nodeData
end
"""
绘制几何中所有边界
- 输入：BDY边界组,showLineIndex显示线编号
"""
function DrawSepBdy(BDY::Union{Vector{Vector{Line}},Vector{Any}} ;showLineIndex=false,color="",linewidth="",linestyle="-", fontsize=10,max_tick_bins=6,figerSize=[],enlarge=[],margins=[0.05,0.05,0.95,0.95],showticks=true,ticklabel=[],labelsize=10,dpi=300)
    if figerSize!=[]
        plt.figure(figsize=(figerSize[1], figerSize[2]),dpi=dpi)
    end
    ax = plt.gca()
    ax.set_aspect("equal", adjustable="box")
    cmap = get_cmap("RdYlBu")
    n_colors = length(BDY) # 生成 30 种颜色
    if color==""
        colors = [cmap(i / (n_colors - 1)) for i in 0:(n_colors)]
    else
        colors = [color for i in 0:(n_colors)]
    end
    
    for (i,l) in enumerate(BDY)
        if linewidth==""
            DrawLine(l,color=colors[i+1],linewidth=(i%2==1 ? 4.0 : 1.6),linestyle=linestyle)
        else
            DrawLine(l,color=colors[i+1],linewidth=linewidth,linestyle=linestyle)
        end
        
        if showLineIndex==true
            midline=l[ceil(Int64,length(l)/2)]#取中间值
            midpoint=(midline.p1+midline.p2)/2
            plt.text(midpoint.x,midpoint.y,"$(i)")
        end
    end
    if showticks == true
        font_prop = fm.FontProperties(family="Times New Roman", size=fontsize)

        # Set ticks to be inward and apply font properties
        ax.tick_params(axis="x", labelsize=fontsize, direction="in")
        ax.tick_params(axis="y", labelsize=fontsize, direction="in")

        x_locator = ticker.MaxNLocator(nbins=max_tick_bins, prune="both") 
        y_locator = ticker.MaxNLocator(nbins=max_tick_bins, prune="both")
        ax.xaxis.set_major_locator(x_locator)
        ax.yaxis.set_major_locator(y_locator)

        plt.draw() # Ensure ticks are generated before trying to get labels
        for label in ax.get_xticklabels()
            label.set_fontproperties(font_prop)
        end
        for label in ax.get_yticklabels()
            label.set_fontproperties(font_prop)
        end
    else
        plt.axis("off") # 这会隐藏边框和刻度
    end
    # 设置坐标轴标签
    if ticklabel!=[]
        xlabel=ticklabel[1]
        ylabel=ticklabel[2]
         # 确定标签字体大小
        label_fontsize = labelsize > 0 ? labelsize : fontsize
        label_font_prop = fm.FontProperties(family="Times New Roman", size=label_fontsize)
        if xlabel != ""
            ax.set_xlabel(xlabel, fontproperties=label_font_prop)
        end
        if ylabel != ""
            ax.set_ylabel(ylabel, fontproperties=label_font_prop)
        end
    end
    
    if enlarge!=[]
        plt.xlim(enlarge[1], enlarge[2])
        plt.ylim(enlarge[3], enlarge[4])
    end
    plt.subplots_adjust(left=margins[1], bottom=margins[2], right=margins[3], top=margins[4])
end
function DrawSepBdy(BDY::Vector{Line};showLineIndex=false,color="",linewidth="",linestyle="-")
    cmap = get_cmap("RdYlBu")
    n_colors = length(BDY) # 生成 30 种颜色
    if color==""
        colors = [cmap(i / (n_colors - 1)) for i in 0:(n_colors)]
    else
        colors = [color for i in 0:(n_colors)]
    end
    
    for (i,l) in enumerate(BDY)
        if linewidth==""
            DrawLine(l,color=colors[i+1],linewidth=(i%2==1 ? 4.0 : 1.6),linestyle=linestyle)
        else
            DrawLine(l,color=colors[i+1],linewidth=linewidth,linestyle=linestyle)
        end
        
        if showLineIndex==true
            midpoint=(l.p1+l.p2)/2
            plt.text(midpoint.x,midpoint.y,"$(i)")
        end
    end
end


"""
递归的绘制整个四叉树
- 逻辑：如果有child，则不绘制当前节点
- 输入：quadtree::Quadtree整个四叉树
"""
function getQuadLine(quadtree::Quadtree,TreeStack::Vector{Quadtree};color="red",showCellNum=false)
    if length(quadtree.TreeNode)>1
        for tree in TreeStack[quadtree.TreeNode[2:end]]
            getQuadLine(tree,TreeStack,showCellNum=showCellNum)
        end
    else
        len=quadtree.len
        Anchor=quadtree.Anchor
        p1,p2,p3,p4=Point(Anchor[1],Anchor[2]),Point(Anchor[1]+len[1],Anchor[2]),Point(Anchor[1]+len[1],Anchor[2]+len[2]),Point(Anchor[1],Anchor[2]+len[2])
        # 增加计数器并获取当前编号
        Lines=Line[]#获取网格单元节点组成的线
        TreePoint=[p1,p2,p3,p4]
        for i in 1:4
            push!(Lines,Line(TreePoint[i],TreePoint[i%4+1]))
        end
        DrawLine(Lines,color=color)
        midPoint=sum(TreePoint)/4
        if showCellNum==true
            plt.text(midPoint.x,midPoint.y,"$(quadtree.id)")   
        end
    end
    return nothing
end
"""
绘制梯度图
"""
function Drawcontour(points::Vector{Point},values::Vector{Float64};showContours=false)
    # 获取所有背景网格点和密度值
    allnode,allrho = points ,values
    # 找到最小和最大密度值
    min_value = minimum(allrho)
    max_value = maximum(allrho)
    # 绘制梯度图
    contour_plot = plt.tricontourf(
        map(p -> p.x, allnode),
        map(p -> p.y, allnode),
        allrho,
        levels = 256,
        cmap = "jet",
        vmin = min_value,
        vmax = max_value
    )
    if showContours==true
        # 绘制等值线
        contour_lines = plt.tricontour(
            map(p -> p.x, allnode), 
            map(p -> p.y, allnode), 
            allrho, 
            levels = 10,  # 控制等值线的数量
            colors = "black"  # 等值线的颜色
        )
        # 标注每条等值线的值
        plt.clabel(contour_lines, inline = true, fontsize = 23,colors="black")
    end
    # 设置等轴比例
    plt.axis("equal")
    # 添加颜色条
    plt.colorbar(contour_plot, label = "Density")
    # 显示图形
    plt.show()
end

#根据在直线上根据方向向量绘制箭头
#输入：point1,point2为线段两端点，arrow_direction为方向向量
function arrow(point1::Point,point2::Point,arrow_direction)
    p1=[point1.x,point1.y]
    p2=[point2.x,point2.y]
    midpoint = (p1 + p2) / 2

    arrow_length = 0.1  # 箭头长度
    
    # 计算箭头的终点坐标
    arrow_end = midpoint + arrow_length * arrow_direction
    # DrawLine(Line(Point(midpoint[1],midpoint[2]),Point(arrow_end[1],arrow_end[2]),[],[]))
    # 添加箭头标注
    annotate("", xy=arrow_end, xytext=midpoint, arrowprops=Dict(:arrowstyle=>"->"))
end

"""
二维向量叉积
"""
function cross_product_2d(v::Vector{Float64}, w::Vector{Float64})
    if length(v) == 2 && length(w) == 2
        result = v[1]*w[2] - v[2]*w[1]
        return result
    else
        error("Vectors must be two-dimensional.")
    end
end
function cross_product_2d(v1::Point, v2::Point)
    v=[v1.x,v1.y]
    w=[v2.x,v2.y]
    if length(v) == 2 && length(w) == 2
        result = v[1]*w[2] - v[2]*w[1]
        return result
    else
        error("Vectors must be two-dimensional.")
    end
end
"""
计算直线法向量
输入：两端点对象
"""
function compute_normal(point1::Point, point2::Point)
    dx, dy = normalize([point2.x,point2.y] .- [point1.x,point1.y])
    return [-dy,dx]
end
function compute_normal(point1::Point, point2::Point, constraint_point::Point)
    # 计算线段的方向向量并归一化
    dx, dy = normalize([point2.x, point2.y] .- [point1.x, point1.y])
    
    # 计算两个可能的法向量
    normal1 = [-dy, dx]
    normal2 = [dy, -dx]
    
    # 计算线段中点
    midpoint = [(point1.x + point2.x) / 2, (point1.y + point2.y) / 2]
    
    # 计算从线段中点到约束点的向量
    to_constraint = [constraint_point.x, constraint_point.y] .- midpoint
    
    # 通过点积判断哪个法向量更接近约束点的方向
    dot1 = dot(normal1, to_constraint)
    dot2 = dot(normal2, to_constraint)
    
    # 返回与约束点方向更一致的法向量
    return dot1 >= dot2 ? normal1 : normal2
end
"""
计算单位向量，由第一个参数指向第二个参数
"""
function CuUnitVector(point1::Point, point2::Point)
    V=[point2.x,point2.y] .- [point1.x,point1.y]
    n=V/norm(V)
    return n    
end
"""
计算向量，由第一个参数指向第二个参数
"""
function CuVector(point1::Point, point2::Point)
    V=[point2.x,point2.y] .- [point1.x,point1.y]
    return V    
end
"""
判断两线段是否相交，若相交返回交点坐标
- 输入：line1::Line,line2::Line两条线段
- 输出：[0]为不相交，[1,p]为不共线的相交，[2,p]为共线的相交，p为交点
"""
function judgeCross(line1::Line,line2::Line)
    p1=[line1.p1.x,line1.p1.y]
    p2=[line1.p2.x,line1.p2.y]
    p3=[line2.p1.x,line2.p1.y]
    p4=[line2.p2.x,line2.p2.y]
    
    if cross_product_2d((p1-p3),(p2-p4))==0#两线段平行
        if cross_product_2d((p3-p1),(p2-p1))!=0#不共线
            return [0]            
        end
        if (dot((p1-p4),(p1-p2))>=0&&dot((p2-p4),(p2-p1))>=0)||(dot((p1-p3),(p1-p2))>=0&&dot((p2-p3),(p2-p1))>=0)#共线但相交
            if dot((p1-p3),(p2-p3))<=0
                return [2,line2.p1]
            else
                return [2,line2.p2]
            end
        else
            return [0]      
        end 
    elseif cross_product_2d(p1-p3,p2-p3)*cross_product_2d(p1-p4,p2-p4)<=0 && cross_product_2d(p3-p1,p4-p1)*cross_product_2d(p3-p2,p4-p2)<=0
            A=[p2[1]-p1[1] p3[1]-p4[1];p2[2]-p1[2] p3[2]-p4[2]]
            B=[p3[1]-p1[1];p3[2]-p1[2]]
            λ,μ=A\B
            P=λ*line1.p2+(1-λ)*line1.p1
            return [1,P]
    else
        return [0]        
    end
end
"""
计算线长度
输入：line类型的数据
"""
function getLength(line::Line)
    return sqrt((line.p1.x-line.p2.x)^2+(line.p1.y-line.p2.y)^2)
end
function getLength(p1::Point,p2::Point)
    return sqrt((p1.x-p2.x)^2+(p1.y-p2.y)^2)
end
function getLength(line::Front)
    return sqrt((line.p1.x-line.p2.x)^2+(line.p1.y-line.p2.y)^2)
end
"""
计算线方向由第一个点指向第二个点
"""
function GetDirection(p1::Point,p2::Point)
    return [p2.x-p1.x,p2.y-p1.y]/norm([p2.x-p1.x,p2.y-p1.y])
end
"""
判断点是否在三角形内（点在三角形边上，视作在三角形内部）
"""
function PInTriangle(Tri::Triangle,P::Point)
    MA=[P.x-Tri.p1.x,P.y-Tri.p1.y]
    MB=[P.x-Tri.p2.x,P.y-Tri.p2.y]
    MC=[P.x-Tri.p3.x,P.y-Tri.p3.y]
    if cross_product_2d(MA,MB)>0&&cross_product_2d(MB,MC)>0&&cross_product_2d(MC,MA)>0
        return true
    end
    AB=[Tri.p2.x-Tri.p1.x,Tri.p2.y-Tri.p1.y]
    BC=[Tri.p3.x-Tri.p2.x,Tri.p3.y-Tri.p2.y]
    CA=[Tri.p1.x-Tri.p3.x,Tri.p1.y-Tri.p3.y]
    if cross_product_2d(AB,MA)==0&&dot(AB,MA)>=0&&norm(AB)>=norm(MA)
        return true        
    end
    if cross_product_2d(BC,MB)==0&&dot(BC,MB)>=0&&norm(BC)>=norm(MB)
        return true        
    end
    if cross_product_2d(CA,MC)==0&&dot(CA,MC)>=0&&norm(CA)>=norm(MC)
        return true        
    end
    return false
    
end
"""
根据圆上三个点的坐标计算圆心坐标
输入：points为圆上点的集合,要求至少3个点
输出：center为圆心坐标
"""
function find_circle_center(points::Vector{Point})
    if length(points) < 3
        error("At least three points are required to find the circle center.")
    end
    markPoints=points[1:3]
    # Extract coordinates of the points
    x = [point.x for point in markPoints]
    y = [point.y for point in markPoints]
    A = [2*(x[1]-x[2]) 2*(y[1]-y[2]); 2*(x[1]-x[3]) 2*(y[1]-y[3])]
    b = [x[1]^2-x[2]^2+y[1]^2-y[2]^2; x[1]^2-x[3]^2+y[1]^2-y[3]^2]
    center = A \ b
    r=norm([x[1]-center[1],y[1]-center[2]])
    return center[1:2],r
end
"""
找到n行2列数组中非重复的行
"""
function find_unique_rows(arr::Array{Int,2})
    # 将每一行转换为元组，以便进行统计
    row_tuples = [tuple(row...) for row in eachrow(arr)]
    # 使用countmap统计每个元组的出现次数
    counts = countmap(row_tuples)
    # 筛选出现次数为1的元组
    unique_tuples = [row for (row, count) in counts if count == 1]
    # 转换回数组的形式
    unique_rows = [collect(row) for row in unique_tuples]
    return hcat(unique_rows...)'[:,:]
end
"""
计算法向夹角
- 输入：line1、line2为两条线段，包含法向量信息
- 输出：两线段的法向夹角，单位为度
"""
function GetAngle(line1::Line,line2::Line)
    fn=compute_normal(line1.p1, line1.p2)#计算法向量
    p1=[line1.p1.x,line1.p1.y]
    p2=[line1.p2.x,line1.p2.y]
    fnPoint=[line1.p1.x+fn[1],line1.p1.y+fn[2]]#计算法向方向的点
    if cross_product_2d(p1-fnPoint,p2-fnPoint)>0#选择同方向的夹角作为法向夹角
        angle=acosd(clamp(dot(line1.fn,line2.fn)/(norm(line1.fn)*norm(line2.fn)),-1.0,1.0))
    else
        angle=acosd(clamp(dot(-line1.fn,-line2.fn)/(norm(-line1.fn)*norm(-line2.fn)),-1.0,1.0))
    end 
    angle=acosd(clamp(dot(line1.fn,line2.fn)/(norm(line1.fn)*norm(line2.fn)),-1.0,1.0))   
    return angle
end
"""
计算三角形面积
"""
function calculateTriS(tri::Triangle)
    AB=[tri.p2.x-tri.p1.x,tri.p2.y-tri.p1.y]
    AC=[tri.p3.x-tri.p1.x,tri.p3.y-tri.p1.y]
    cross=abs(AB[1]*AC[2]-AB[2]*AC[1])
    return 0.5*cross
end
function calculateTriS(tri::MeshUnit)
    AB=[tri.p2.x-tri.p1.x,tri.p2.y-tri.p1.y]
    AC=[tri.p3.x-tri.p1.x,tri.p3.y-tri.p1.y]
    cross=abs(AB[1]*AC[2]-AB[2]*AC[1])
    return 0.5*cross
end
function calculateTriS(p1::Point,p2::Point,p3::Point)
    AB=[p2.x-p1.x,p2.y-p1.y]
    AC=[p3.x-p1.x,p3.y-p1.y]
    cross=abs(AB[1]*AC[2]-AB[2]*AC[1])
    return 0.5*cross
end
"""
计算三角形内角
"""
function triangle_angles(p1::Point, p2::Point, p3::Point)
    P1=[p1.x,p1.y]
    P2=[p2.x,p2.y]
    P3=[p3.x,p3.y]
    # 计算边长
    a = norm(P2 - P3)
    b = norm(P1 - P3)
    c = norm(P1 - P2)
    
    sides = sort([a, b, c])
    sides[3] >= sides[1] + sides[2] && error("无效的三角形边长")

    # 使用余弦定理计算角度（返回角度制）
    α = acosd((b^2 + c^2 - a^2) / (2*b*c))
    β = acosd((a^2 + c^2 - b^2) / (2*a*c))
    γ = acosd((a^2 + b^2 - c^2) / (2*a*b))
    # 调用三边版本
    return α,β,γ
end
function triangle_angles(tri::MeshUnit)
    p1,p2,p3=tri.p1,tri.p2,tri.p3
    P1=[p1.x,p1.y]
    P2=[p2.x,p2.y]
    P3=[p3.x,p3.y]
    # 计算边长
    a = norm(P2 - P3)
    b = norm(P1 - P3)
    c = norm(P1 - P2)
    
    sides = sort([a, b, c])
    sides[3] >= sides[1] + sides[2] && error("无效的三角形边长")

    # 使用余弦定理计算角度（返回角度制）
    α = acosd((b^2 + c^2 - a^2) / (2*b*c))
    β = acosd((a^2 + c^2 - b^2) / (2*a*c))
    γ = acosd((a^2 + b^2 - c^2) / (2*a*b))
    # 调用三边版本
    return α,β,γ
end
"""
获得边界节点号
"""
function getBdyNode(meshElement)
   #获取边界
    newbdy=Line[]
    for tri in meshElement
        Putline(newbdy,Line(tri.p1,tri.p2,[tri.PID[1],tri.PID[2]],[]))
        Putline(newbdy,Line(tri.p2,tri.p3,[tri.PID[2],tri.PID[3]],[]))
        Putline(newbdy,Line(tri.p3,tri.p1,[tri.PID[3],tri.PID[1]],[]))
    end
    newbdy2=getPolygons(newbdy)
    bdyNodeIndex=[]
    for bdy in newbdy2
        push!(bdyNodeIndex,unique(map(x->x.id,bdy.Points)))
    end
   return bdyNodeIndex
end
"""
获得边界线段集
"""
function getBdyLine(meshElement)
    #获取边界
    newbdy=Line[]
    for tri in meshElement
        Putline(newbdy,Line(tri.p1,tri.p2,[tri.PID[1],tri.PID[2]],[]))
        Putline(newbdy,Line(tri.p2,tri.p3,[tri.PID[2],tri.PID[3]],[]))
        Putline(newbdy,Line(tri.p3,tri.p1,[tri.PID[3],tri.PID[1]],[]))
    end
    newbdy2=getPolygons(newbdy)
#    return vcat(map(poly->poly.Lines,newbdy2)...)
    return newbdy2
end
"""
获取网格边界及节点
"""
function getBdyandP(meshElement)
    #获取边界
    newbdy=Line[]
    for tri in meshElement
        Putline(newbdy,Line(tri.p1,tri.p2,[tri.PID[1],tri.PID[2]],[]))
        Putline(newbdy,Line(tri.p2,tri.p3,[tri.PID[2],tri.PID[3]],[]))
        Putline(newbdy,Line(tri.p3,tri.p1,[tri.PID[3],tri.PID[1]],[]))
    end
    newbdy2=getPolygons(newbdy)
    bdyNodeIndex=unique(map(x->x.id,newbdy2[1].Points))
    lines=vcat(map(poly->poly.Lines,newbdy2)...)
   return lines,bdyNodeIndex
end
"""
判断向量集中是否有循环位移相同（例如边界节点集），并去除相同的向量
"""
# 判断两个向量是否为循环移位相同,用于获取几何中存在的所有边界
function is_cyclic_permutation(v1, v2)
    if length(v1) != length(v2)
        return false
    end
    return v1 in (circshift(v2, i) for i in 0:(length(v2) - 1))
end
# 去除重复的向量
function remove_duplicate_cycles(vecs)
    unique_vecs = []
    for v in vecs
        if !any(is_cyclic_permutation(v, u) for u in unique_vecs)
            push!(unique_vecs, v)
        end
    end
    return unique_vecs
end

##💦💦💦💦数据格式转化💦💦💦💦
"""
转化为普通网格点与网格单元数据格式
- 输入：InitMesh::Vector{Triangle}生成的Triangle形式网格，OptimizePoints::Vector{Point}优化后的点
- 输出：node::Matrix{Float64}网格点坐标，element::Matrix{Int64}网格单元(包含构成三角形的节点编号)
"""
function TurnMeshToElement(OptimizePoints::Vector{Point},InitMesh::Vector{Triangle})
    element=[]
    node=[]
    for tri in InitMesh
        push!(element,tri.PID)
    end
    for point in OptimizePoints
        push!(node,[point.x,point.y])
    end
    element = permutedims(hcat(element...), [2,1])
    node = permutedims(hcat(node...), [2,1])
    return node,element
end
"""
网格节点信息转化为Point数据结构
- 输入：node::Matrix{Float64}：节点坐标
- 输出：points::Vector{Point}：点集
"""
function nodeToPoint(node::Matrix{Float64})
    points=Point[]
    for i in 1:size(node,1)
        push!(points,Point(node[i,1],node[i,2],i))
    end
    return points
end
"""
网格单元信息转化为Triangle数据结构
- 输入：element::Matrix{Float64}：单元索引信息，node::Vector{Point}：节点坐标
- 输出：Mesh::Vector{Triangle}：三角形集
"""
function elementToMesh(node::Vector{Point},element::Matrix{Int64})::Vector{Triangle}
    Mesh=Triangle[]
    for i in 1:size(element,1)
        push!(Mesh,Triangle(node[element[i,1]],node[element[i,2]],node[element[i,3]],element[i,:],[]))
    end
    return Mesh
end
"""
转化为普通网格点与网格单元数据格式
- 输入：InitMesh::Vector{Triangle}生成的Triangle形式网格，OptimizePoints::Vector{Point}优化后的点
- 输出：node::Matrix{Float64}网格点坐标，element::Matrix{Int64}网格单元(包含构成三角形的节点编号)
"""
function TurnMeshToElement(OptimizePoints::Vector{Point},InitMesh::Vector{Triangle})
    element=[]
    node=[]
    for tri in InitMesh
        push!(element,tri.PID)
    end
    for point in OptimizePoints
        push!(node,[point.x,point.y])
    end
    element = permutedims(hcat(element...), [2,1])
    node = permutedims(hcat(node...), [2,1])
    return node,element
end
"""
转化Point至node矩阵数据格式
- 输入：Points::Vector{Point}
- 输出：node::Matrix{Float64}
"""
function PointTonode(Points::Vector{Point})
    node=[]
    for point in Points
        push!(node,[point.x,point.y])
    end
    node = permutedims(hcat(node...), [2,1])
    return node
end
"""
转化MeshUnit、Point至矩阵数据格式
- 输入：InitMesh::Vector{MeshUnit}生成的Triangle形式网格，OptimizePoints::Vector{Point}优化后的点
- 输出：node::Matrix{Float64}网格点坐标，element::Matrix{Int64}网格单元(包含构成三角形的节点编号以及所属的域)
"""
function TurnMeshToElement(OptimizePoints::Vector{Point},InitMesh::Vector{MeshUnit})
    element=[]
    node=[]
    for tri in InitMesh
        push!(element,vcat(tri.PID,tri.did))
    end
    for point in OptimizePoints
        push!(node,[point.x,point.y])
    end
    element = permutedims(hcat(element...), [2,1])
    node = permutedims(hcat(node...), [2,1])
    return node,element
end
"""
距离函数，判断输入点距离某线段的距离
- 输入：point为点,line为目标线段
- 输出：点与线段的距离
"""
function Distance(point::Point,line::Line)
    u=normalize([line.p2.x-line.p1.x,line.p2.y-line.p1.y])
    α=dot([point.x-line.p1.x,point.y-line.p1.y],u)
    if α<0
        return norm([point.x-line.p1.x,point.y-line.p1.y])
    elseif α>getLength(line)
        return norm([point.x-line.p2.x,point.y-line.p2.y])
    else
        return norm([point.x-line.p1.x,point.y-line.p1.y]-α.*u)
    end
end
# 判断该点是否存在于点集，如果不存在将点加入点集，并返回该点的编号
function PutPoint(Points::Vector{Point},p::Point)
    if p in Points
        return findfirst(x->x==p,Points)
    end
    push!(Points,p)
    return length(Points)
end
"""
判断该线段是否存在于线段集，如果不存在将线段加入线段集，并返回线段索引，如果发现存在于线段集，则将找到的线段删除,并返回原索引
"""
function Putline(Lines::Vector{Line},L::Line)
    if L in Lines
        index=findfirst(==(L),Lines)
        deleteat!(Lines,index)
        return index
    end
    push!(Lines,L)
    return length(Lines)
end
"""
判断该线段是否存在于线段集，如果不存在将线段加入线段集，如果发现存在于线段集，则不加入
"""
function PutlineUnique(Lines::Vector{Line},L::Line)
    if L in Lines
        # deleteat!(Lines,findfirst(==(L),Lines))
        return nothing
    end
    push!(Lines,L)
    return nothing
end
"""
转化Matrix{Vector{Int64}}至不含重复行的垂直矩阵
"""
function TurnMVectorToM(DataSet)
    orginM=hcat(DataSet...)'
    SortM=sort(orginM,dims=2)
    endM=unique(SortM,dims=1)
    return endM
end
"""
计算两线段的夹角
- 输出：夹角的角度值（Float64）
"""
function cuAngle(l1::Line, l2::Line)
    v1 = l1.p1 - l1.p2
    v2 = l2.p1 - l2.p2
    dotResult = dot([v1.x,
     v1.y], [v2.x, v2.y])
    norm1 = norm(v1)
    norm2 = norm(v2)
    # 限制值在 [-1, 1] 范围内
    cosθ = clamp(dotResult / (norm1 * norm2), -1.0, 1.0)
    θ = acos(cosθ)
    return rad2deg(θ)
end

function cuAngle(v1, v2)
    dotResult = dot([v1.x, v1.y], [v2.x, v2.y])
    norm1 = norm(v1)
    norm2 = norm(v2)
    # 限制值在 [-1, 1] 范围内
    cosθ = clamp(dotResult / (norm1 * norm2), -1.0, 1.0)
    θ = acos(cosθ)
    return rad2deg(θ)
end
"""
判断两个线段是否有共点，如果有判断共点在第一个边中的第一个点还是第二个点
- 输入：v1、v2为两个两元素向量
- 输出: 1表示共点在第一个边中的第一个点，2表示共点在第一个边中的第二个点，[]表示无共点
"""
function judgeIntersect(v1,v2)
    ComPoint=intersect(v1,v2)#取交集
    if length(ComPoint)>0#若存在共点
        return findfirst(x->x==ComPoint[1],v1)[1]#确定共点在第一个边中的位置
    else
        return []
    end    
end 
"""
将2*n的边界矩阵首尾相连
"""
function reorder_to_closed_polygon(bdyMatrix)
    n = size(bdyMatrix, 1)  # 行数
    reordered = Matrix{Int64}(undef, n, 2)  # 创建结果矩阵
    reordered[1, :] = bdyMatrix[1, :]  # 从第一行开始

    # 遍历剩余行，确保相邻行首尾相连
    for i in 2:n
        current_end = reordered[i-1, 2]  # 上一行的第二个值
        # 查找匹配行
        idx = findfirst(row -> row[1] == current_end, eachrow(bdyMatrix))
        if idx === nothing
            idx = findfirst(row -> row[2] == current_end, eachrow(bdyMatrix))
            bdyMatrix[idx, :] .= reverse(bdyMatrix[idx, :])  # 如果需要，反转行
        end
        # 将匹配的行插入到结果中
        reordered[i, :] = bdyMatrix[idx, :]
        bdyMatrix[idx, :] .= [-1, -1]  # 标记为已使用
    end

    return reordered
end
function reorder_to_closed_polygons(bdyMatrix)
    n = size(bdyMatrix, 1)  # 行数
    polygons = Vector{Matrix{Int64}}()  # 用于存储每个多边形的结果
    remaining_edges = copy(bdyMatrix)  # 用于跟踪剩余的边

    while size(remaining_edges, 1) > 0
        # 初始化当前多边形
        current_polygon = Matrix{Int64}(undef, 0, 2)
        current_row = remaining_edges[1, :]
        current_polygon = vcat(current_polygon, reshape(current_row, 1, 2))  # 使用 reshape 来添加行，保持矩阵形式
        remaining_edges = remaining_edges[2:end, :]  # 删除已使用的行

        while true
            current_end = current_row[2]  # 当前多边形最后一个节点

            # 查找匹配行
            idx = findfirst(j -> remaining_edges[j, 1] == current_end, 1:size(remaining_edges, 1))
            if idx === nothing
                idx = findfirst(j -> remaining_edges[j, 2] == current_end, 1:size(remaining_edges, 1))
                if idx !== nothing
                    remaining_edges[idx, :] .= reverse(remaining_edges[idx, :])  # 如果需要，反转行
                else
                    # 如果没有找到匹配的行，则说明多边形未能正确闭合
                    error("未找到匹配的边，输入数据可能有误，未形成闭合多边形。")
                end
            end

            # 添加匹配的行到多边形
            current_row = remaining_edges[idx, :]
            current_polygon = vcat(current_polygon, reshape(current_row, 1, 2))  # 使用 reshape 来添加行，保持矩阵形式
            remaining_edges = vcat(remaining_edges[1:idx-1, :], remaining_edges[idx+1:end, :])  # 删除已使用的行

            # 检查多边形是否闭合
            if current_row[2] == current_polygon[1, 1]
                break
            end
        end

        # 将当前多边形加入结果（输入数据保证为闭合多边形）
        push!(polygons, current_polygon)
    end

    return polygons
end
"""
求解函数
"""
function Solve(KE, Q)
    ps = MKLPardisoSolver()
    result = similar(Q)
    result = solve(ps, KE, Q)
end

##💦调试工具
"""
查看三角形集合中所有点id与三角形PID对不上的三角形
"""
function getNoAlignedTri(tri::Vector{Triangle})
    wrong=[]
    for (i,t) in enumerate(tri)
        if t.PID!=[t.p1.id,t.p2.id,t.p3.id]
            push!(wrong,i)
        end
    end
    return wrong
end
function getNoAlignedTri(tri::Vector{MeshUnit})
    wrong=[]
    for (i,t) in enumerate(tri)
        if t.PID!=[t.p1.id,t.p2.id,t.p3.id]
            push!(wrong,i)
        end
    end
    return wrong
end
"""
根据圆心和半径画圆
"""
function plot_circle(x_c, y_c, R)
    # 创建角度数组
    theta = range(0, stop=2*pi, length=100)

    # 计算圆周上的点
    x = x_c .+ R * cos.(theta)
    y = y_c .+ R * sin.(theta)

    # 创建图形
    plt.plot(x, y, label="Circle")
    plt.scatter([x_c], [y_c], color="red", label="Center")
    axis("equal")
    legend()
    title("Circle with center at ($x_c, $y_c) and radius $R")
    xlabel("x")
    ylabel("y")
end
"""
查看前沿的点是否存在与前沿点集中
"""
function getNoAlignedFront(Points::Set{Point},Fronts::Set{Front})
    PS=collect(Points)
    FS=collect(Fronts)
    wrong=[]
    for (i,front) in enumerate(FS)
        if in(front.p1,Points)||in(front.p2,Points)
            push!(wrong,i)
        end
    end
    return wrong
end
"""
根据输入的总旋转角度和单步旋转角度，计算每一步的平移距离
- MoveBDYPoint: 需要旋转的点集
- center: 旋转中心
- total_angle_deg: 总旋转角度（单位为度）
- step_angle_deg: 每步旋转的角度（单位为度）
- 输出：每个点的平移序列 (N, 2)，第一列为 x 方向平移值，第二列为 y 方向平移值
"""
function compute_translation_steps(MoveBDYPoint::Vector{Point}, center::Point, total_angle_deg::Float64, step_angle_deg::Float64)
    # 将角度转换为弧度
    # total_angle_rad = deg2rad(total_angle_deg)
    # step_angle_rad = deg2rad(abs(step_angle_deg))#禁用后接受弧度
    total_angle_rad = total_angle_deg
    step_angle_rad = step_angle_deg
    # 计算旋转所需的步数
    num_steps = Int(ceil(abs(total_angle_rad) / step_angle_rad))
    
    # 初始化输出数组，形状为 (N, 2)
    translation_steps = [zeros(Float64, length(MoveBDYPoint), 2) for _ in 1:num_steps]
    direction = sign(total_angle_deg)  # 正值为顺时针 (1)，负值为逆时针 (-1)
    tempPoints=deepcopy(MoveBDYPoint)
    for step in 1:num_steps
        # 当前旋转角度
        current_angle =  step_angle_rad*direction 
        if abs(current_angle) > abs(total_angle_rad)
            current_angle = total_angle_rad  # 限制最大角度
        end
        
        # 计算当前角度对应的余弦和正弦
        cos_theta = cos(current_angle)
        sin_theta = sin(current_angle)
        
        for (i, point) in enumerate(tempPoints)
            # 平移点到旋转中心的局部坐标系
            dx = point.x - center.x
            dy = point.y - center.y
            
            # 计算旋转后的新位置
            new_x = cos_theta * dx - sin_theta * dy + center.x
            new_y = sin_theta * dx + cos_theta * dy + center.y
            
            # 计算平移向量
            translation_x = new_x - point.x
            translation_y = new_y - point.y
            
            # 保存到平移向量序列中
            translation_steps[step][i, 1] = translation_x
            translation_steps[step][i, 2] = translation_y
            
            # 更新点的位置（模拟逐步移动）
            point.x += translation_x
            point.y += translation_y
        end
    end
    
    return translation_steps
end

#############适应Set数据结构重新定义工具函数#################
#🧰工具函数
"""
距离函数，判断输入点距离某线段的距离
- 输入：point为点,line为目标线段
- 输出：点与线段的距离
"""
function AFM_Distance(point::Point,line::Front)
    u=normalize([line.p2.x-line.p1.x,line.p2.y-line.p1.y])
    α=dot([point.x-line.p1.x,point.y-line.p1.y],u)
    if α<0
        return norm([point.x-line.p1.x,point.y-line.p1.y])
    elseif α>AFM_getLength(line)
        return norm([point.x-line.p2.x,point.y-line.p2.y])
    else
        return norm([point.x-line.p1.x,point.y-line.p1.y]-α.*u)
    end
end
function AFM_PutPoint(Points::Set{Point},p::Point)
    if !(p in Points)
        push!(Points,p)
        return nothing
    end
return nothing
end
function AFM_Putline(Lines::Set{Front},L::Front)
    if L in Lines
        delete!(Lines,L)
        return nothing
    end
    push!(Lines,L)
    return nothing
end
"""
计算线长度
输入：line类型的数据
"""
function AFM_getLength(line::Front)
    return sqrt((line.p1.x-line.p2.x)^2+(line.p1.y-line.p2.y)^2)
end

"""
判断两线段是否相交，若相交返回交点坐标
- 输入：line1::Front,line2::Front两条线段
- 输出：[0]为不相交，[1,p]为不共线的相交，[2,p]为共线的相交，p为交点
"""
function judgeCross(line1::Front,line2::Front)
    p1=[line1.p1.x,line1.p1.y]
    p2=[line1.p2.x,line1.p2.y]
    p3=[line2.p1.x,line2.p1.y]
    p4=[line2.p2.x,line2.p2.y]

    if cross_product_2d((p1-p3),(p2-p4))==0#两线段平行
        if cross_product_2d((p3-p1),(p2-p1))!=0#不共线
            return [0]            
        end
        if (dot((p1-p4),(p1-p2))>=0&&dot((p2-p4),(p2-p1))>=0)||(dot((p1-p3),(p1-p2))>=0&&dot((p2-p3),(p2-p1))>=0)#共线但相交
            if dot((p1-p3),(p2-p3))<=0
                return [2,line2.p1]
            else
                return [2,line2.p2]
            end
        else
            return [0]      
        end 
    elseif cross_product_2d(p1-p3,p2-p3)*cross_product_2d(p1-p4,p2-p4)<=0 && cross_product_2d(p3-p1,p4-p1)*cross_product_2d(p3-p2,p4-p2)<=0
            A=[p2[1]-p1[1] p3[1]-p4[1];p2[2]-p1[2] p3[2]-p4[2]]
            B=[p3[1]-p1[1];p3[2]-p1[2]]
            λ,μ=A\B
            P=λ*line1.p2+(1-λ)*line1.p1
            return [1,P]
    else
        return [0]        
    end
end
"""
判断三角形是否发生翻转或退化
- 输入：三个顶点坐标 p1, p2, p3（格式：(x, y)）
- 输出：状态标识（:normal逆时针顺序, :flipped翻转, :degenerate单元退化（面积为0））
"""
# function check_triangle_flip(points::Vector{Point}; ϵ=1e-10)
  
#     # 提取坐标
#     x1, y1 = points[1].x,points[1].y
#     x2, y2 = points[2].x,points[2].y
#     x3, y3 = points[3].x,points[3].y
    
#     # 计算雅可比行列式
#     det_J = (x2 - x1) * (y3 - y1) - (x3 - x1) * (y2 - y1)
#     ∇det_J = [y2 - y3, x3 - x2,y3 - y1,x1 - x3 , y1 - y2 , x2 - x1]
#     # 判断状态
#     if abs(det_J) ≤ ϵ
#         return :degenerate,∇det_J
#     elseif det_J < -ϵ
#         return :flipped,∇det_J
#     else
#         return :normal,∇det_J
#     end
# end
# 检查三角形状态时新增方向判断
function check_triangle_flip(preCell, currentCell; ϵ=1e-10)
    S_pre = calculateTriS(preCell[1],preCell[2],preCell[3])
    S_now = calculateTriS(currentCell[1],currentCell[2],currentCell[3])
    # 提取坐标
    x1, y1 = preCell[1].x,preCell[1].y
    x2, y2 = preCell[2].x,preCell[2].y
    x3, y3 = preCell[3].x,preCell[3].y
    
    # 计算雅可比行列式
    det_J = (x2 - x1) * (y3 - y1) - (x3 - x1) * (y2 - y1)
    ∇det_J = [y2 - y3, x3 - x2,y3 - y1,x1 - x3 , y1 - y2 , x2 - x1]
    # 判断状态
    TriState = :normal
    if abs(det_J) ≤ ϵ
        TriState = :degenerate#退化
    elseif det_J < -ϵ
        TriState = :flipped#翻转
    end
    
    # 方向判断：若面积在恢复，降低惩罚
    if S_now < S_pre && TriState != :flipped
        TriState = :recovering  # 新增状态
    end
    return TriState,∇det_J
end
function check_triangle_flip(preCell; ϵ=1e-10)
    S_pre = calculateTriS(preCell[1],preCell[2],preCell[3])
    # 提取坐标
    x1, y1 = preCell[1].x,preCell[1].y
    x2, y2 = preCell[2].x,preCell[2].y
    x3, y3 = preCell[3].x,preCell[3].y
    
    # 计算雅可比行列式
    det_J = (x2 - x1) * (y3 - y1) - (x3 - x1) * (y2 - y1)
    ∇det_J = [y2 - y3, x3 - x2,y3 - y1,x1 - x3 , y1 - y2 , x2 - x1]
    # 判断状态
    TriState = :normal
    if abs(det_J) ≤ ϵ
        TriState = :degenerate#退化
    elseif det_J < -ϵ
        TriState = :flipped#翻转
    end
    return TriState,∇det_J
end
"""
统计网格中翻转网格的数量
"""
function countFlipTri(Points::Vector{Point},Meshs::Vector{MeshUnit})
    tris=[Points[ids] for ids in [mesh.PID for mesh in Meshs]]
    TriState=[check_triangle_flip(tri) for tri in tris]
    flippedTri=findall(symbol-> symbol[1]!=:normal,TriState)
    return length(flippedTri)
end

"""
绘制网格质量云图
- 输入：tempPoints网格节点::Vector{Point},tempElement网格单元::Vector{MeshUnit},Qfunc::Function传入网格质量评价函数（要求输入所有与当前函数一致）
- 输出：Orthogonality::Vector{Float64}所有网格的质量
- 可使用的质量函数: CuTriOrtho 正交性、 CuSkewness 偏度
"""
function getElementQ(tempPoints,tempElement,Qfunc::Function;cover=true,figerSize=[],enlarge=[],showMesh=true,showGrid=true,Reversal=false)
    if cover
        plt.clf()
    end
    #计算正交性
    Qmesh=Qfunc(tempPoints,tempElement)
    # --- 绘制正交性云图 ---
    if showGrid==true
        drawTriQuality(tempPoints,tempElement,Qmesh,enlarge=enlarge,Reversal=Reversal)
    else
        drawSmoothContour(tempPoints,tempElement,Qmesh,enlarge=enlarge,Reversal=Reversal)
    end
    plt.subplots_adjust(left=margins[1], bottom=margins[2], right=margins[3], top=margins[4])
    fig = plt.gcf()
    return Qmesh ,fig
end
"""
计算网格的正交性质量
- 输入：tempElements::Vector{MeshUnit}网格单元,tempPoints::Vector{Point}网格点集,pidDict::Dict{Tuple{Int64, Int64, Int64}, Int64}网格字典，键值为PID，值为网格索引
- 输出：正交性质量::Vector{Float64}
"""
function CuTriOrtho(tempPoints::Vector{Point},tempElements::Vector{MeshUnit})
    #便于查找，先建立当前网格的字典
    pidDict = Dict(Tuple(unit.PID) => index for (index, unit) in enumerate(tempElements))
    TriOrtho=[]
    for ele in tempElements
        eleOrtho=[]#储存三个边上的正交值
        for i in 1:3
            p=ele.PID[i]
            line=setdiff(ele.PID,[p])
            #找到相邻三角形
            found_value = nothing
            for (pid_tuple, index) in pidDict
                if line[1] in pid_tuple && line[2] in pid_tuple && p ∉ pid_tuple
                    found_value = pid_tuple
                    break
                end
            end#得到pid即可
            #计算正交性质量
            midpoint_local=mean(tempPoints[ele.PID])#计算当前三角形的中点
            A=compute_normal(tempPoints[line[1]],tempPoints[line[2]])#计算当前边的法向量
            Q=0
            if found_value!==nothing
                midpoint_Adjacent=mean(tempPoints[collect(found_value)])
                c=CuVector(midpoint_local,midpoint_Adjacent)
                Q=abs(dot(c,A))/(norm(c)*norm(A))
            else#处理找不到相邻边的情况
                midpoint_Line=mean(tempPoints[line])
                d=CuVector(midpoint_local,midpoint_Line)
                Q=abs(dot(d,A))/(norm(d)*norm(A))
            end
            push!(eleOrtho,Q)
        end
        push!(TriOrtho,minimum(eleOrtho))
    end
    
    return TriOrtho
end
"""
计算三角形单元网格质量-衡量网格单元偏离理想形状的程度（偏度）∈[0,1]，是comsol中默认的单元质量计算方法，接近1为优
"""
function CuSkewness(points::Vector{Point}, elements::Vector{MeshUnit})
    Qskewness=[]
    for elem in elements
        pid = elem.PID                # 顶点编号
        n   = length(pid) #顶点数量

        θs = Float64[]                 # 存放三角形夹角
        
        for i in 1:n
            i_prev = mod1(i-1, n)   # 上一个顶点 (1→3, 2→1, 3→2)
            i_next = mod1(i+1, n)   # 下一个顶点 (1→2, 2→3, 3→1)

            # 以顶点 i 为起点的左右向量
            v1 = points[pid[i_prev]] - points[pid[i]]
            v2 = points[pid[i_next]] - points[pid[i]]

            # 计算夹角（注意 clamp 抑制浮点误差）
            cosθ = dot(v1, v2) / (norm(v1) * norm(v2))
            push!(θs, rad2deg(acos(clamp(cosθ, -1.0, 1.0))))
        end
        θmax,θmin=maximum(θs),minimum(θs)
        push!(Qskewness,1-maximum([(θmax-60)/120,(60-θmin)/60]))
    end
    
    return Qskewness 
end


