
#使用方法：调用 MyPlot.PlotFEM(node,element,r=u) 这一个函数，其中r=u，u为结果结果，不写r就是画网格，自动识别2D，3D
using PyCall,WriteVTK,PyPlot

function WriteAnyVTK(node, element; r=[], name="temp")
    nd = size(node, 2)
    dele = size(element, 2)
    #2D
    if nd == 2
        println("绘制2D图形")
        if size(element, 2) == 4
            style = 9
        elseif size(element, 2) == 8
            style = 23
        elseif size(element, 2) == 6
            style = 22
        elseif size(element, 2) == 3
            style = 5
        end
    end
    # 3D
    
    if nd == 3
        println("绘制3D图形")
        if size(element, 2) == 4
            style = 9
        elseif size(element, 2) == 8
            style = 12
        elseif size(element, 2) == 10
            style = 24
        end
    end

    cells = MeshCell[]
    for i = 1:size(element, 1)
        a = MeshCell(VTKCellType(style), element[i, :])
        push!(cells, a)
    end
    if nd==2
        vtkfile = vtk_grid(name, node[:, 1], node[:, 2], cells)
    else
        vtkfile = vtk_grid(name, node[:, 1], node[:, 2],node[:,3], cells)
    end
    if !isempty(r)
        vtkfile["var", VTKPointData()] = r
    end
    outfiles = vtk_save(vtkfile)

end

function PlotFEM(node, element;m="vtk",r=[],name="temp",show_edg=false,show_ax=true,color="turbo",showtext=false) 
    if m=="vtk"
        WriteAnyVTK(node,element,r=r,name=name)
        pv=pyimport("pyvista")
        grid = pv.read("temp.vtu")
        if !isempty(r)
            grid.plot(show_scalar_bar=true, show_axes=show_ax,show_edges=show_edg,scalars="var",cmap=color, cpos=[(90, 20, 200), (90, 20, 0), (0, 1, 0)])
        else
            show_edg=true
            # grid.plot(show_scalar_bar=true, show_axes=show_ax,show_edges=show_edg,cmap=color)
            grid.plot(show_scalar_bar=true, show_axes=show_ax,show_edges=show_edg,cmap=color, cpos=[(90, 20, 200), (90, 20, 0), (0, 1, 0)])
        end
        rm("temp.vtu")
    elseif m=="p"
        nd = size(node, 2)
        if  nd==2
            mesh_show(node, element,r=r,showtext=showtext)
        elseif nd==3
            WriteAnyVTK(node,element,r=r,name=name)
            pv=pyimport("pyvista")
            grid = pv.read("temp.vtu")
            if !isempty(r)
                # grid.plot(show_scalar_bar=true, show_axes=show_ax,show_edges=show_edg,scalars="var",cmap=color)
                grid.plot(show_scalar_bar=true, show_axes=show_ax,show_edges=show_edg,scalars="var",cmap=color, cpos=[(90, 20, 200), (90, 20, 0), (0, 1, 0)])
            else
                show_edg=true
                # grid.plot(show_scalar_bar=true, show_axes=show_ax,show_edges=show_edg,cmap=color)
                grid.plot(show_scalar_bar=true, show_axes=show_ax,show_edges=show_edg,scalars="var",cmap=color, cpos=[(90, 20, 200), (90, 20, 0), (0, 1, 0)])
            end
            rm("temp.vtu")
        end
    end

end
function mesh_show(node,ele;r=[],showtext=false)
    if !isempty(r)
        PyDict(pyimport("matplotlib")["rcParams"])["font.sans-serif"] = ["Times New Roman"]#全图设置
        PyDict(pyimport("matplotlib")["rcParams"])["font.size"] = 15
        fig, (ax1) = plt.subplots()
        cntr1 =ax1.tricontourf(node[:,1],node[:,2], r,  cmap="rainbow")#计算值
        fig.colorbar(cntr1, ax=ax1)
        ax1.set_aspect("equal")
        # ax1.set_title(L"${u^h}$",fontproperties="Times New Roman")#单独设置
    else
        shape=size(ele,2)
        if shape==4
            temp1=[ele[:,[1,2]];ele[:,[2,3]];ele[:,[3,4]];ele[:,[4,1]]]
            temp2=sort(temp1,dims=2)
            bdy=unique(temp2,dims=1)
            fig,ax=plt.subplots()
            ax.axis("equal")
            ax.scatter(node[:,1],node[:,2])
            for i=1:size(bdy,1)
                dof=bdy[i,:]
                the_col=node[dof,:]
                ax.plot(the_col[:,1],the_col[:,2])
            end
            for i=1:size(node,1) 
                if showtext==true
                    ax.text(node[i,1],node[i,2],"$(i)")
                end
            end
        elseif shape==3
            plt.triplot(node[:, 1], node[:, 2], ele .- 1, "ko-", lw=1.0)
            for i=1:size(node,1) 
                if showtext==true
                    plt.text(node[i,1],node[i,2],"$(i)")
                end
            end
        end
    end
    
   
    return nothing
end

