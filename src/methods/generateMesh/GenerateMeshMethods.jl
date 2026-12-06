const FLOAT_TOL = 1e-8

function generate_mesh_methods(
    outer_points::Vector{Point},
    inner_points_list::Vector{Vector{Point}};
    min_size::Float64 = 0.01,
    max_size::Float64 = 3.0,
    show_gui::Bool = false
)::Tuple{Vector{Point}, Vector{MeshUnit}, Vector{Point}, Vector{Vector{Point}}}
    
    # Gmsh.initialize()
    gmsh.clear()
    gmsh.option.setNumber("General.Terminal", 0)
    
    # ===== 网格生成优化配置 =====
    gmsh.option.setNumber("Mesh.Algorithm", 6)
    gmsh.option.setNumber("Mesh.MaxNumThreads2D", Sys.CPU_THREADS)
    gmsh.option.setNumber("Mesh.CharacteristicLengthMin", min_size)
    gmsh.option.setNumber("Mesh.CharacteristicLengthMax", max_size)
    gmsh.option.setNumber("Mesh.SmoothRatio", 1.1)
    gmsh.option.setNumber("Mesh.Optimize", 1)

    
    # ===== 几何建模 =====
    gmsh.model.add("FastMesh")
    
    # 批量添加几何点
    all_input_points = vcat(outer_points, inner_points_list...)
    gmsh_points = Dict{Point, Int}()
    for p in all_input_points
        tag = gmsh.model.geo.addPoint(p.x, p.y, 0.0)
        gmsh_points[p] = tag
    end
    
    # 构建边界环（新增物理组参数）
    function create_loop(points, phys_tag)
        lines = Vector{Int}()
        prev_tag = gmsh_points[points[end]]
        for p in points
            curr_tag = gmsh_points[p]
            line_tag = gmsh.model.geo.addLine(prev_tag, curr_tag)
            push!(lines, line_tag)
            prev_tag = curr_tag
        end
        loop_tag = gmsh.model.geo.addCurveLoop(lines)
        if phys_tag !== nothing
            gmsh.model.addPhysicalGroup(1, lines, phys_tag)
        end
        return loop_tag
    end
    
    # 创建曲面和物理组
    outer_loop = create_loop(outer_points, 1000)  # 外边界物理组标签1000
    inner_phys_tags = Int[]
    inner_loops = Vector{Int}()
    for (idx, inner) in enumerate(inner_points_list)
        phys_tag = 2000 + idx  # 内边界物理组从2001开始
        push!(inner_phys_tags, phys_tag)
        loop = create_loop(inner, phys_tag)
        push!(inner_loops, loop)
    end
    
    # 创建曲面（保持孔洞定义）
    gmsh.model.geo.addPlaneSurface([outer_loop, [-l for l in inner_loops]...])
    gmsh.model.geo.synchronize()
    
    # ===== 网格生成 =====
    gmsh.model.mesh.generate(2)
    # show_gui && gmsh.fltk.run()
    
    # ===== 改进的边界提取 =====
    # 提取所有网格点
    node_tags, coords, _ = gmsh.model.mesh.getNodes()
    mesh_points = Vector{Point}(undef, length(node_tags))
    @inbounds for i in eachindex(node_tags)
        idx = 3*(i-1)
        mesh_points[i] = Point(coords[idx+1], coords[idx+2], Int(node_tags[i]))
    end
    
    # 通过物理组提取边界节点
    # 通过物理组提取边界节点
    function get_boundary_nodes(phys_tag)
        dim = 1
        # 修改点：移除第三个返回值
        node_tags, coords = gmsh.model.mesh.getNodesForPhysicalGroup(dim, phys_tag)
        
        points = Vector{Point}()
        sizehint!(points, length(node_tags))
        
        for i in 1:length(node_tags)
            idx = 3*(i-1)
            push!(points, Point(coords[idx+1], coords[idx+2], Int(node_tags[i])))
        end
        return points
    end
    
    # 获取外边界节点（自动排序）
    outer_matched = get_boundary_nodes(1000)
    
    # 获取内边界节点集合
    inner_matched = Vector{Vector{Point}}()
    for tag in inner_phys_tags
        nodes = get_boundary_nodes(tag)
        !isempty(nodes) && push!(inner_matched, nodes)
    end
    
    # 单元提取优化
    elem_types, _, elem_nodes = gmsh.model.mesh.getElements()
    triangles = Vector{MeshUnit}()
    @inbounds for (typ, nodes) in zip(elem_types, elem_nodes)
        typ == 2 || continue
        
        n_tri = length(nodes) ÷ 3
        sizehint!(triangles, length(triangles) + n_tri)
        
        for i in 1:3:length(nodes)
            v1 = nodes[i]
            v2 = nodes[i+1]
            v3 = nodes[i+2]
            try
                push!(triangles, MeshUnit(mesh_points[v1], mesh_points[v2], mesh_points[v3]))
            catch
                continue
            end
        end
    end
    
    # Gmsh.finalize()
    
    return mesh_points, triangles, outer_matched, inner_matched
end