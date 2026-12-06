using Gmsh
include("BdyMeshMethods.jl")
include("GenerateMeshMethods.jl")
function generate_mesh(
    GeoPolygon::Vector{Polygon};
    min_size::Float64 = 0.1,
    max_size::Float64 = 3.0,
    show_gui::Bool = false
)::Tuple{Vector{Point}, Vector{MeshUnit}, Vector{Point}, Vector{Point}}
    
    domain = BdyMeshMethods(GeoPolygon,min_size=min_size,max_size=max_size)
    inner = domain.BdyMeshs[1].Points
    outer = domain.BdyMeshs[2].Points
    Points , Meshs, fixedBDYPoint, MoveBDYPointji = generate_mesh_methods(outer, [inner],min_size=min_size,max_size=max_size,show_gui=show_gui)
    return Points , Meshs, fixedBDYPoint, MoveBDYPointji[1]
end