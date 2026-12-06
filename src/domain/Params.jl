##############################
#        数据结构定义         #
##############################
"点数据结构"
mutable struct Point
    x::Float64
    y::Float64
    id::Int
    hoi::Float64#参照高度
    roi::Float64#搜索半径
    c::Float64#调整参数
end
function Point(x::Float64,y::Float64)
    return Point(x,y,0,0.0,0.0,0.0)
end
function Point(x::Float64,y::Float64,id::Int)
    return Point(x,y,id,0.0,0.0,0.0)
end
"线段数据结构"
mutable struct Line
    p1::Point
    p2::Point
    PID::Vector{Int}
    fn::Vector{Float64}
end
function Line(p1::Point,p2::Point)
    return Line(p1,p2,[p1.id,p2.id],[])
end

"三角形面数据结构"
mutable struct Triangle
    p1::Point
    p2::Point
    p3::Point
    PID::Vector{Int}#三个点在点集中的编号
    fn::Vector{Float64}
end
function Triangle(p1::Point,p2::Point,p3::Point,PID::Vector{Int})
    return Triangle(p1,p2,p3,PID,[])
end
"多边形数据结构"
mutable struct Polygon
    Points::Vector{Point}
    Lines::Vector{Line}
    Plength::Vector{Float64}
end
#💦💦前沿推进法数据结构💦💦
"前沿线段数据结构"
mutable struct Front
    p1::Point
    p2::Point
    PID::Vector{Int}
    fn::Vector{Float64}
    age::Int
end
function Front(p1::Point,p2::Point)
    return Front(p1,p2,[],[],0)
end

"背景网格单元"
mutable struct GridsCell
    id::Int#网格单元编号
    center::Point#网格外接圆中点
    r::Float64#网格外接圆半径
    adjLines::Set{Front}#网格单元相邻的线段
    inPoints::Set{Point}#网格单元包含的点
end
"背景网格数据结构"
mutable struct BackGrids
    N::Vector{Int}#网格划分数量[Nx,Ny]
    Anchor::Vector{Float64}#背景网格总尺寸[gxmin,gymin,gxmax,gymax]
    d::Vector{Float64}#网格单元尺寸[dx,dy]
    Cells::Vector{GridsCell}#每个背景网格信息（包含的线段、网格编号）
end
"边界识别后的原始多边形"
mutable struct Geo
    Points::Vector{Point}#构成几何的点
    BDYs::Vector{Polygon}#多边形中识别出的具体边界(小边)
    Polygons::Vector{Polygon}#多边形内外边界(大边)
end

"生成网格的基本数据"
mutable struct MeshInform
    center::Point#圆心
    r::Float64#半径
    pmin::Float64#最小密度
    pmax::Float64#最大密度
end

"单边界网格"
mutable struct SingleBdyMesh
    Points::Vector{Point}#构成该边界的所有点
    Lines::Vector{Line}#边界网格线段
    Poly::Polygon#该边界的原多边形
end

"储存所有边界网格"
mutable struct BdyMesh
    # Geo::Geo#几何信息(原始几何，由STL识别得到)
    Points::Vector{Point}#构成边界网格的所有点
    BdyMeshs::Vector{SingleBdyMesh}#所有边界网格
end

"前沿数据结构"
mutable struct AFT
    Points::Set{Point}
    Fronts::Set{Front}
    Triangles::Vector{Triangle}
end
"""
域边界单元数据结构
"""
mutable struct DomainBDY
    id::Int#域编号
    Points::Vector{Point}#域中所有节点
    BdyMeshs::Vector{SingleBdyMesh}#所有边界网格，包含内外边界
end
"""
域单元数据结构
"""
mutable struct Domain
    id::Int#域编号
    Points::Vector{Point}#域中所有节点
    Mesh::Vector{Triangle}#域中网格
end
"""
网格单元数据结构
- did：所属域信息
- PID:三个点在点集中的编号
- fn:面法向
"""
mutable struct MeshUnit
    did::Int#所属域信息
    p1::Point
    p2::Point
    p3::Point
    PID::Vector{Int}#三个点在点集中的编号
    fn::Vector{Float64}
end
function MeshUnit(p1::Point,p2::Point,p3::Point)
    return MeshUnit(1,p1,p2,p3,[p1.id,p2.id,p3.id],[])
end
#==================📅黎曼空间参数===================#
"四叉树数据结构" 
mutable struct Quadtree
    id::Int
    Anchor::Vector{Float64}#节点左下角坐标[xmin,ymin]
    len::Vector{Float64}#节点长度和宽度[长度，宽度]
    TreeNode::Vector{Int64}#TreeNode[1]为父节点，其他为子节点
    Position::Int#当前节点位于父节点位置：0本身为根节点、1位于父节点左下角、2位于父节点右下角、3位于父节点右上角、4位于父节点左上角
    Metric::Vector{Int}#用于索引节点四个顶点处的黎曼度量值，值代表顶点在点集中的索引
    NP::Int#网格允许的最大节点数
    Points::Vector{Point}#当前四叉树中包含的节点
end
function Quadtree(Anchor::Vector{Float64},len::Vector{Float64},NP::Int)#单独用于四叉树初始化
    tree_node =[-1]
    return Quadtree(1,Anchor,len,tree_node,0,[],NP,Point[])
end
function Quadtree(Anchor::Vector{Float64},len::Vector{Float64},NP::Int,Points::Vector{Point})#单独用于自顶向下法四叉树初始化
    tree_node =[-1]
    return Quadtree(1,Anchor,len,tree_node,0,[],NP,Points)
end
function Quadtree(id::Int,Anchor::Vector{Float64},len::Vector{Float64},TreeNode::Vector{Int64},Position::Int,NP::Int)#生成分裂节点
    return Quadtree(id,Anchor,len,TreeNode,Position,[],NP,Point[])
end

#===============运动网格算法参数定义====================#
#网格局部重构数据结构
"三角形面数据结构"
mutable struct opTriangle
    id::Int#网格编号
    did::Int#域编号
    p1::Point
    p2::Point
    p3::Point
    PID::Vector{Int}#三个点在点集中的编号
    Near::Vector{Int}#三角形的邻接三角形
end
"包含节点所在背景网格信息的节点数据结构"
mutable struct MovingPoint
    x::Float64
    y::Float64
    id::Int
    tri::Triangle#节点所在的背景网格三角形
    coe::Vector{Float64}#节点的面积位置系数
end
#================多物理场算法定义=======================#
"定义静电场中常用的边界条件"
mutable struct ElectricBoCo
    U::Float64#电势值[V]
    high::Vector{Int64}#电势边界
    ground::Vector{Int64}#接地边界
    SusPotentialBDY::Vector{Int64}#悬浮电位边界
    SusPotential::Float64#悬浮点位电荷量[C]
end