# 算例 1 的基准模型（7 节点 / 9 单元）与四个单步位移工况
#
# 供 examples/case0_benchmark.jl（计算）与 examples/plot_case0_figs.jl（画图）共用。

"""
基准模型：节点 1、2 固定在底边，节点 3 为驱动节点。
"""
function build_benchmark()
    pts = Point[
        Point(-3.0, 0.0, 1),
        Point(13.0, 0.0, 2),
        Point(5.0, 8.66, 3),
        Point(5.0, 6.27, 4),
        Point(2.5, 3.77, 5),
        Point(7.5, 3.77, 6),
        Point(5.0, 2.29, 7),
    ]
    tris = MeshUnit[
        MeshUnit(1, pts[1], pts[7], pts[5], [1, 7, 5], [0.0, 0.0, 0.0]),
        MeshUnit(1, pts[5], pts[6], pts[4], [5, 6, 4], [0.0, 0.0, 0.0]),
        MeshUnit(1, pts[4], pts[6], pts[3], [4, 6, 3], [0.0, 0.0, 0.0]),
        MeshUnit(1, pts[5], pts[7], pts[6], [5, 7, 6], [0.0, 0.0, 0.0]),
        MeshUnit(1, pts[1], pts[5], pts[3], [1, 5, 3], [0.0, 0.0, 0.0]),
        MeshUnit(1, pts[2], pts[3], pts[6], [2, 3, 6], [0.0, 0.0, 0.0]),
        MeshUnit(1, pts[1], pts[2], pts[7], [1, 2, 7], [0.0, 0.0, 0.0]),
        MeshUnit(1, pts[7], pts[2], pts[6], [7, 2, 6], [0.0, 0.0, 0.0]),
        MeshUnit(1, pts[5], pts[4], pts[3], [5, 4, 3], [0.0, 0.0, 0.0]),
    ]
    return pts, tris
end

# 工况：(键, 节点 3 的位移, 中文说明)
const BENCH_CASES = [
    ("right",       [12.0, 0.0],  "right 12 mm"),
    ("up",          [0.0, 7.0],   "up 7 mm"),
    ("down",        [0.0, -7.0],  "down 7 mm"),
    ("upper_right", [10.0, 7.0],  "upper right (10,7)"),
    ("lower_right", [4.0, -7.0],  "lower right (4,-7)"),
]

# 三种算法在图表中的列标题
const BENCH_METHODS = [
    ("new", "This paper (area barrier)"),
    ("old", "Area potential (no barrier)"),
    ("tsm", "Torsional springs"),
]
