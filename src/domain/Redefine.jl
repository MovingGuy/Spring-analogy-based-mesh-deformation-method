##############################
#      结构数据运算重定义      #
##############################
import Base: hash, ==
function Base.:+(a::Point, b::Point)
    return Point(a.x + b.x, a.y + b.y,0)
end
function Base.:-(a::Point, b::Point)
    return Point(a.x - b.x, a.y - b.y,0)
end
function Base.:*(a::Point, b::Number)
    return Point(a.x * b, a.y *b,0)
end
function Base.:*(b::Number,a::Point)
    return Point(b*a.x, b*a.y,0)
end
function Base.:*(a::Point,b::Point)
    return dot(a,b)
end

function Base.:/(a::Point, b::Number)
    return Point(a.x / b, a.y /b,0)
end
function Base.:(==)(a::Point, b::Point)
    return abs(a.x-b.x)<=1e-4 && abs(a.y-b.y)<=1e-4
end
function Base.:(==)(a::Line, b::Line)
    return (a.p1==b.p1&&a.p2==b.p2)||(a.p1==b.p2&&a.p2==b.p1)
end
function Base.hash(line::Line, h::UInt)
    h1 = hash(line.p1, h)
    h2 = hash(line.p2, h)
    # 使用两个不同的运算组合，减少碰撞概率
    hash((h1 + h2) ⊻ (h1 * h2), h)
end
# 定义 Point 类型的哈希函数，只基于 x 和 y 属性
# Base.hash(p::Point, h::UInt) = hash((p.x, p.y), h)
function Base.hash(p::Point, h::UInt)
    x_rounded = round(p.x, digits=10)  # 对 x 进行舍入
    y_rounded = round(p.y, digits=10)  # 对 y 进行舍入
    return hash((x_rounded, y_rounded), h)
end
function Base.:(!=)(a::Point, b::Point)
    return abs(a.x-b.x)>1e-4 || abs(a.y-b.y)>1e-4
end
import LinearAlgebra.dot
function dot(a::Point,b::Point)
    return a.x*b.x+a.y*b.y    
end
import LinearAlgebra.norm
function norm(a::Point)
    return sqrt(a.x^2+a.y^2)
end

function Base.:(==)(a::Front, b::Front)
    return (a.p1==b.p1&&a.p2==b.p2)||(a.p1==b.p2&&a.p2==b.p1)
end
function Base.hash(front::Front, h::UInt)
    # 使用异或操作来处理 p1 和 p2 的交换情况
    return hash(front.p1, h) ⊻ hash(front.p2, h)
end
