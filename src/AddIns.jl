using LinearAlgebra,SparseArrays,DelimitedFiles#两个包，分别为线性代数支持和稀疏矩阵支持 
using StatsBase #统计分析库
using Clustering#聚类算法包
using Dates#时间类型包
using BenchmarkTools#代码速度测试库
using Pardiso#求解函数包
using ProgressMeter#循环进度条
using JLD2#数据储存json格式包
include("./utils/readSTL.jl")
include("./domain/Params.jl")
include("./domain/Redefine.jl")
include("./utils/utils.jl")
include("./utils/showFun.jl")
include("./methods/SharedMethods.jl")
include("./methods/OptimizeMethod.jl")#网格优化算法
include("./utils/MyPlot_up.jl")
