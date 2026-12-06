
"""
边界及域信息识别
- 作用：该过程的目的是方便实现类似comsol的效果，用编号进行边界条件的赋值
- 输入：completeMesh完整网格，sepBDYLines网格构建过程中记录的小边界
- 输出：RegionIndex几何中存在域的编号，BDYs::Vector{Vector{Point}}为闭合总边界的节点,sepBDYNodes::Vector{Vector{Point}}各个小边界的节点
"""
function BoundCo(completeMesh,sepBDYLines)
    #获取域编号
    RegionIndex=unique([m.did for m in completeMesh])
    BDYs = []#储存总边界节点
    sepBDYNodes = []#储存分边界节点
    for BDYLineSet in sepBDYLines
        push!(sepBDYNodes,vcat([line.p1 for line in BDYLineSet],BDYLineSet[end].p2))
    end
    BDYs=[line.p1 for line in vcat(sepBDYLines...)]
    return RegionIndex,BDYs,sepBDYNodes
end
#=======================边界、域信息可视化==============================#
#域划分可视化
# nodeNew,elementNew=TurnMeshToElement(completePoints,completeMesh)
# for i in RegionIndex
#     index=findall(x->x[end]==i,eachrow(elementNew))
#     DrawSurface(nodeNew,elementNew[index,1:end-1],color=colorMap[i],linewidth=0.6,showPoint=false,regin=i)
# end
# #总边界可视化
# for (i,points) in enumerate(BDYs)
#     DrawPoint(points,color=colorMap[i])
#     plt.text(points[1].x,points[2].y,"$(i)",color="red")
# end
# #分边界可视化
# for (i,points) in enumerate(sepBDYNodes)
#     DrawPoint(points,color=colorMap[i])
#     p1,p2=points[1],points[end]
#     midPont=(p1+p2)/2
#     plt.text(midPont.x,midPont.y,"$(i)",color="red")
# end
