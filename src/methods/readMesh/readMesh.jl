function readInitMesh(path::String,sepbdy;Threshold=1e-1)
    file_paths = Dict(
    :region => joinpath(path, "3-ele-id.txt"),
    :element => joinpath(path, "3-ele.txt"),
    :node => joinpath(path, "node.txt"),
    :boundary => joinpath(path, "2-ele.txt")
    )
    # 文件读取
    region = readdlm(file_paths[:region], Int64)
    element = readdlm(file_paths[:element], Int64)
    node = readdlm(file_paths[:node], Float64)#读取节点号
    bdyIndex = readdlm(file_paths[:boundary], Int64)
    #💧函数执行
    # 添加域编号
    element = hcat(element, region)#标记域编号
    Points=[Point(p[1], p[2], i) for (i, p) in enumerate(eachrow(node))]#转为Points形式

    bdyIndex = reorder_to_closed_polygons(bdyIndex)#将边界点首尾相连

    sepBDYLinesIndex=[]#将边界点分别放置于划分后的边界上
    for lines in sepbdy#遍历划分后的边界
        localLine=[]#储存单个边界的节点号
        for line in lines#遍历当前边界中的所有边
            belongNodeIndex=findall(d->d<Threshold,[Distance(p,line) for p in Points])#判断哪些点在当前边界上
            if !isempty(belongNodeIndex)
                append!(localLine,belongNodeIndex)#将点加入边界
            end
        end
        push!(sepBDYLinesIndex,localLine)#sepBDYLinesIndex用于后续整理边界
    end
    sepBDYLines = [Vector{Line}() for _ in 1:length(sepbdy)]  # 每个子集都是一个空向量
    BDY = [Line(Points[l[1]],Points[l[2]]) for l in eachrow(vcat(bdyIndex...))]
    while !isempty(BDY)
        line=popfirst!(BDY)
        for (i,bdyPointIndexs) in enumerate(sepBDYLinesIndex)
            if in(line.PID[1],bdyPointIndexs)&&in(line.PID[2],bdyPointIndexs)
                push!(sepBDYLines[i],line)
            end
        end#查找所属的边界,并分类放置，注意圆弧处会受上一步节点识别浮点精度的影响
    end
    #输出
    completePoints=Points
    completeMesh=[MeshUnit(ele[end],Points[ele[1]],Points[ele[2]],Points[ele[3]],ele[1:3],[]) for (i,ele) in enumerate(eachrow(element))]
    return completePoints,completeMesh,sepBDYLines
end
"""
直接根据COMSOL数据读取网格及边界
"""
function readInitMesh_direct(path::String)
    file_paths = Dict(
    :region => joinpath(path, "3-ele-id.txt"),
    :element => joinpath(path, "3-ele.txt"),
    :node => joinpath(path, "node.txt"),
    :boundary => joinpath(path, "2-ele.txt")
    )
    # 文件读取
    region = readdlm(file_paths[:region], Int64)
    element = readdlm(file_paths[:element], Int64)
    node = readdlm(file_paths[:node], Float64)#读取节点号
    bdyIndex = readdlm(file_paths[:boundary], Int64)
    #💧函数执行
    # 添加域编号
    element = hcat(element, region)#标记域编号
    Points=[Point(p[1], p[2], i) for (i, p) in enumerate(eachrow(node))]#转为Points形式

    bdyIndex = reorder_to_closed_polygons(bdyIndex)#将边界点首尾相连

    BDY = [Line(Points[l[1]],Points[l[2]]) for l in eachrow(vcat(bdyIndex...))]

    #输出
    completePoints=Points
    completeMesh=[MeshUnit(ele[end],Points[ele[1]],Points[ele[2]],Points[ele[3]],ele[1:3],[]) for (i,ele) in enumerate(eachrow(element))]
    return completePoints,completeMesh,BDY
end


