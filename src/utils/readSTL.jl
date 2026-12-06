using FileIO,MeshIO
function ReadSTL(path)
    mesh = load(path)   
    tri=[] #提取面片数据
    for i =1:size(mesh.faces)[1]
        push!(tri,Float64.([mesh[i][1] mesh[i][2] mesh[i][3]]))
    end
    """
    提取面片中的所有点
    """
    Ntri=length(tri)
    temp_node = zeros(Ntri*3,3)#提取所有面片中包含的节点
    p=0
    for i=1:Ntri
        for j=1:3 
            temp_node[p+j,:]=tri[i][:,j]
        end
        p=p+3
    end
    node=unique(temp_node, dims=1)#筛选出不重复的点
    """
    提取各单元包含的节点
    """
    element = zeros(Int,Ntri,3)
    for i=1:Ntri 
        for j=1:3 
            element[i,j]=FindPid(tri[i][:,j],node)
        end
    end
    return node,element
end








"""
工具函数
"""
#查找相同的点
function FindPid(p,node)
    for i=1:size(node,1)
        if node[i,:]==p
            return i
        end
    end   
end

