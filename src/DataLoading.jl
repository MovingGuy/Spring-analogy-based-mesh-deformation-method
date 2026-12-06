##加载运动轨迹
using DelimitedFiles
function gettrace()
    pos=normpath(joinpath(@__DIR__, "..", "data"))
    moveInfo=readdlm(string(pos, "/particalMove.txt"), Float64)#节点坐标
    particalMove=moveInfo[1,2:3]
    for m in 2:size(moveInfo,1)
        d_x=moveInfo[m,2]-moveInfo[m-1,2]
        d_y=moveInfo[m,3]-moveInfo[m-1,3]
        particalMove=hcat(particalMove,[d_x,d_y])
    end
    particalMove=permutedims(particalMove,[2,1]).*1000
    particalMove=hcat(moveInfo[:,1],particalMove)

    #轨迹线
    newmoveInfo=moveInfo[:,2:3].*1000
    newmoveInfo[:,1]=newmoveInfo[:,1].-75.8
    newmoveInfo[:,2]=newmoveInfo[:,2].-11.5
    traceLine=Line[]
    n=size(newmoveInfo,1)
    movePoint=nodeToPoint(newmoveInfo[:,1:2])

    for i in 1:n-1
        push!(traceLine,Line(movePoint[i],movePoint[i%n+1],[],[]))
    end
    return particalMove,traceLine
end