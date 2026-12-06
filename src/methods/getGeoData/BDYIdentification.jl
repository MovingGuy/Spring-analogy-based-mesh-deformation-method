function BDYIdentification(polygons::Vector{Polygon};tolerance=1e-3,ifmarge=false)
    #数据准备
    allBDY=[]
    for poly in polygons
        lines=poly.Lines#获取多边形中的所有线（此时首尾相连）
        if judgeIntersect(lines[1].PID,lines[2].PID)!=2#判断线段的转向是否为顺时针（后面不可修改，因为涉及到与线段编号的关联问题）
            reverse!(lines)
        end
        points=[l.p2 for l in lines]#由于是闭合多边形，所以按p2取出所有点，方便将点的编号与线段编号关联
        PointNum=length(points)#获取多边形中点的个数，即夹角个数
        Curvature=zeros(PointNum)#因为线段是闭环的，所以夹角的数量与线段数量相同
        LineAngle=zeros(PointNum)#储存各点处的夹角
        for (index,point) in enumerate(points)#计算每个点处的曲率与角度
            Curvature[index]=CuCurvature(points[mod(index - 2, PointNum) + 1],point,points[mod(index, PointNum) + 1 ])#计算曲率
            LineAngle[index]=GetAngle(lines[index],lines[index%PointNum+1])#计算角度
        end
        #(1)按拐点划分多边形
        Segment=InflectDivision(LineAngle)
        #（2）取出拐点间单直线的端点(本步取出的直线不参与合并，因为是拐点间的单直线，因此分段存储只在（3）开始进行)
        tempSegments=[]
        if !isempty(Segment)
            BDYIndex,tempSegments = SingleSegment(lines,Segment)
        else
            BDYIndex,tempSegments=[],[1:PointNum]
        end
        # (3)取出所有圆弧的端点范围
        curveIndices = IdentifyArcs(Curvature,lines,PointNum,tempSegments,tolerance=tolerance)
        ArcIndices=vcat(curveIndices...)#将圆弧平铺与其余返回值统一格式
        # (3)分段取出剩余线段的端点范围 
        strightIndex = getLeftLine(lines,tempSegments,curveIndices,PointNum)
        #（4）整理所有段为首尾相连
        allBDYIndex=vcat(BDYIndex,ArcIndices,filter(seg->!isempty(seg),strightIndex))
        sortedIndex=sort_and_connect(allBDYIndex)

        #（5）判断是否需要合并
        if ifmarge==true
            bdyNum=length(sortedIndex)#获取初步获得的边界数量
            sumCurvature=zeros(bdyNum)#储存每个边界中的曲率和

            for i in 1:bdyNum
                seg=sortedIndex[i]
                sumCurvature[i]=sum(Curvature[seg[2:end-1]])#计算每个边界的曲率和(不包含每段的端点角度)
            end
            mergeBDYIndex=[]
            if length(Segment)>1#将获得的连续边界重新按拐点分割,且当分两段以上才进行本操作
                dividePointIndex=[[seg[1],seg[end]]  for seg in Segment]#获取所有段的边界
                for divide in dividePointIndex
                    sartindex=findfirst(l->l[1]==divide[1],sortedIndex)#确定第一个分段点在哪一段
                    endindex=findfirst(l->l[end]==divide[2],sortedIndex)#确定分段点的末尾在哪一段
                    tempseg=[]
                    if sartindex>endindex#若分段点起点段在终点段之后，说明这一段为转尾段，接续了第一段与最后一段
                        tempseg = vcat(sartindex:bdyNum,1:endindex)
                    else
                        tempseg = sartindex:endindex
                    end 
                    localmerge=merge_segments_with_adaptive_difference(sumCurvature[tempseg])#传入当前段中所有边界的曲率之和，注意返回值为传入段的局部索引
                    append!(mergeBDYIndex,[tempseg[seg] for seg in localmerge])#按照局部索引收集合并后的边界，同一段中的边界放到一起
                end
            else
                mergeBDYIndex=mergeWithMean(sumCurvature)#若没有被分为两段，就直接将所有段进行合并判断
            end
            if length(mergeBDYIndex)!=1#说明合并后不止一段
                newbdyIndex=[unique(vcat(sortedIndex[mergeIndex]...)) for mergeIndex in mergeBDYIndex]#按照合并后的边界号，合并边界线段
            else#合并后只有一段
                newbdyIndex=[vcat(sortedIndex[mergeIndex]...) for mergeIndex in mergeBDYIndex]
            end
            #（5）取出线段，输出结果
            append!(allBDY,lines[(index[1:end-1].%PointNum).+1] for index in newbdyIndex)   
        else
            #（5）不合并，直接输出结果
            append!(allBDY,lines[(index[1:end-1].%PointNum).+1] for index in sortedIndex)   
        end
    end
    
    return allBDY
end
function BDYIdentification(polygons::Polygon;tolerance=1e-3,ifmarge=false)
    #数据准备
    allBDY=[]
    lines=polygons.Lines#获取多边形中的所有线（此时首尾相连）
    if judgeIntersect(lines[1].PID,lines[2].PID)!=2#判断线段的转向是否为顺时针（后面不可修改，因为涉及到与线段编号的关联问题）
        reverse!(lines)
    end
    points=[l.p2 for l in lines]#由于是闭合多边形，所以按p2取出所有点，方便将点的编号与线段编号关联
    PointNum=length(points)#获取多边形中点的个数，即夹角个数
    Curvature=zeros(PointNum)#因为线段是闭环的，所以夹角的数量与线段数量相同
    LineAngle=zeros(PointNum)#储存各点处的夹角
    for (index,point) in enumerate(points)#计算每个点处的曲率与角度
        Curvature[index]=CuCurvature(points[mod(index - 2, PointNum) + 1],point,points[mod(index, PointNum) + 1 ])#计算曲率
        LineAngle[index]=GetAngle(lines[index],lines[index%PointNum+1])#计算角度
    end
    #(1)按拐点划分多边形
    Segment=InflectDivision(LineAngle)
    #（2）取出拐点间单直线的端点(本步取出的直线不参与合并，因为是拐点间的单直线，因此分段存储只在（3）开始进行)
    tempSegments=[]
    if !isempty(Segment)
        BDYIndex,tempSegments = SingleSegment(lines,Segment)
    else
        BDYIndex,tempSegments=[],[1:PointNum]
    end
    # (3)取出所有圆弧的端点范围
    curveIndices = IdentifyArcs(Curvature,lines,PointNum,tempSegments,tolerance=tolerance)
    ArcIndices=vcat(curveIndices...)#将圆弧平铺与其余返回值统一格式
    # (3)分段取出剩余线段的端点范围
    strightIndex = getLeftLine(lines,tempSegments,curveIndices,PointNum)
    #（4）整理所有段为首尾相连
    allBDYIndex=vcat(BDYIndex,ArcIndices,filter(seg->!isempty(seg),strightIndex))
    sortedIndex=sort_and_connect(allBDYIndex)

    #（5）判断是否需要合并
    if ifmarge==true
        bdyNum=length(sortedIndex)#获取初步获得的边界数量
        sumCurvature=zeros(bdyNum)#储存每个边界中的曲率和

        for i in 1:bdyNum
            seg=sortedIndex[i]
            sumCurvature[i]=sum(Curvature[seg[2:end-1]])#计算每个边界的曲率和(不包含每段的端点角度)
        end

        mergeBDYIndex=[]
        if length(Segment)>1#将获得的连续边界重新按拐点分割,且当分两段以上才进行本操作
            dividePointIndex=[[seg[1],seg[end]]  for seg in Segment]#获取所有段的边界
            for divide in dividePointIndex
                sartindex=findfirst(l->l[1]==divide[1],sortedIndex)#确定第一个分段点在哪一段
                endindex=findfirst(l->l[end]==divide[2],sortedIndex)#确定分段点的末尾在哪一段
                tempseg=[]
                if sartindex>endindex#若分段点起点段在终点段之后，说明这一段为转尾段，接续了第一段与最后一段
                    tempseg = vcat(sartindex:bdyNum,1:endindex)
                else
                    tempseg = sartindex:endindex
                end 
                localmerge=merge_segments_with_adaptive_difference(sumCurvature[tempseg])#传入当前段中所有边界的曲率之和，注意返回值为传入段的局部索引
                append!(mergeBDYIndex,[tempseg[seg] for seg in localmerge])#按照局部索引收集合并后的边界，同一段中的边界放到一起
            end
        else
            mergeBDYIndex=mergeWithMean(sumCurvature)#若没有被分为两段，就直接将所有段进行合并判断
        end
        if length(mergeBDYIndex)!=1#说明合并后不止一段
            newbdyIndex=[unique(vcat(sortedIndex[mergeIndex]...)) for mergeIndex in mergeBDYIndex]#按照合并后的边界号，合并边界线段
        else#合并后只有一段
            newbdyIndex=[vcat(sortedIndex[mergeIndex]...) for mergeIndex in mergeBDYIndex]
        end 

        #（6）取出线段，输出结果
        allBDY = [lines[(index[1:end-1].%PointNum).+1] for index in newbdyIndex] 
    else
        allBDY = [lines[(index[1:end-1].%PointNum).+1] for index in sortedIndex] 
    end
    
    return allBDY
end
function BDYIdentification(polygons::Vector{Line};tolerance=1e-3,ifmarge=false)
    #数据准备 
    allBDY=[]
    lines=polygons#获取多边形中的所有线（此时首尾相连）
    if judgeIntersect(lines[1].PID,lines[2].PID)!=2#判断线段的转向是否为顺时针（后面不可修改，因为涉及到与线段编号的关联问题）
        reverse!(lines)
    end
    points=[l.p2 for l in lines]#由于是闭合多边形，所以按p2取出所有点，方便将点的编号与线段编号关联
    PointNum=length(points)#获取多边形中点的个数，即夹角个数
    Curvature=zeros(PointNum)#因为线段是闭环的，所以夹角的数量与线段数量相同
    LineAngle=zeros(PointNum)#储存各点处的夹角
    for (index,point) in enumerate(points)#计算每个点处的曲率与角度
        Curvature[index]=CuCurvature(points[mod(index - 2, PointNum) + 1],point,points[mod(index, PointNum) + 1 ])#计算曲率
        LineAngle[index]=GetAngle(lines[index],lines[index%PointNum+1])#计算角度
    end
    #(1)按拐点划分多边形
    Segment=InflectDivision(LineAngle)
    #（2）取出拐点间单直线的端点(本步取出的直线不参与合并，因为是拐点间的单直线，因此分段存储只在（3）开始进行)
    tempSegments=[]
    if !isempty(Segment)
        BDYIndex,tempSegments = SingleSegment(lines,Segment)
    else
        BDYIndex,tempSegments=[],[1:PointNum]
    end
    # (3)取出所有圆弧的端点范围
    curveIndices = IdentifyArcs(Curvature,lines,PointNum,tempSegments,tolerance=tolerance)
    ArcIndices=vcat(curveIndices...)#将圆弧平铺与其余返回值统一格式
    # (3)分段取出剩余线段的端点范围 
    strightIndex = getLeftLine(lines,tempSegments,curveIndices,PointNum)
    #（4）整理所有段为首尾相连
    allBDYIndex=vcat(BDYIndex,ArcIndices,filter(seg->!isempty(seg),strightIndex))
    sortedIndex=sort_and_connect(allBDYIndex)

    #（5）判断是否需要合并
    if ifmarge==true
        bdyNum=length(sortedIndex)#获取初步获得的边界数量
        sumCurvature=zeros(bdyNum)#储存每个边界中的曲率和

        for i in 1:bdyNum
            seg=sortedIndex[i]
            sumCurvature[i]=sum(Curvature[seg[2:end-1]])#计算每个边界的曲率和(不包含每段的端点角度)
        end
        mergeBDYIndex=[]
        if length(Segment)>1#将获得的连续边界重新按拐点分割,且当分两段以上才进行本操作
            dividePointIndex=[[seg[1],seg[end]]  for seg in Segment]#获取所有段的边界
            for divide in dividePointIndex
                sartindex=findfirst(l->l[1]==divide[1],sortedIndex)#确定第一个分段点在哪一段
                endindex=findfirst(l->l[end]==divide[2],sortedIndex)#确定分段点的末尾在哪一段
                tempseg=[]
                if sartindex>endindex#若分段点起点段在终点段之后，说明这一段为转尾段，接续了第一段与最后一段
                    tempseg = vcat(sartindex:bdyNum,1:endindex)
                else
                    tempseg = sartindex:endindex
                end 
                localmerge=merge_segments_with_adaptive_difference(sumCurvature[tempseg])#传入当前段中所有边界的曲率之和，注意返回值为传入段的局部索引
                append!(mergeBDYIndex,[tempseg[seg] for seg in localmerge])#按照局部索引收集合并后的边界，同一段中的边界放到一起
            end
        else
            mergeBDYIndex=mergeWithMean(sumCurvature)#若没有被分为两段，就直接将所有段进行合并判断
        end
        if length(mergeBDYIndex)!=1#说明合并后不止一段
            newbdyIndex=[unique(vcat(sortedIndex[mergeIndex]...)) for mergeIndex in mergeBDYIndex]#按照合并后的边界号，合并边界线段
        else#合并后只有一段
            newbdyIndex=[vcat(sortedIndex[mergeIndex]...) for mergeIndex in mergeBDYIndex]
        end
        #（5）取出线段，输出结果
        append!(allBDY,lines[(index[1:end-1].%PointNum).+1] for index in newbdyIndex)   
    else
        #（5）不合并，直接输出结果
        append!(allBDY,lines[(index[1:end-1].%PointNum).+1] for index in sortedIndex)   
    end
    
    return allBDY
end
"""
用于直接读取comsol中网格边界，仅含有多边形信息，单个多边形中的线段无法区分
"""
function getsepBDYLines(OriginBDY::Vector{Line})
    domainL=getPolygons(OriginBDY)
    #识别几何内所有闭合多边形，并储存为域(只记录边界编号)
    GeoPolygon=Polygon[]#收集几何中的所有多边形
    append!(GeoPolygon,domainL)#加入第一个域中的所有多边形
    sepBDYLines=[G.Lines for G in GeoPolygon]
    return sepBDYLines
end

"""
识别多边形中的拐角
"""
function InflectDivision(LineAngle)
    Num=length(LineAngle)
    inflectionP=findall(a->a>=45.0,LineAngle)#找到拐角
    
    if !isempty(inflectionP)
        Segment=[]
        for i in 1:length(inflectionP)-1#划分曲线段
            push!(Segment,inflectionP[i]:inflectionP[i+1])
        end
        if !in(1,inflectionP)&&!in(Num,inflectionP)#若第一个点和最后一个点都不是拐点
            push!(Segment,vcat(collect(inflectionP[end]:Num),collect(1:inflectionP[1])))
        elseif !in(1,inflectionP)&&in(Num,inflectionP)#若仅第一个点不是拐点
            push!(Segment,vcat([8],collect(1:inflectionP[1])))
        elseif in(1,inflectionP)&&!in(Num,inflectionP)#若仅最后一个点不是拐点
            push!(Segment,vcat(collect(inflectionP[end]:Num),[1]))
        else
            push!(Segment,[inflectionP[end],1])
        end
        return Segment
    else
        return []
    end    
end
"""
（1）先筛选出单段的直线
按照拐点划分多边形
- 输入:DivSegment按照拐点划分后的索引范围，索引值代表线段边界点的索引
- 输入数据样式：
23-element Vector{Any}:  
 13:14  
 14:18  
 18:19  
 [66, 67, 68, 69, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13]
- 输出：BDY::Vector{Vector{Line}}将单直线按照分开的多边形储存,nonStright排除单直线外的段，数据格式与输入相同
"""
function SingleSegment(lines,DivSegment)
    #按照划分后的线集识别线段
    BDY=[]
    # 筛选出所有单段直线的索引
    straightSeg = findall(seg -> length(seg) == 2, DivSegment)
    # 将单段直线存入 BDY
    BDY = [[lines[last(DivSegment[l])]] for l in straightSeg]
    #删除单直线段
    nonStright=[DivSegment[i] for i in 1:length(DivSegment) if !(i in straightSeg)]
    return DivSegment[straightSeg],nonStright
end
"""
#（2）识别所有圆弧，结合曲率与角前后的线段长度
- 输入：curv整个闭合多边形所有点的曲率,lines多边形中的所有线,num构成的多边形点数量,Segments拐点划分后的索引范围
- 输入数据样式：
23-element Vector{Any}:  
 13:14  
 14:18  
 18:19  
 [66, 67, 68, 69, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13]
- 输出:Arc::Vector{Vector{Line}}分开储存的圆弧段,curveIndices数量与输入的Segments对应，每个包含了圆弧段的边界点索引号
- 输出数据样式  
curveIndices::5-element Vector{Any}:  
 Any[]  
 Any[]  
 Any[Any[37, 38, 39, 40, 41, 42], Any[42, 43, 44, 45, 46], Any[47, 48, 49, 50]]  
 Any[Any[57, 58, 59, 60], Any[61, 62, 63, 64]]  
 Any[Any[1, 2, 3, 4, 5, 6], Any[7, 8, 9, 10, 11, 12]]  
"""
function IdentifyArcs(curv,lines,num,Segments;tolerance=1e-3)
    curveIndices=[]
    for seg in Segments
        indices = []  # 用于存储符合条件的索引
        arrLength=length(seg)
        arr=curv[seg]
        i=2
        while i <= arrLength-1#跳过两个边界点，输出点按照每个角点的两边取线
            if abs(arr[i]-arr[i-1])<tolerance#先判断是否曲率相等
                single,ind=getCircleBdy(lines,i,seg,num)
                if single==false
                    i=i+1
                else
                    i=ind
                    push!(indices,single)
                end
            else
                i=i+1
            end
        end
        push!(curveIndices,indices)
    end
    # Arc = [lines[(index[1:end-1].%num).+1] for curve in curveIndices for index in curve]#提取出圆弧线段
    return curveIndices
end
"""
(3)获取剩余直线段（删除圆弧线段）
"""
function getLeftLine(lines,Segments,curveIndices,num)
    leftLineIndex=[]
    for (i,seg) in enumerate(Segments)
        indices = []  # 用于存储符合条件的索引
        if !isempty(curveIndices[i])
            curveIndex=curveIndices[i]#取出圆弧的范围
            if curveIndex[1][1]!=curveIndex[end][end]
                start_index = 1#初始化起点
                segLength=length(seg)
                for curve in curveIndex
                    if findfirst(x->x==curve[1],seg)>=start_index
                        if curve[1]!=seg[start_index]
                            push!(indices,start_index:findfirst(x->x==curve[1],seg))
                        end        
                        start_index=findfirst(x->x==curve[end],seg)
                    end
                end
                # 检查最后一组
                if segLength - start_index >= 1
                    push!(indices, start_index:segLength)
                end
                segindex = [seg[index] for index in indices]
                append!(leftLineIndex,segindex)
            else
                push!(leftLineIndex,[])
            end
            
        else
            push!(leftLineIndex,seg)
        end
    end
    if !isempty(leftLineIndex)
        leftLine=[lines[(index[1:end-1].%num).+1] for index in leftLineIndex]
        strightBDY = [[line] for line in Iterators.flatten(leftLine)]
        return leftLineIndex
    else
        return []
    end
    
end
"""
（4）整理所有段为首尾相连
"""
function sort_and_connect(all_indices)
    # 创建一个列表来保存排序结果
    sorted_result = []
    
    # 从输入数据中提取第一个子数组
    remaining = copy(all_indices)
    push!(sorted_result, popfirst!(remaining))
    
    # 迭代直到排序完成
    while !isempty(remaining)
        last_element = sorted_result[end]
        last_end = last_element[end]  # 当前最后一段的终点
        
        # 找到下一个片段，其起点与当前终点匹配
        next_index = findfirst(idx -> idx[1] == last_end, remaining)
        
        if next_index === nothing
            # 如果没有匹配起点的片段，检查闭合的可能性
            first_start = sorted_result[1][1]
            next_index = findfirst(idx -> idx[end] == first_start, remaining)
        end
        
        if next_index !== nothing
            # 如果找到了匹配的片段，将其加入排序结果
            push!(sorted_result, popat!(remaining, next_index))
        else
            # 如果无法找到匹配的片段，检查是否已经形成闭环
            if sorted_result[1][1] == sorted_result[end][end]
                break  # 闭合排序已完成
            else
                error("无法找到连续的序列。排序不可能闭合。")
            end
        end
    end    
    # 返回排序后的序列
    return sorted_result
end

#================子函数===================#
"""
根据三个节点计算在某点处的曲率
"""
function CuCurvature(p1::Point, p2::Point, p3::Point)
    # 计算三边距离
    d1 = getLength(p1, p2)
    d2 = getLength(p2, p3)
    d3 = getLength(p1, p3)
    
    # 计算三角形面积
    area = 0.5 * abs((p1.x * (p2.y - p3.y) + p2.x * (p3.y - p1.y) + p3.x * (p1.y - p2.y)))
    
    # 避免除以零的情况
    if d1 * d2 * d3 == 0.0
        return 0.0
    else
        return 4 * area / (d1 * d2 * d3)
    end
end
"""
识别边界中的圆弧或圆
- 输入：Curvature所有边界中两两线段之间的夹角，aimIndex查找的起始夹角的局部索引,segEnd当前参与判断的终点，AngleNum夹角的总个数
- 输出：第一个返回值为线段集中属于圆弧或圆的线段索引，第二个返回值为下一次查找的夹角起点
"""
function getCircleBdy(lines,aimIndex,seg,AngleNum)
    waitCurv=collect(seg)#储存角的索引
    indices = []  # 用于存储符合条件的索引
    aimCurve=waitCurv[aimIndex]#取出当前的角的索引
    diff=abs(getLength(lines[aimCurve])-getLength(lines[mod(aimCurve,AngleNum)+1]))#计算角前后的长度
    if diff>=1e-2#若不满足条件就继续检测下一个角
        return false,aimIndex
    else#如果满足圆弧条件
        for index in aimIndex:length(seg)-1
            aimCurve=waitCurv[index]
            diff=abs(getLength(lines[aimCurve])-getLength(lines[mod(aimCurve,AngleNum)+1]))#计算角前后的长度
            if diff<1e-2
                push!(indices,aimCurve)#将满足的加入
            else
                indices=vcat(mod(indices[1]-3,AngleNum)+1,mod(indices[1]-2,AngleNum)+1,indices,mod(indices[end],AngleNum)+1)#说明：增加前一个索引是为了解决从第2个开始的问题，增加后一个是为了按照夹角与边的关系，储存为边的索引
                return indices,index+2
            end
        end
    end
    indices=vcat(mod(indices[1]-3,AngleNum)+1,mod(indices[1]-2,AngleNum)+1,indices,mod(indices[end],AngleNum)+1)
    return indices,length(seg)
end
"""
通过每段的曲率和与相邻线段曲率和的平均值，判断是否为同一段
- 输入：curvatures每段中包含的曲率之和（计算时不包括端点的曲率），threshold为判断是否为同一条线的阈值，默认1e-2
"""
function mergeWithMean(curvatures::Vector{Float64};threshold=1e-2)
    merged_segments = []
    current_indices = []
    current_values = []
    
    for i in 1:length(curvatures)
        push!(current_indices, i)
        push!(current_values, curvatures[i])
        
        # 如果当前段的平均值小于固定阈值，则继续尝试合并
        if mean(current_values) < threshold
            continue
        else
            # 当前段平均值超过固定阈值，结束合并，将当前段存储为一段
            push!(merged_segments, current_indices)
            current_indices = []
            current_values = []
        end
    end
    
    # 处理最后一组未合并的段
    if !isempty(current_indices)
        push!(merged_segments, current_indices)
    end
    
    return merged_segments
end
function merge_segments_with_adaptive_difference(curvatures::Vector{Float64}; diff_threshold=0.2)
    merged_segments = []
    current_indices = []
    current_values = []
    
    n = length(curvatures)
    is_closed = abs(curvatures[1] - curvatures[end]) < 1e-6  # 自动判断闭合
    
    visited = falses(n)
    i = 1
    
    while i <= n
        if visited[i]
            i += 1
            continue
        end

        push!(current_indices, i)
        push!(current_values, curvatures[i])
        visited[i] = true

        # 尝试将当前段与下一个段合并
        next_index = (i % n) + 1  # 下一个段的索引（闭合时循环到开头）

        if (is_closed || next_index <= n) && !visited[next_index] && abs(curvatures[i] - curvatures[next_index]) <= diff_threshold
            i = next_index
        else
            # 当前段与下一段的曲率差超过阈值或已处理过，不再继续合并
            push!(merged_segments, current_indices)
            current_indices = []
            current_values = []
            i += 1
        end
    end

    # 处理剩余的未合并段
    if !isempty(current_indices)
        push!(merged_segments, current_indices)
    end

    return merged_segments
end


#=============专用绘可视化函数===================#

#=========调试函数============#
"""
检查边界识别的结果中是否有重叠边界
"""
function CheckInterfere(bdy)
    num=length(bdy) 
    collectInter=[]
    for (i,l) in enumerate(bdy)
        if !isempty(intersect(l,bdy[i%num+1]))
            push!(collectInter,i)
        end
    end
    if isempty(collectInter)
        return false
    else
        collectInter
    end
    
end