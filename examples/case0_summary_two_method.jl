# 从 result/benchmark/case0/summary.csv 抽出「本文方法 vs 扭转弹簧法」的两法对比小表。
#
# 数值不是重算的：直接按字符串搬运 summary.csv 里 new / tsm 两行的 Jmin、flips、qmin，
# 因此位数与 summary.csv 逐字一致（summary.csv 由 examples/case0_benchmark.jl 用
# @printf("%.5f"/"%.4f"/"%d") 写出）。
#
# 用法：
#   julia --startup-file=no examples/case0_summary_two_method.jl [summary目录]
# 输出：
#   <summary目录>/summary_two_method.csv
#   列：case,displacement,new_Jmin,new_flips,tsm_Jmin,tsm_flips,new_Tquality_min,tsm_Tquality_min
#   （new_Tquality_min / tsm_Tquality_min 取自 summary.csv 的 qmin 列，即最小网格质量）

include(joinpath(@__DIR__, "benchmark_model.jl"))

const OUTROOT = joinpath(normpath(joinpath(@__DIR__, "..")), "result", "benchmark", "case0")
const DIR = isempty(ARGS) ? OUTROOT : ARGS[1]
const HEADER = "case,displacement,new_Jmin,new_flips,tsm_Jmin,tsm_flips," *
               "new_Tquality_min,tsm_Tquality_min"

"""把位移写成 (12,0) 这样的整毫米元组（位移都是整数 mm）。"""
function dispstr(disp::Vector{Float64})
    f(x) = isinteger(x) ? string(Int(x)) : string(x)
    return "(" * f(disp[1]) * "," * f(disp[2]) * ")"
end

"""按 CSV 规则切分一行（支持双引号包裹的字段，位移 "(12,0)" 内含逗号）。"""
function csv_fields(line)
    out = String[]
    buf = IOBuffer()
    inq = false
    for ch in line
        if ch == '"'
            inq = !inq
        elseif ch == ',' && !inq
            push!(out, String(take!(buf)))
        else
            print(buf, ch)
        end
    end
    push!(out, String(take!(buf)))
    return out
end

function read_summary(path)
    lines = readlines(path)
    cols = String.(split(strip(lines[1]), ","))
    rows = Dict{Tuple{String, String}, Dict{String, String}}()
    for ln in lines[2:end]
        isempty(strip(ln)) && continue
        f = String.(split(strip(ln), ","))
        d = Dict(cols[k] => f[k] for k in eachindex(cols))
        rows[(d["case"], d["method"])] = d
    end
    return cols, rows
end

function main()
    src = joinpath(DIR, "summary.csv")
    isfile(src) || error("找不到 $(src)；先运行 examples/case0_benchmark.jl")
    cols, rows = read_summary(src)
    for c in ("Jmin", "qmin", "flips")
        c in cols || error("summary.csv 缺少列 $(c)")
    end

    outrows = Vector{Vector{String}}()
    for (cname, disp, _) in BENCH_CASES
        new = rows[(cname, "new")]
        tsm = rows[(cname, "tsm")]
        push!(outrows, [cname, dispstr(disp),
                        new["Jmin"], new["flips"], tsm["Jmin"], tsm["flips"],
                        new["qmin"], tsm["qmin"]])
    end

    dst = joinpath(DIR, "summary_two_method.csv")
    open(dst, "w") do io
        println(io, HEADER)
        for r in outrows
            # 位移字段含逗号，按 CSV 规则加引号；数值字段原样输出
            println(io, join([r[1], "\"" * r[2] * "\"", r[3:end]...], ","))
        end
    end
    println("已写出: ", dst)

    # 自检：写出的每个数值串必须与 summary.csv 对应字段逐字相同
    outcols = String.(split(HEADER, ","))
    check = readlines(dst)
    @assert length(check) == length(outrows) + 1 "行数不符"
    @assert strip(check[1]) == HEADER "表头不符"
    nbad = 0
    for (i, r) in enumerate(outrows)
        f = csv_fields(strip(check[i + 1]))
        @assert length(f) == length(outcols) "第 $(i) 行列数不符：$(length(f)) ≠ $(length(outcols))"
        for (k, v) in enumerate(f)
            want = r[k]
            if v != want
                nbad += 1
                println("  不一致: 行 $(i) 列 $(outcols[k]) 写出=$(v) 期望=$(want)")
            end
        end
    end
    println("自检: $(length(outrows)) 行 × $(length(outcols)) 列，逐字不一致 $(nbad) 处")
    nbad == 0 || error("存在不一致")
end

main()
