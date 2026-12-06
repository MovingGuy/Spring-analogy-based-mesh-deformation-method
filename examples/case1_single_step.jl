#=
  §4.2 复核实验：NACA0012 单步旋转，**固定 1 个子步**（不做自适应子步细分）
-------------------------------------------------------------------------------
  背景：examples/case1_naca0012.jl 使用 nSub = 0，即「整步起步、失败减半、
        成功后尝试加倍」的自适应子步；因此 result/barrier/case1_naca0012/
        angle_*/summary.txt 里的 substeps 是自适应结果（1.6 rad 为 26）。
        论文 §4.2 若声称「一次边界位移施加完成」，就必须用固定 nSub = 1
        重跑，本脚本即为此而写。

  nSub 语义（src/methods/BarrierMesh/BarrierMeshMethod.jl:1129-1161）：
        nSub > 0 → 固定均分 nSub 个子步；nSub = 1 即整步一次施加。

  用法：
      julia --startup-file=no examples/case1_single_step.jl pilot
      julia --startup-file=no examples/case1_single_step.jl one 1.6 new 3
      julia --startup-file=no examples/case1_single_step.jl all 3

  输出：result/barrier/case1_naca0012/single_step/
      single_step_summary.csv   （10 行 = 5 角度 × 2 方法）
      single_step_runs.csv      （每次重复一行，含失败阶段）
      single_step_meta.txt
      angle_<θ>_<method>/{nodes,elements,quality}.csv + summary.txt
=#

include(joinpath(@__DIR__, "case_common.jl"))
include(joinpath(REPO_ROOT, "src", "methods", "MovingMesh", "MovingMeshMethod.jl"))
include(joinpath(REPO_ROOT, "scripts", "linear", "comper.jl"))

using Logging, Printf, Dates

const CASE_NAME = "case1_naca0012"
const MODEL_PATH = joinpath(REPO_ROOT, "model", "NACA0012")
const OUT_ROOT = joinpath(REPO_ROOT, "result", "barrier", CASE_NAME, "single_step")
const ANGLES = [1.6, 1.9, 2.2, 2.5, 2.7]

# 与 examples/case1_naca0012.jl:25-32 完全一致的参数
function case_options()
    return BarrierMeshOptions(
        μ = 1.0, cL = 1.0, cT = 1.0, cA = 1.0,
        Jc = 0.5, Jmin = 0.05, Jstop = 0.10,
        maxNewton = 60, tolR = 1e-4, tolq = 1e-10,
        verbose = true,
    )
end

angle_tag(θ::Float64) = "angle_" * replace(string(round(θ, digits = 3)), "-" => "m")

"""
按参考网格 data 与「同序」变形后节点 PS 计算逐单元 J_e = A_e / A0_e。
返回 (Jmin, Jmax, nJlt0, nJlt0p1)。PS 与 Points 必须同序（两种方法都满足）。
"""
function j_stats(data, Points::Vector{Point}, PS::Vector{Point})
    n = length(Points)
    length(PS) == n || error("PS 与 Points 长度不一致")
    q = zeros(Float64, 2n)
    @inbounds for i in 1:n
        q[2i - 1] = PS[i].x - Points[i].x
        q[2i] = PS[i].y - Points[i].y
    end
    gd = data.gdofs; Xe = data.Xe; A0 = data.A0
    jmin = Inf; jmax = -Inf; nlt0 = 0; nlt01 = 0
    @inbounds for e in 1:data.ne
        i1 = gd[1, e]; i2 = gd[2, e]; i3 = gd[3, e]
        i4 = gd[4, e]; i5 = gd[5, e]; i6 = gd[6, e]
        x1 = Xe[1, e] + q[i1]; y1 = Xe[2, e] + q[i2]
        x2 = Xe[3, e] + q[i3]; y2 = Xe[4, e] + q[i4]
        x3 = Xe[5, e] + q[i5]; y3 = Xe[6, e] + q[i6]
        J = _signedArea(x1, y1, x2, y2, x3, y3) / A0[e]
        J < jmin && (jmin = J)
        J > jmax && (jmax = J)
        J < 0 && (nlt0 += 1)
        J < 0.1 && (nlt01 += 1)
    end
    return (Jmin = jmin, Jmax = jmax, nJlt0 = nlt0, nJlt0p1 = nlt01)
end

"从屏障法 verbose 日志里判定失败发生在哪一步。"
function fail_stage(logtxt::String, converged::Bool)
    converged && return "converged"
    occursin("保向线搜索失败", logtxt) && return "newton_line_search"
    occursin("Newton 达到最大迭代次数", logtxt) && return "newton_max_iter"
    occursin("线性预测失败", logtxt) && return "predictor_fail"
    occursin("预测状态不可行", logtxt) && return "predictor_infeasible"
    return "unknown"
end

function solve_new(Points, Mesh, MoveBDYPoint, fixedBDYPoint, movingPara)
    io = IOBuffer()
    local res
    t0 = time()
    res = with_logger(ConsoleLogger(io, Logging.Debug)) do
        MovingMesh_Barrier(Points, Mesh, 1, MoveBDYPoint, fixedBDYPoint,
                           movingPara; opts = case_options(), nSub = 1)
    end
    elapsed = time() - t0
    PS, MS, info = res
    return (PS = PS, MS = MS, info = info, elapsed = elapsed,
            logtxt = String(take!(io)))
end

function solve_tsm(Points, Mesh, MoveBDYPoint, fixedBDYPoint, movingPara)
    t0 = time()
    PS, MS = MovingMesh_Torsion(Points, Mesh, 1, MoveBDYPoint, fixedBDYPoint,
                                movingPara; Parallel = false)
    elapsed = time() - t0
    return (PS = PS, MS = MS, info = nothing, elapsed = elapsed, logtxt = "")
end

"跑一个 (angle, method) 的 reps 次重复；只在 rep==1 时落盘网格。"
function run_case(Points, Mesh, data, MoveBDYPoint, fixedBDYPoint, θ::Float64,
                  method::Symbol; reps::Int = 3, save::Bool = true)
    movingPara = rotation_displacements(MoveBDYPoint, 0.0, 0.0, θ)
    println("\n=== $(method)  θ=$(θ) rad, nSub=1, reps=$(reps) ===")
    rows = NamedTuple[]
    for r in 1:reps
        res = method === :new ?
              solve_new(Points, Mesh, MoveBDYPoint, fixedBDYPoint, movingPara) :
              solve_tsm(Points, Mesh, MoveBDYPoint, fixedBDYPoint, movingPara)
        stats = mesh_quality_stats(res.PS, res.MS)
        js = j_stats(data, Points, res.PS)
        if method === :new
            conv = res.info.converged
            nsubDone = res.info.nSub
            frac = res.info.finalFraction
            iters = res.info.newtonIters
            minJInfo = res.info.minJ
            stage = fail_stage(res.logtxt, conv)
        else
            conv = true                 # TSM 为一次线性求解，无 Newton 收敛判据
            nsubDone = 1
            frac = 1.0
            iters = 0
            minJInfo = js.Jmin
            stage = "linear_solve"
        end
        @printf("  rep %d: converged=%s nsub_done=%d frac=%.6f newton=%d flips=%d Jmin=%.6g Tq_min=%.6g Tq_mean=%.4f n<0.2=%d n<0.1=%d t=%.2fs\n",
                r, conv, nsubDone, frac, iters, stats.nFlip, js.Jmin,
                stats.qmin, stats.qmean, stats.nBelow02, stats.nBelow01, res.elapsed)
        push!(rows, (angle = θ, method = String(method), rep = r,
                     converged = conv, substeps_requested = 1,
                     substeps_done = nsubDone, final_fraction = frac,
                     newton_iters = iters, nflip = stats.nFlip,
                     Jmin = js.Jmin, Jmin_info = minJInfo,
                     n_J_lt_0 = js.nJlt0, Jmax = js.Jmax,
                     Tq_min = stats.qmin, Tq_mean = stats.qmean,
                     n_lt_02 = stats.nBelow02, n_lt_01 = stats.nBelow01,
                     elapsed_s = res.elapsed, stage = stage,
                     returned_unchanged = (method === :new && !conv)))

        if save && r == 1
            outdir = joinpath(OUT_ROOT, "$(angle_tag(θ))_$(method)")
            tag = "naca0012_$(method)"
            # 失败时返回的是未变形网格（BarrierMeshMethod.jl:1299），不重复落盘 2 MB CSV
            (method === :tsm || conv) && save_mesh(outdir, tag, res.PS, res.MS)
            lines = [
                "case = NACA0012 single-step rotation, FIXED nSub=1 (no adaptive substepping)",
                "angle_rad = $θ",
                "method = $(method)",
                "converged = $conv",
                "failure_stage = $stage",
                "final_fraction = $frac",
                "substeps_requested = 1",
                "substeps_done = $nsubDone",
                "newton_iters = $iters",
                "min_J = $(js.Jmin)",
                "min_J_info = $minJInfo",
                "elements_J_below_0 = $(js.nJlt0)",
                "quality_min = $(stats.qmin)",
                "quality_mean = $(stats.qmean)",
                "elements_below_0.2 = $(stats.nBelow02)",
                "elements_below_0.1 = $(stats.nBelow01)",
                "flips = $(stats.nFlip)",
                "elapsed_s = $(res.elapsed)",
                "reps = $reps",
                "note = $((method === :new && !conv) ?
                           "Newton/predictor failed; returned mesh is the UNDEFORMED input mesh (see BarrierMeshMethod.jl:1299)" :
                           "deformed mesh")",
                "options = $(case_options())",
            ]
            save_summary(outdir, lines)
            isempty(res.logtxt) || open(joinpath(outdir, "solver.log"), "w") do io
                print(io, res.logtxt)
            end
        end
    end
    return rows
end

function write_runs_csv(path::String, rows)
    cols = [:angle, :method, :rep, :converged, :substeps_requested, :substeps_done,
            :final_fraction, :newton_iters, :nflip, :Jmin, :Jmin_info, :n_J_lt_0,
            :Jmax, :Tq_min, :Tq_mean, :n_lt_02, :n_lt_01, :elapsed_s, :stage,
            :returned_unchanged]
    open(path, "w") do io
        println(io, join(cols, ","))
        for row in rows
            println(io, join((getproperty(row, c) for c in cols), ","))
        end
    end
end

"把每次重复聚合成每个 (angle, method) 一行；统计量取 rep=1（确定性），时间取中位数。"
function write_summary_csv(path::String, rows)
    cases = unique([(r.angle, r.method) for r in rows])
    open(path, "w") do io
        println(io, "angle,method,substeps,nflip,Jmin,Tq_min,Tq_mean,n_Tq_lt_0p2,n_Tq_lt_0p1,converged,elapsed_s")
        for (a, m) in cases
            sub = [r for r in rows if r.angle == a && r.method == m]
            r1 = sub[1]
            times = sort([r.elapsed_s for r in sub])
            tmed = length(times) % 2 == 1 ? times[(length(times) + 1) ÷ 2] :
                   (times[length(times) ÷ 2] + times[length(times) ÷ 2 + 1]) / 2
            println(io, join((a, m, r1.substeps_requested, r1.nflip, r1.Jmin,
                              r1.Tq_min, r1.Tq_mean, r1.n_lt_02, r1.n_lt_01,
                              r1.converged, tmed), ","))
        end
    end
end

function write_meta(; reps::Int, nreps_note::String)
    commit = try
        strip(read(`git -C $(REPO_ROOT) rev-parse HEAD`, String))
    catch
        "unknown"
    end
    open(joinpath(OUT_ROOT, "single_step_meta.txt"), "w") do io
        println(io, "experiment = NACA0012 single-step rotation, fixed nSub=1")
        println(io, "date = $(Dates.now())")
        println(io, "julia = $(VERSION)")
        println(io, "git_commit = $(commit)")
        println(io, "model = model/NACA0012 (node.txt, 3-ele.txt, 2-ele.txt)")
        println(io, "reps_per_case = $(reps)  ($(nreps_note))")
        println(io, "options = $(case_options())")
        println(io, "nSub_semantics = nSub>0: fixed equal substeps; nSub=1 means single full step (BarrierMeshMethod.jl:1129-1161)")
        println(io, "tsm_entry = scripts/linear/comper.jl:4 MovingMesh_Torsion(...; Parallel=false)")
        println(io, "j_definition = A_e / A0_e from BarrierMeshData (same as _minJ, BarrierMeshMethod.jl:741-755)")
    end
end

function main()
    Points, Mesh, _, sepBDYNodes = load_model(MODEL_PATH)
    MoveBDYPoint = boundary_points(sepBDYNodes, [2])
    fixedBDYPoint = boundary_points(sepBDYNodes, [1])
    println("NACA0012: nodes=$(length(Points)), elements=$(length(Mesh)), ",
            "moving=$(length(MoveBDYPoint)), fixed=$(length(fixedBDYPoint))")
    data = buildBarrierMeshData(Points, Mesh, 1)

    mode = get(ARGS, 1, "pilot")
    if mode == "one"
        θ = parse(Float64, ARGS[2]); method = Symbol(ARGS[3])
        reps = length(ARGS) >= 4 ? parse(Int, ARGS[4]) : 3
        mkpath(OUT_ROOT)
        rows = run_case(Points, Mesh, data, MoveBDYPoint, fixedBDYPoint, θ, method;
                        reps = reps, save = true)
        write_runs_csv(joinpath(OUT_ROOT, "single_step_runs_$(angle_tag(θ))_$(method).csv"), rows)
    elseif mode == "all"
        reps = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 3
        mkpath(OUT_ROOT)
        # 预热：0.1 rad 单步（两种方法各一次），把编译时间排除在计时之外
        println("\n--- warmup (0.1 rad, 不计时) ---")
        run_case(Points, Mesh, data, MoveBDYPoint, fixedBDYPoint, 0.1, :new; reps = 1, save = false)
        run_case(Points, Mesh, data, MoveBDYPoint, fixedBDYPoint, 0.1, :tsm; reps = 1, save = false)
        rows = NamedTuple[]
        for θ in ANGLES, method in (:new, :tsm)
            append!(rows, run_case(Points, Mesh, data, MoveBDYPoint, fixedBDYPoint,
                                   θ, method; reps = reps, save = true))
            # 每完成一个算例就落盘，避免长任务中断丢数据
            write_runs_csv(joinpath(OUT_ROOT, "single_step_runs.csv"), rows)
            write_summary_csv(joinpath(OUT_ROOT, "single_step_summary.csv"), rows)
        end
        write_meta(reps = reps, nreps_note = "median of wall clock over reps")
        println("\n完成: $(joinpath(OUT_ROOT, "single_step_summary.csv"))")
    else # pilot
        mkpath(OUT_ROOT)
        rows = NamedTuple[]
        append!(rows, run_case(Points, Mesh, data, MoveBDYPoint, fixedBDYPoint, 1.6, :new; reps = 1, save = true))
        append!(rows, run_case(Points, Mesh, data, MoveBDYPoint, fixedBDYPoint, 1.6, :tsm; reps = 1, save = true))
        write_runs_csv(joinpath(OUT_ROOT, "single_step_runs_pilot.csv"), rows)
        write_summary_csv(joinpath(OUT_ROOT, "single_step_summary_pilot.csv"), rows)
    end
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    main()
end
