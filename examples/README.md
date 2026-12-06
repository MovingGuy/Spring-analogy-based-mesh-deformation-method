# 屏障能量动网格算例

本目录给出《网格变形技术方案》中“线弹簧–扭转弹簧–有向面积屏障”方法的三个论文算例。
完整的实现与调试记录见 Obsidian 库中的 `项目架构与运行指南.md`；代码结构见同库 `程序落地及代码实现.md`（库路径见根 [README](../README.md) 的“文档”一节）。

| 算例 | 模型 | 运动 | 脚本 |
|---|---|---|---|
| 1 | NACA0012 翼型（15,623 节点 / 30,851 单元） | 单步旋转，默认 1.6 rad | `case1_naca0012.jl` |
| 2 | P30N30 尾翼（16,512 节点 / 32,439 单元） | 单步 / 连续旋转，默认 -1.38 rad / -1.9 rad | `case2_p30n30.jl` |
| 3 | 金属颗粒（1,320 节点 / 2,466 单元） | 连续平移 + 质量阈值重构 | `case3_particle.jl` |

核心实现位于 `src/methods/BarrierMesh/BarrierMeshMethod.jl`，总能量为

```
E(q) = E_L(q) + E_T(q) + E_A(q)
E_L  = Σ_e μ A_e^0 c_L/6 Σ_a ((l_a-l_a^0)/l_a^0)^2
E_T  = Σ_e μ A_e^0 c_T/6 Σ_m (θ_m-θ_m^0)^2
E_A  = Σ_e μ c_A A_e^0 Φ(J_e),   J_e = A_e/A_e^0
Φ(J) = 0 (J≥Jc), (Jc-J)^4/(J-Jmin)^2 (Jmin<J<Jc), +∞ (J≤Jmin)
```

自由节点满足 ∇E=0，由解析梯度/切线 + Newton 迭代求解；每个物理步内部使用
保向线搜索和自适应边界子步。该方法不修改原有 `MovingMesh`，旧方法仍可作为对比基线。

## 运行

所有脚本都从仓库根目录运行；计算环境需已安装仓库原有依赖（Pardiso、PyPlot、Gmsh 等）。

```bash
# 算例 1：NACA0012 单步 1.6 rad
julia --startup-file=no examples/case1_naca0012.jl
julia --startup-file=no examples/case1_naca0012.jl 2.2
julia --startup-file=no examples/case1_naca0012.jl sweep 1.6,2.0,2.2

# 算例 2：P30N30
julia --startup-file=no examples/case2_p30n30.jl                       # 单步 -1.38 rad
julia --startup-file=no examples/case2_p30n30.jl -1.38
julia --startup-file=no examples/case2_p30n30.jl continuous -1.9 -0.05 # 连续旋转（默认增量）
julia --startup-file=no examples/case2_p30n30.jl continuous -1.9 -0.01 # 论文增量（实测更快、末态质量更好）

# 算例 3：颗粒连续平移（默认质量阈值 0.15，与原脚本一致可传 0.2）
julia --startup-file=no examples/case3_particle.jl
julia --startup-file=no examples/case3_particle.jl 0.2
```

算例 0（7 节点 / 9 单元基准网格，5 个单步位移工况，新旧方法与扭转弹簧法对比）：

```bash
# 计算：写出 result/benchmark/case0/<case>/<method>_{nodes,elements,quality}.csv 与 summary.csv
julia --startup-file=no examples/case0_benchmark.jl

# 图：默认仍是三列图 fig02.png（旧命令不变）
julia --startup-file=no examples/plot_case0_figs.jl
# 论文返修用的两列图（本文方法 | 扭转弹簧法），带 (a)–(j) 面板标签
julia --startup-file=no examples/plot_case0_figs.jl --methods new,tsm --out fig02_two_panel.png --tags

# 从 summary.csv 抽两法对比小表（数值原样搬运，不重算）
julia --startup-file=no examples/case0_summary_two_method.jl
```

设置环境变量 `BARRIER_PLOT=1`（算例 3 中在脚本末尾）可输出变形网格图与质量云图：

```bash
BARRIER_PLOT=1 julia --startup-file=no examples/case1_naca0012.jl 1.6
```

结果默认写入 `result/barrier/<case>/`：

- `<tag>_nodes.csv`：节点 id、x、y；
- `<tag>_elements.csv`：单元编号、域编号、三个节点；
- `<tag>_quality.csv`：逐单元偏度质量；
- `summary.txt`：收敛信息、最小面积比、能量分量、质量统计；
- 连续旋转/平移还输出 `history.csv` / `sweep.csv`。

## 参数说明

`BarrierMeshOptions` 的主要参数：

- `cL, cT, cA`：线弹簧、扭转弹簧、面积屏障权重（默认均为 1）；
- `Jc`：屏障激活阈值（默认 0.5）；
- `Jmin`：屏障严格下界（默认 0.05）；
- `Jstop`：线搜索实际使用的保守下界（默认 0.10，必须满足 Jmin < Jstop < Jc）；
- `maxNewton, tolR, tolq`：Newton 迭代上限与相对收敛容差；
- `maxSteps, minStep`：自适应边界子步的上限与最小比例。

连续旋转采用“固定初始参考 + 上一步总位移热启动”的推进方式：
`MovingMesh_Barrier` 的 `qStart` 关键字把上一步相对初始网格的**总位移**
作为初值，参考几何始终为初始网格，求解从该状态连续过渡到新的边界目标。
若每一步都从当前网格重建参考（纯增量式），小步长误差会累积，
P30N30 在约 0.5 rad 后网格质量会快速退化并导致 Newton 失败。

算例 1 使用 `Jmin=0.05, Jstop=0.10`；算例 2 需要允许更大的局部压缩，
使用 `Jmin=1e-3, Jstop=2e-3`；算例 3 使用 `Jmin=0.05, Jstop=0.10`，
并在单元质量低于阈值时调用 Gmsh 全局重构（`min_size=0.2, max_size=2.5`）。

## 已验证结果

以下为本实现最终代码的运行结果（Windows 11，Julia 1.11.1，Pardiso）：

| 算例 | 收敛 | 子步/Newton | min J | 质量 min / mean | 翻转 | 墙钟 |
|---|---|---|---|---|---|---|
| NACA0012 θ=1.6 | 是 | 24 / 367 | 0.12859 | 0.00836 / 0.79412 | 0 | 102.1 s |
| P30N30 单步 θ=-1.38 | 是 | 13 / 225 | 0.12579 | 0.01617 / 0.88150 | 0 | 65.8 s |
| P30N30 连续 θ=-1.9 | 是（38 步） | 末步 2 / 19 | 0.09946 | 0.00966 / 0.86171 | 0 | 112.7 s |
| 颗粒平移（阈值 0.15） | 46/46 步 | — | — | 0.22088 / 0.89644 | 0 | 247.4 s |

累计平移 49.501 mm，共重构 12 次。墙钟为本机 2026-11-25 复核值；历史记录（230.8 / 209.6 / 973.7 / 501.2 s）与之相差 2–9 倍，原因是稀疏解走了 UMFPACK 回退而非 Pardiso，详见 `doc/项目架构与运行指南.md` §4.4。

连续旋转的 `min J` 和 `quality min` 是外边界推进过程中的极小值，
说明单元被强烈压缩但仍保持有向面积为正；-0.05 连续算例在末步激活 1,389 个屏障单元。

## 数值验证

```bash
julia --startup-file=no test/test_barrier_derivatives.jl
```

该测试用有限差分校验线弹簧、扭转弹簧、面积屏障以及总能量的解析梯度与
Hessian，并检查保向步长 αmax 是否精确落在 `J=Jstop` 上。

## 注意事项

- NACA0012 的 2.2 rad 及以上单步旋转需要较长时间（数百次 Newton 迭代）；
  算例 1 默认 1.6 rad。
- 算例 3 的轨迹共 46 个时间步、总位移约 49.5 mm；重构次数与阈值有关
  （阈值 0.15 与论文一致，0.2 对应原 `scripts/linear` 脚本）。本实现在阈值 0.15
  下共重构 12 次；修订稿采用 12 次。旧稿的 7 次来自不同的质量度量与重构触发
  时机，不再作为当前结果使用。轨迹仍完整完成且无单元翻转，最终 `qmin≈0.221`。
- 算例 2 连续旋转 -1.9 rad 的最终结果 `qmin≈0.0097`、无翻转，说明屏障法
  在极端压缩下仍保持有向面积为正；该算例墙钟约 16 min。
- 本机 Gmsh 初始化约需 5 min（与算例本身无关），算例 3 的墙钟时间主要
  由该固定开销和重构次数决定。
- Windows 下 Gmsh 与 PyPlot 存在 libssl DLL 加载顺序冲突，`case3_particle.jl`
  已在文件开头先 `using Gmsh`，请勿调整该加载顺序。
- 三维扩展、并行组装等不在当前实现范围内。
