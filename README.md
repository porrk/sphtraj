# sphtraj：球面中心投影 B 样条轨迹优化

纯头文件 C++17 球面航路规划器，核心代码无第三方依赖，自带精简 L-BFGS。当前实现包括：

- **大圆初值优先**，将采样点投影出膨胀障碍后拟合、优化；没有可行解时才使用球面切线图兜底。
- R³ 夹持三次 B 样条与中心投影曲线 `γ=c/|c|`，能量、曲率、速度、障碍和径向正则均使用解析梯度。
- 每周期重规划：旧航路拼接、热启动、碰撞/退化/绕行长/转弯半径校验，以及旧解保留和从零重规划回退。
- 起点位置与航向约束、可选起点曲率钉扎；**终点只约束位置，不约束终端航向或曲率**。
- 可选线性转弯半径硬剖面：两个剩余航程—半径端点定义线性模型，优化期使用可微超限罚，采纳前逐采样点硬校验。
- 弧长与参数互查、最近点、横向/航向误差、前视点和球面纯追踪曲率。

当前版本没有终端航向约束、同伦守卫、近端冻结或主动同伦切换。硬转弯约束未启用时保持原有软曲率正则行为。

## 目录

```text
include/sphtraj/
  sphere_math.hpp      Vec3、旋转、slerp、球冠、经纬度与球面几何工具
  bspline_basis.hpp    夹持均匀三次 B 样条基函数及 1/2 阶导、Gauss-Legendre
  lbfgs.hpp            精简 L-BFGS（弱 Wolfe 线搜索、最大步长）
  sphere_spline.hpp    γ=c/|c| 的几何闭式、弧长表、s<->u、最近点、纯追踪
  tangent_graph.hpp    球面切线图 + Dijkstra，冷启动失败时的兜底前端
  sphere_planner.hpp   大圆初值、代价/解析梯度、拟合、重规划与校验
examples/demo_replan.cpp  闭环仿真演示
tests/test_core.cpp       数学、边界条件、回退和参数行为自检
tools/plot_demo.py        演示结果绘图（需要 matplotlib）
```

## 编译与测试

在本目录运行：

```bash
# 核心自检
g++ -std=c++17 -O2 -Iinclude tests/test_core.cpp -o test_core
./test_core

# 闭环演示；输出目录需先创建
mkdir -p out
g++ -std=c++17 -O2 -Iinclude examples/demo_replan.cpp -o demo_replan
./demo_replan out
python3 tools/plot_demo.py out  # 生成 out/demo.png
```

也可以使用 CMake：

```bash
cmake -B build
cmake --build build
ctest --test-dir build --output-on-failure
mkdir -p out
./build/demo_replan out
```

## C++ 用法

```cpp
#include "sphtraj/sphere_planner.hpp"
using namespace sphtraj;

PlannerParams prm;
prm.R = 1000.0;                 // 球半径，长度单位由调用方统一
prm.kappaMax = 1.0 / 40;       // 曲率软罚归一化尺度，不是硬上限
prm.spanLength = 50.0;
prm.optMargin = 10.0;           // 优化时的障碍膨胀
prm.checkMargin = 4.0;          // 校验时的障碍膨胀，通常小于 optMargin
prm.maxDetourRatio = 3.0;       // 异常绕行长度限制；<=0 时关闭

// 可选：剩余航程 0–1000 对应的半径 20–100，中间线性插值并夹持端点。
prm.turnRadius.enabled = true;
prm.turnRadius.startRemaining = 1000.0;
prm.turnRadius.startRadius = 100.0;
prm.turnRadius.endRemaining = 0.0;
prm.turnRadius.endRadius = 20.0;
prm.turnRadius.wExceed = 1e3;   // 优化期超限罚；硬校验始终启用

SphereTrajPlanner planner(prm);
planner.setObstacles(obstacles); // {中心单位向量, 物理测地半径}
planner.setGoal({pg, hg, 0.0});  // 当前仅消费 pg；hg 是占位，不约束终端航向

PlanStats initial = planner.planFromScratch({p0, h0, kappa0});
if (!initial.valid) {
  // 没有可采纳的新航路。
}

// 可选：每周期根据当前机动能力更新曲率反馈及软罚归一化。
planner.setKappaMax(1.0 / rMin);

// 每个控制周期：state={p,h,当前曲率}，advanceDist 通常取 v*latency。
PlanStats st = planner.replan(state, v * latency);
if (planner.hasPlan()) {
  TrackingRef ref = planner.trackingReference(state, Ld);
  // ref.crossTrack / headingError / lookaheadPos / kappaPurePursuit / remaining
}

// 航路几何查询。
const SphereSpline& c = planner.curve();
double length = c.length();
auto g = c.geom(c.uOfS(s));     // g.pos/g.tangent/g.kappaU/prm.R
```

位置使用单位向量；障碍半径、弧长、前视距离和曲率使用一致的物理单位。内部单位球弧长与物理长度通过 `R` 换算，物理曲率为 `kappaU/R`。

### 前视点模式

`PlannerParams::lookaheadRatio` 控制前视点：

- `0 < lookaheadRatio <= 1`：`Ld=min(lookaheadRatio*remaining, lookahead)`。远场受 `lookahead` 上限约束，近场随剩余弧长收缩，前视点保持在曲线上。
- 其他值（0、负数或大于 1）：固定前视距离 `Ld=lookahead`。前视弧长越过终点时，沿终点切向大圆继续外延。

当前没有 `terminalDist` 近距吸附接口，也没有 `considerClassSwitch()` 主动同伦切换接口。

## 当前规划流程

### 1. 从零规划 `planFromScratch`

1. 在起点到目标的大圆上等弧长采样，并进行 4 轮障碍边界投影。
2. 用固定端点的等参数最小二乘拟合控制点，再以 L-BFGS 优化。
3. 分段求解并校验中间结果，保留代价最低且同时满足碰撞、退化、绕行长和可选转弯半径要求的候选。
4. 没有可行候选时，将障碍权重 `wObs` 放大 10 倍热启动重解；最多三轮。
5. 大圆路线仍无可行解时，才调用球面切线图生成绕障折线，再执行同样的拟合、优化和校验。
6. 只有校验通过的曲线才会写入 `curve_`；从零规划失败不会留下未通过校验的初值。

切线图使用膨胀后的球冠障碍、起终点引导段、大圆切线/边界圆弧和 Dijkstra。它提供无碰折线初值，但不考虑曲率约束。

### 2. 周期重规划 `replan`

1. 将实测位置投影到旧曲线。
2. 位置误差不超过 `stitchPosTol` 且航向误差不超过 `stitchHeadingTol` 时，从旧曲线取拼接状态，包含位置、切向和曲率；否则使用实测状态。
3. 拼接分支可用 `advanceDist` 补偿计算与通信延迟。
4. 对旧曲线剩余段按参数均匀采样，经缓存的 Cholesky 最小二乘拟合得到热启动，再执行重规划优化。
5. 新候选必须同时通过禁飞区、退化、`maxDetourRatio` 绕行长和可选转弯半径硬校验。

回退状态如下：

| `PlanStatus` | 当前行为 |
|---|---|
| `Ok` | 新候选通过校验并被采纳。 |
| `KeptPreviousInfeasible` | 新候选未通过校验，但旧航路剩余段仍有效，继续保留旧航路。 |
| `FrontEndReplan` | 新旧候选均不可用，从零重规划后获得有效航路。实际求解仍先尝试大圆初值，必要时才走切线图。 |
| `Failed` | 从零重规划也未得到可采纳航路；调用方应同时检查 `hasPlan()` 和返回统计，处理回退。 |

`PlanStats` 中 `valid/length/minClearance/maxKappa/spans` 描述对应的保留曲线，`iters/evals/cost` 描述本次求解。`minClearance` 是相对于 **`radius + checkMargin`** 的净距，不是相对于原始禁飞区边界的净距。

### 3. 硬校验与转弯半径剖面

`validate()` 按 `checkStep` 对受检航路段离散采样，要求：

- 所有采样点相对 `radius + checkMargin` 的净距非负；
- 环境曲线模长满足 `min|c| > 0.2`，避免中心投影退化；
- 剩余航路满足 `maxDetourRatio * 起终点直达距离 + 2*spanLength` 的长度上限；
- 启用 `turnRadius` 时，每个采样点满足 `|kappa_g(u)| <= 1/r_min(S_remaining)`。

两个端点 `(startRemaining, startRadius)` 和 `(endRemaining, endRadius)` 通过两点公式定义线性半径剖面，超出剩余航程区间时夹持到端点半径。`S_remaining` 在硬校验中使用候选曲线真实剩余弧长 `length-sOfU(u)`，不是目标直线距离。

硬校验记录 `maxKappaUtil=max(|kappa_g|*r_min)`，要求该值不超过 `1+1e-6`。`PlanStats.maxKappaUtil` 和 Python 的 `route_max_kappa_util` 可用于诊断。优化期则按参考航路的弧长比例估计剩余航程，以平方 hinge 超限罚和解析梯度引导候选回到可行域；最终是否采纳始终由真实弧长硬校验决定。

独立的 `kappaMax` **仍只是曲率反馈及软罚归一化尺度**。`setKappaMax()` 可在每周期更新该尺度，设为 0 可关闭归一化。自动 `leadLength` 只在构造 `SphereTrajPlanner` 时根据初始 `kappaMax` 确定，后续调用 `setKappaMax()` 不会重新计算它。

## 目标函数与跟踪

当前优化目标为：

```text
J = wEnergy*E + wBend*B + wKappaVar*Kv
  + wSpeed*Sp + wObs*O + wRadial*Rad + wExceed*Rturn
```

- `E`：最短与匀速参数化，`E = M∫|γ'|²du/Lref² ≥ (L/Lref)²`。
- `B`：曲率幅值软罚。
- `Kv`：相邻采样点的曲率变化软罚。
- `Sp`：参数速度下限，抑制尖点和打结。
- `O`：膨胀障碍的单侧三次穿透罚。
- `Rad`：控制点径向正则，消除中心投影的径向冗余。
- `Rturn`：可选转弯半径剖面的平方 hinge 超限罚，仅在启用剖面时生效。

障碍优化使用软罚，最终采纳由上述校验决定。障碍剔除利用 B 样条凸包性质，剔除本身精确；梯度由样本的 `(c,c',c'')` 经解析链式求导散射到控制点。

跟踪接口提供：

- 8 点 Gauss-Legendre 加自适应细分的弧长积分；
- `upper_bound` 定位 span 加 Newton 的 `s -> u` 互查；
- 窗口粗搜加带保护 Newton 的最近点查询；
- 带符号横向误差和航向误差、剩余弧长、曲率前馈和前视点；
- 球面纯追踪曲率 `κ = q·(p×h) / (R(1-p·q))`。

## 主要参数

| 参数 | 默认值 | 当前含义 |
|---|---:|---|
| `R` | 1.0 | 球半径。 |
| `kappaMax` | 1.0 | 曲率软罚归一化尺度，非硬上限。 |
| `spanLength` | 0.1 | 每个 knot span 的期望物理弧长。 |
| `minSpans / maxSpans` | 4 / 80 | span 数范围。 |
| `quadNodes` | 5 | 每 span 的 Gauss-Legendre 节点数。 |
| `pinStartCurvature` | true | 是否钉扎起点曲率。 |
| `optMargin / checkMargin` | 0 / 0 | 优化与校验时的障碍膨胀，通常 `0 <= checkMargin < optMargin`。 |
| `frontEndExtraMargin` | `0.5*spanLength` | 切线图前端的额外膨胀。 |
| `wEnergy / wBend / wKappaVar` | 1 / 0.02 / 1e3 | 能量、曲率幅值与曲率变化权重。 |
| `wSpeed / wObs / wRadial` | 1e3 / 1e4 / 1 | 速度、障碍和径向正则权重。 |
| `minSpeedFrac` | 0.3 | 参数速度下限比例。 |
| `maxStepFrac` | 0.5 | L-BFGS 单次迭代的控制点位移上限比例。 |
| `obsScale` | `0.2*spanLength` | 障碍穿透量归一化尺度。 |
| `lbfgsFull.maxIter` | 300 | 每轮从零规划的迭代上限。 |
| `lbfgsReplan.maxIter` | 40 | 周期热启动重规划的迭代上限。 |
| `stitchPosTol` | `0.5*spanLength` | 拼接位置容差。 |
| `stitchHeadingTol` | 15° | 拼接航向容差。 |
| `spanRatioLo / spanRatioHi` | 0.7 / 1.4 | span 数迟滞区间。 |
| `checkStep` | `0.1*spanLength` | 校验采样步长。 |
| `maxDetourRatio` | 3.0 | 异常绕行长度上限；`<=0` 关闭。 |
| `leadLength` | `1/kappaMax` | 前端引导段长度，仅在构造时自动计算。 |
| `lookaheadRatio` | 0 | `(0,1]` 使用比例前视；其他值使用固定前视。 |
| `turnRadius` | 禁用 | 可选两点线性转弯半径硬剖面；包含两个剩余航程/半径端点及 `wExceed`。 |

## Python 与项目集成

C++ 核心通过 [`../src/spline_planner_bindings.cpp`](../src/spline_planner_bindings.cpp) 暴露为 `entryEnvs._spline_planner`，nanobind API 与上述 C++ 接口一致。需要 Python 绑定时，在 `cpp_backend` 目录构建：

```bash
python3 -m pip install -e . --no-build-isolation --no-deps
```

项目通过 [`../../guidance_utils/planner.py`](../../guidance_utils/planner.py) 中的 `_SphTrajRoute` 使用规划器：

- Python/Engine 侧经纬度使用弧度，C++ 接口使用度和物理长度，转换由适配层完成。
- `Engine.min_turn_radius()` 每周期经 `r_min` 传入，调用 `setKappaMax(1/r_min)`；它只影响实测曲率限幅和软罚归一化。启用 `turn_radius_profile` 后，整条候选航迹的硬约束由独立线性剖面决定。
- 每次 `get_track()` 执行一次 `replan()` 和 `trackingReference()`；相同状态缓存可避免一次制导周期内的重复求解。
- 已飞过的禁飞区从活动障碍集中移除，`setObstacles()` 更新障碍集并保留热启动状态。
- `hasPlan()==false` 时，Python 适配层回退到当前位置至目标的大圆参考；该回退只提供跟踪参考，**不保证绕开禁飞区**。
- `setGoal()` 的目标航向仅为占位，项目当前也不使用终端航向约束。

禁飞区观测由 Python 适配层生成，不属于 C++ 规划核心：

- `frenet_sdf`：以飞行器当前位置为原点，沿当前规划航路的弧长 `s` 和左法向 `n` 构造符号距离场。盘外为正、边界为零、盘内为负，并截断到 `±d_safe_m`。
- `corridor`：输出逐窗口的 `[Δψ, d_left, d_right, κ]` 特征。
- 当前 [`env_config_linux.json`](../../../env_configs/env_config_linux.json) 使用 16×9 Frenet SDF，前向范围 0–150 km、横向 ±50 km、`d_safe_m=50 km`，即 144 维 NFZ 特征；与 12 维基础观测拼接后为 156 维。

当前项目规划配置为 `span_length=500 km`、`r_min=1000 km`、`opt_margin=30 km`、`check_margin=20 km`、`lookahead=150 km`、`lookahead_ratio=0`、`advance_time=0`。未显式配置的 `w_bend` 使用 Python 适配层默认值 0.1，`max_detour_ratio` 使用默认值 3.0。`turn_radius_profile` 已启用：剩余航程 0 km 对应半径 200 km，9000 km 对应半径 8500 km，`w_exceed=1000`。

## 演示场景与本次复测结果

`demo_replan` 使用地球尺度再入场景：起终点大圆距离约 9449.6 km，4 个静态禁飞区，`t=600 s` 时在航路前方 1500 km 处加入第 5 个禁飞区。速度从 7.0 km/s 线性降至 2.0 km/s，重规划周期 5 s，前视距离 125 km，包含侧向漂移和航向噪声。示例启用硬剖面：剩余航程 9500 km 对应半径 1200 km，0 km 对应半径 650 km；QEGC 软归一化半径也随时间从 1200 km 降至 650 km。

按本文命令使用 `g++ -O2` 本次复测得到：

| 指标 | 结果 |
|---|---:|
| 从零规划 | 32 span，航路长 9521.1 km，300 次迭代，41.41 ms |
| 初始航路 `minClearance` | 29.8 km（相对 `radius+checkMargin`） |
| 重规划次数 / 状态 | 372 次，全部 `Ok` |
| 重规划耗时 | 均值 1.634 ms，p50 1.529 ms，p99 3.606 ms，最大 4.254 ms |
| 平均 L-BFGS 迭代数 | 31.5 次/周期 |
| 最大硬剖面利用率 | 0.498018 |
| 相邻规划偏差（前 1000 km） | p50 1.165 km，p99 3.880 km，最大 21.535 km |
| 突现禁飞区当周期规划偏差 | 121.16 km |
| 实飞最大横向误差 | 5.79 km |
| 实飞轨迹相对原始禁飞区边界的最小净距 | 49.94 km |
| 到达 | `t=1855 s`，位置误差 6.609 km，剩余参考弧长 0.83 km |

演示中的 70° 目标航向只是 `setGoal()` 的占位输入，当前实现不保证终端航向。规划硬剖面利用率全程小于 1；跟踪指令最大利用率 100% 是跟踪层执行瞬时 `kappaMax` 限幅的结果，两套量分别记录。耗时和数值结果随平台、编译选项和场景变化，应在目标平台重新测量。

## 调参建议

- `spanLength`：与期望转弯半径同量级起步。过小会增加变量数和求解时间，过大则降低局部曲率分辨率；还应限制单 span 对应的角度，避免中心投影接近退化。
- `wObs`：增大可强化避障，但可能增加绕路。冷启动无可行解时会自动放大障碍权重热启动重试。
- `wBend / wKappaVar`：分别抑制曲率幅值与曲率变化，增大后通常更平滑，但可能增加航程或降低可行解数量。
- `maxDetourRatio`：用于拒绝异常大回环，新候选和保留旧航路都受检查；它不能替代禁飞区校验。
- `kappaMax`：按当前机动能力更新软罚归一化即可，不应把它当作安全限幅。严格转弯能力约束使用 `turnRadius` 航程剖面，必要时还应在控制层限幅。
- `turnRadius`：两个端点必须满足 `startRemaining > endRemaining >= 0`、`startRadius >= endRadius > 0`。`wExceed` 只影响优化期引导，硬校验始终生效；过紧剖面可能导致无可行航路。
- `checkStep`：应足以解析最小障碍和航路弯曲。校验是离散采样，较大的步长可能漏掉局部穿越。
- `optMargin / checkMargin`：根据跟踪误差、扰动和校验分辨率设置，通常保留 `optMargin > checkMargin`。
- `lbfgsReplan.maxIter`：默认 40 是每次热启动求解的迭代上限，也是影响最坏耗时的重要参数。
- `lookaheadRatio`：`(0,1]` 使用比例前视并在近场平滑收敛；0、负数或大于 1 时使用固定前视并允许越过终点外延。

## 替换为 LBFGS-Lite / LBFGSpp

`costGrad(pb, x, g)` 的接口是给定 `x` 返回代价并写入梯度，可以包一层 Eigen::VectorXd 适配器换成 LBFGS-Lite 或 LBFGSpp。建议保留当前最大步长限制，避免单次迭代跳入尖点或打结形状。

## 已知限制与旧接口清理

- 前端切线图不考虑曲率；可行绕障折线不保证满足真实转弯能力。
- 障碍优化使用软罚，采纳校验使用离散采样；当前实现不提供连续时间、连续弧长上的形式化安全证明。
- 无终端航向/曲率约束、无同伦守卫、无近端冻结、无主动同伦切换。转弯半径硬保证覆盖 `checkStep` 和 span 端点的采样位置，采样点之间仍依赖足够的校验分辨率。
- `wProx`、`goalLegLength`、`wGoalLeg`、`goalLeadLength`、`terminalDist`、`setHomotopyPole()` 和 `considerClassSwitch()` 均不属于当前 API，旧版对应调参结果也已移除。
- Python 大圆回退不等于安全绕障回退；调用方需要显式处理规划失败和禁飞区风险。
