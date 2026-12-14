# 单基地混响独立物理版（`Mono_Rev_code_physical`）

本目录是可独立运行的单基地海面和海底混响 MATLAB 源码包。传播、散射、环带加密和脉冲门计算采用 App 的方法，运行所需的 MATLAB 函数均随本目录提供。`private/SYNC_MANIFEST.json` 和 `.csv` 记录从 ACT2 同步时的 SHA-256。本工程在该副本上更新了坡折补射和近源环带，清单保留作原始来源记录。输出为单位发射源的三分量相对混响级（dB），模型版本为 `physical_boundary_paths_v2`。

## 可直接运行的算例

在 MATLAB 中切换到本目录，选择下面一个脚本运行。两者均使用变声速剖面，需配置 Bellhop。脚本自动分批清理中间射线文件，在本目录的 `sound_field_workspace` 下为每次计算新建结果目录，保存 MAT、CSV 和 PNG。

| 命令 | 默认设置 | 结果目录 |
|---|---|---|
| `run_flat_munk` | 平衡模式，5000 m 平底，Munk 剖面，收发同址同深 1300 m，200 Hz，12 s | `result.output_dir` |
| `run_workspace_case` | 快速模式，3 个平台各 36 个方位，发射深度 100 m、接收深度 50 m，200、400、800 Hz，50 s | `results{1}.output_dir` 等 |

第二个脚本的地形、各方位声速剖面和平台参数都直接写在脚本中，不依赖上级目录的历史参数文件。单方位试算可在脚本开头设置 `platform_ids = 1` 和 `azimuth_deg = 0`。单方位使用整圆权重，不能代表实际非均匀环境的全方位平均。原始地形给到 200 km，实际按旧参数导入入口使用 30 km 查询距离、0.1 km 初始环宽上限，并自动扩展到覆盖 50 s 的散射域。旧参数没有指定脉宽和散射系数，脚本采用独立版的 0.5 s、海面 −40 dB、海底 −27 dB 及粗糙度 0.2。海况和横波字段仅保留原值，未加入散射或传播计算。

快速和平衡模式的导出图及 MAT 重绘图显示“未做收敛检查”。已执行但未通过的抽样检查、散射域不完整仍分别提示。

## 独立运行与外部 Bellhop 配置

- **平底等声速算例**采用解析镜像路径，无需调用 Bellhop。
- **斜底或变声速算例**调用受控外部 Bellhop（`RG*`/`R*` 弱声线截断受控模式）。可执行程序路径按以下顺序解析（绝不依赖 `which('bellhop.exe')`）：
  1. `cfg.bellhop_executable`（绝对路径）；
  2. 环境变量 `MONO_REVERBERATION_BELLHOP` 或 `SONAR_BELLHOP_EXECUTABLE`（绝对路径）；
  3. 未显式指定且位于工程内时，回退至工程同级目录 `../windows-bin-20201102/bellhop.exe`。
- 公开入口 `fun_computation_RL_Main` 强制 `cfg.receiver_gain_db == 0`（显式非零输入报 `sonar:NonZeroReceiverGain`）及 `ReverberationTimeStepS <= PulseDurationS`（`sonar:ReverberationTimeStep`），与主工程保持契约一致。
- 本目录不会调用旧 `Mono_Rev_code` 自带的 Bellhop。当前获准使用的受控版本为 `D:\atWin10_2020_11_4\windows-bin-20201102\bellhop.exe`（SHA-256：`7e7809a64c3bf734aff6d28d0d4d52b1b4bd203d81676e3241ffd3189941b505`）。

```matlab
% 项目外干净路径运行示例（先 cd 至独立目录副本）
restoredefaultpath;
addpath(pwd, '-begin');
setenv('MONO_REVERBERATION_BELLHOP', 'D:\atWin10_2020_11_4\windows-bin-20201102\bellhop.exe');

cfg = reverberation_param();
% 或显式设置：cfg.bellhop_executable = 'D:\atWin10_2020_11_4\windows-bin-20201102\bellhop.exe';
r = reverberation_result(cfg);
t = validate_mono_reverberation_revised();
```

### 公开入口

- `reverberation_param()`：生成可编辑的默认参数结构体（含 `bellhop_executable` 字段）。
- `fun_computation_RL_Main(cfg, output_dir, progress_callback)`：逐方位计算海面、海底和总相对混响级。第三个参数可省略，用于在完成一个方位后报告已完成数与总数。
- 若提供 `cfg.map_window_s`，宽度须为曲线时间步长的正整数倍。返回 `map_time_edges_s` 以及各有效径向的 `surface_cell_power` 和 `bottom_cell_power`，矩阵的行对应环带，列对应地图时段。功率已按扇区面积折算并按时段平均，最后一段按实际宽度平均。地图启用时，散射域覆盖时窗使用曲线总时长。
- 主入口各径向的 `surface_cell_area_m2` / `bottom_cell_area_m2` 与地图功率均为扇区口径（m²），即使未请求地图时序，面积仍为扇区面积。明确别名为 `*_sector_cell_area_m2`，历史整环面积保留为 `full_ring_*_cell_area_m2`。低级径向内核继续输出 `cell_area_reference='full_ring'` 的整环面积。`reverberation_map_areas(result)` 在有明确 `sector_weight` 时仅升级面积、从不修改功率，可以重复调用；缺权重或缺面积的旧字段不补猜。独立方位拼接方先分配功率，再调用该转换。
- `reverberation_result(cfg, output_dir)`：计算并保存 `reverberation_result.mat`、`reverberation_result.csv` 和三分量 PNG。CSV 的 `time_domain_complete` 表示相应时间格的散射域覆盖状态。
- 独立入口默认保留原始文件。大算例建议设 `cfg.options.ReverberationKeepIntermediateRays=false` 并保持 `ReverberationDeferCleanup=false`，启用逐批释放及空间监控（需要 MATLAB JVM）。默认保留磁盘空间 2048 MiB（`ReverberationDiskReserveMiB`），单批上限 2048 MiB（`ReverberationBatchLimitMiB`）。约每 100 ms 采样一次，可能短暂超限。严格拒绝时预计超过 32 MiB（`ReverberationDiagnosticLimitMiB`）的诊断改存摘要，空间不足时可跳过保存。设置 `ReverberationReuseProfiles=true` 可在该模式下对完全相同的全向剖面启用同次运行内的结果复用。
- 逐批保护会按原始角网格拆分大角扇。运行中达到上限的 85% 时，对多条声线主动减半重试，检查结束时超限也会重试。单条声线仍超限或实际磁盘剩余空间不足时停止。分批结果按原顺序拼接后进行跨批次的相邻声线计算。可设 `cfg.options.ReverberationTraceBatches=true` 打印角扇分批信息。
- 仅需丢弃已解析 RAY 时，可设 `cfg.options.ReverberationDiscardParsedRays=true` 并保留 `ReverberationKeepIntermediateRays=true`。完整读取并校验发射角后释放该批原始 RAY，读取失败或达到轨迹容量上限的文件保留供诊断。此模式保留 ENV、BTY、SBP、PRT 和路径诊断，未启用逐批空间保护。
- `plot_surface_bottom_total_reverberation(source, ...)`：支持默认模板、参数结构体、已算结果 MAT，以及通过显式文件路径导入旧 DAT/MAT 参数文件（项目外副本可直接传入数据文件路径，并通过 `Overrides=struct('bellhop_executable', ...)` 指定 Bellhop）。
- `test_mono_reverberation_revised([legacy_mat, legacy_dat])`：不启动 Bellhop 的解析与散射核回归。项目外未传入历史文件路径时自动跳过旧 DAT/MAT 一致性核对。
- `validate_mono_reverberation_revised([output_dir, bellhop_executable])`：含平底、斜底、线性声速、单程反射与 Thorp 吸收、严格拒绝和窄角扇拒绝的完整验证。
- `mono_reverberation_test_api(action, ...)`：供外部验收或对照脚本在独立目录作用域内直接调用 `private/` 求解器（如 `boundary_ray_paths`、`surface_direct_paths`、`flat_boundary_paths`），避免复制单个私有文件导致路径误解析。

## 物理路径、折点与海面近掠射直达处理

- **平底等声速**使用镜像路径（`private/mono_flat_boundary_paths.m`）。一条镜像路径对应一条物理到达，均匀水中扩展为 `1/L²`，逐次计入终点之前的界面反射与单程 Thorp 水体吸收。该解析后端直接计算射线路径，无需发射角扇、射线步长 `RayStepM` 或界面内缩 `BoundaryInsetM`。
- **斜底或随深度变化的声速**使用受控 Bellhop 的 `RG` 模式（`private/mono_boundary_ray_paths.m`）：
  - 在真实海面（`z = 0`）与真实分段线性海底上，对同一拓扑前缀的相邻射线按发射角求根，以距离对发射角的导数计算射线管扩展，并沿轨迹积分时延与单程水体吸收。
  - **海底坡折处理**：对跨相邻海底平面的折点角区间进行双侧补射加密（`private/mono_refine_boundary_corners.m`、`private/mono_boundary_corner_limit.m`），在各自平面同侧独立求根，并结合另一腿已解析路径检查双程时间窗（`private/mono_boundary_pair_windows.m`）。
    若某一侧只有一个达到割线最小距离的样本，在同侧的角度空档补射。补射仍须通过拓扑前缀和底面编号检查。
    若双侧前缀均得到验证，可用界面间的最小竖向路程、水平净位移和声速上界估计双程时延下界。只有该下界超出接收窗才把未解的折点候选标记为窗外，并保留其诊断。
  - **海面近掠射直达分支**：对实际发射角扇内零反射、零转向的海面首撞击路径，采用与 ENV 文本舍入一致的分段线性声速剖面解析求根（`private/mono_surface_direct_paths.m`），避免相邻射线一端触海面而另一端水中转向导致近掠射直达腿漏算。解析分支覆盖线性梯度、常声速段与最大声速平台（区分单点可积临界距与有限厚度常速平台发散），并对整条直达路径检查地形节点、SSP 节点及切线极值处的海底法向净空（区分浅滩遮挡、近切触未解与无交叉），且不把数值求根失败误判为几何无根。
  - **零反射转向路径**：经水体折射转向后无界面反射抵达海面的路径保持在 Bellhop `RG` 分支中独立求根，不误归为直达路径；对于声源上下均正梯度（上折射）剖面，`α = 0°` 处由解析直达与转向分支精确衔接，不重复登记也不产生虚假断链。
- 两种后端均以真实物理界面为终点，末次散射由散射核单独计算。`BoundaryInsetM` 用于历史输入兼容。斜底散射保留局部底面切向投影符号。海底粗糙微元与漫散射共享半球积分能量预算，海面和海底的漫散射系数上限分别为 `10log10(3/(2π))` 与 `−10log10(π)` dB，设为 `-Inf` 可关闭对应漫散射项。

## 环带、脉冲门与散射域

- `cfg.range_step_km` 是初始环带宽度上限。默认启用 `cfg.options.ReverberationAdaptiveRangeGrid`，按脉宽、最低声速和底坡细分，并将坡折对齐到环带边界。近源处按收发端距最近界面的间距细分环带，解析扩展和入射角的快速变化。正粗糙度 s 进一步将 asinh(r/净空) 的步长限制为 min(1/4,s/4)，斜坡乘以坡度修正，解析近垂直粗糙峰；s=0 仍明确关闭粗糙项。该网格随距离放宽，单径向预算仍为 25000 环带，无法解析或无法完成相邻网格比较时不通过空间验收。默认允许两轮空间加密（`ReverberationMaxSpatialRefinements=2`）。有完整门时，Bellhop 分支使用目标门内平均总功率误差判据，平底镜像分支同时检查海面、海底、总曲线逐格变化；各曲线的独立状态始终输出。无完整门时，初始网格的延迟尺度改用时间格宽，所有分支均须通过三条曲线的逐格检查，容差为 max(0.25,2×门容差) dB。角扇验收和空间收敛分别保留诊断，`result.boundary_sampling_passed` 表示合并结果。
- `cfg.options.ReverberationTargetGateTimesS` 为可选的目标门起始时刻向量，程序保留调用方的输入顺序。每个目标门覆盖一个脉宽，按路径到达与门的重叠时长做线性功率平均。输出的 `target_gate_start_s`、`target_gate_end_s` 与输入逐一对应，`surface_target_gate_relative_power`、`bottom_target_gate_relative_power`、`total_target_gate_relative_power` 使用单位源线性功率。省略目标门时，以整个 `cfg.duration_s` 作为散射域覆盖时窗。完整目标门从 0 s 起按一个脉宽设置，结尾补上一个恰好在 `cfg.duration_s` 结束的门，供空间收敛检查。时窗短于一个脉宽时只检查时序曲线。
- 比较同一组 App 输入时，使用对应的地形、声速、收发配置、环带上限和目标门。可令 `cfg.options.ReverberationSpatialNoiseFloorRelativeDb` 等于 App 的 `接收噪声级 − 处理增益 − 发射源级 − 30 dB`，对齐空间加密使用的绝对比较下限。默认值 `-Inf` 适用于仅有相对混响声级的场景。对照 App 输出的曲线，可从其接收混响级减去发射源级。
- `cfg.maximum_range_km` 是查询参考半径。`ReverberationExtendScatteringDomain=true` 时，程序根据传播速度上界和覆盖时窗扩展散射外域。显式指定目标门时，覆盖至最晚结束的目标门，所有门须完整落在 `cfg.duration_s` 内。实际可积分范围由输入地形中的连续水域和覆盖长度确定，可同时对照 `scattering_domain_range_km` 与 `required_scattering_range_km`。地形资料不足的目标门功率标记为 `NaN`，状态见 `target_gate_domain_complete`。时序曲线保存已积分散射域的功率，具体时间格的覆盖状态见 `time_domain_complete`，相应原因见 `domain_status_by_bearing`。如需分析完整尾段，应提供覆盖相应外域的地形剖面。

## 抽样检查与诊断字段

首达边缘另有独立保护：平底等声速初始网格按海面、海底直达路径对的首个有效时间格和记录终点切分，最多增加四条边界，无须枚举时间格与镜像路径对的笛卡尔积。所有分支对空分量再按声速上界和各腿到线性地形段的最小距离之和检查可达性，仍可能返回的空分量记录 `spatial_convergence.empty_support_unverified`，不会因两级同零而通过。这个距离是保守下界；它不能保证任意复杂传播或方向图的零信号已获证明。原阈值、空间轮次及 25000 环带预算保持原定义。

| 参数 | 默认值 | 用途 |
|---|---:|---|
| `BeamRayCount` | 721 | Bellhop 几何路径后端的初始角扇；每轮加密至 `2N−1` 条。 |
| `BeamMinAngleDeg`、`BeamMaxAngleDeg` | −89.9°、89.9° | 数值角扇边界；物理指向性由方向图给出。 |
| `RayStepM` | 0 | 几何后端默认取环境深度的十分之一作为初始步长，或使用指定米值，并做减半步长检查。 |
| `BoundaryRelativeTolerance` | 0.10 | 海面和海底分别检查曲线及逐环带积分的相对线性功率 L1 变化，取最大值。 |
| `BoundaryMaxRefinements` | 2 | 最大加密轮数，每轮检查角密度、半步移角和积分步长减半。 |
| `ReverberationBoundaryToleranceDb` | 0.1 dB | 射线采样对照的局部声级差和空间加密对照的目标门误差阈值。 |
| `BoundaryUnresolvedAction` | `'error'` | 射线路径抽样未通过时停止。设为 `'warn'` 可获取标记为未通过的诊断曲线。 |

`result.spatial_convergence` 记录是否执行相邻网格复算、是否收敛、目标门误差和三条逐格曲线的独立通过状态；各径向同名字段另含三条曲线的误差。未执行复算时 checked=false、converged=false、误差 NaN，空门的门误差亦为 NaN。显式关闭空间复算时 boundary_sampling_passed 继续只表示路径抽样验收；全部径向缺测为空时不会通过。各径向 `path_quality.transmit` / `path_quality.receive` 给出射线、折点及海面直达诊断：
- `surface_direct_paths` 与 `surface_direct_details`（候选格索引、距离、发射角、入射角、单程时延、弧长、扩展、计入单程吸收后的功率与损耗 dB）；
- `unresolved_surface_direct_cells` 与 `surface_direct_unresolved`（未解格索引、距离及明确原因，如 `critical_grazing_limit`、`near_bottom_tangency`、`grazing_surface_incidence`、`near_caustic_spreading`、`root_solver_failed`、`clearance_solver_failed`）；
- `surface_direct_elapsed_s`（海面直达解析分支用时）。

## 地图单次采样接口

独立入口不指定 `cfg.options.ReverberationMode` 时保留原来的迭代和验收逻辑。设为 `'quick'` 时固定 721 条主射线，关闭局部补射并采用初始自适应网格。设为 `'balanced'` 时固定 1441 条主射线，保留局部补射，将每个初始环一分为二，并将显式或自动步长减半。实际步长记录在各方位的 `path_quality.final_ray_step_m`。

这两种模式均只求解选定网格，结果标记 `boundary_sampling_checked=false`、`boundary_sampling_passed=false` 和 `spatial_convergence.checked=false`。单次采样仍保存路径覆盖及未解析事件。磁盘空间、输入数据与传播程序错误照常中止。独立调用时应显式设置 `ReverberationKeepIntermediateRays=false` 以启用分批清理。

## 适用范围

本独立程序采用 N×2D 等方位扇区几何声线近似，讨论范围是海面和海底边界混响。绝对接收声级仍需要与海况和底质相符的散射参数标定。App 另将混响、回波和环境噪声合成并计算 SINR。

分段线性地形在首个有限非正深度节点处求零深交点，保留最后正深点至岸线之间的水段。为 Bellhop 正水深要求，数值端点取不大于 1e-6 m 的正深度，诊断为 `coastal_depth_cutoff`；该残余区间的最早可能回波以 2r/c_max 计入时间覆盖，早于该时刻的完整接收窗仍可完整。NaN/Inf 缺测不插值跨越、不视为陆地。径向空间检查不替代方位检查，也不保证任意变声速多路径的窄峰均已解析；复杂传播应结合角扇诊断与更细网格复测。联合镜面反射与散射的能量收支、低频粗糙模型适用性和真实海区绝对级仍受原有模型限制。
