# 输入参数索引

适用于 `T3D-lyh b0aa045`。先设置网格、平衡和演化变量，再按需选择体源与穿面通量。各节标明参数在 TOML 中的实际位置。

键名区分大小写。默认值指省略该键时的取值。标为“未设”的键直接省略。布尔值用 `true` 或 `false`，相对路径从运行目录解析。外部程序的原生模板参数由各程序定义。

<a id="framework"></a>
## T3D 框架

网格决定剖面节点和通量面的位置。平衡提供几何，组分表指定哪些密度和温度参与演化，时间与输出设置决定如何推进和保存。

<!-- 求解设置 | 径向网格 | 径向网格-grid -->
<a id="grid"></a>
### 径向网格 `[grid]`

密度和压强定义在径向节点上。通量取相邻节点之间的中点，最外节点给出边界条件。

| 参数 | 默认 | 类型、单位或可选值 | 含义与生效条件 |
|---|---|---|---|
| `N_radial` | 10 | 整数 ≥ 3 | 剖面节点数；含最外 Dirichlet 节点，活动壳层和中点通量面各有 N−1 个。 |
| `rho_edge` | 0.8 | 0 < ρ ≤ 1，无量纲 | 外侧剖面节点坐标，不一定是 LCFS 或最后一个活动界面。 |
| `flux_label` | `"torflux"` | `"torflux"`、`"rminor"` | 分别表示归一化环向磁通平方根和几何小半径比 r/a；影响几何、文件、模型之间的径向映射。 |
| `rho_inner` | ρ_edge/(2N−1) | 历史键，给值会警告 | 当前不能手动配置；内侧剖面节点由均匀网格决定，磁轴零通量独立施加。 |

<!-- 求解设置 | 时间推进 | 时间推进-time -->
<a id="time"></a>
### 时间推进 `[time]`

默认时间单位是参考时间 t_ref。`[time].alpha` 是时间离散权重，与剖面参数 `alpha` 无关。

| 参数 | 默认 | 类型、单位或可选值 | 含义与生效条件 |
|---|---|---|---|
| `dtau` | 0.5 | 有限正数，s 或归一化时间 | 初始步长；先限制到 dtau_max，最后一步可裁剪到 t_max。 |
| `dtau_max` | 10.0 | 有限正数，s 或归一化时间 | 步长上限。 |
| `dtau_adjust` | 2.0 | 有限实数 > 1，无量纲 | 拒步后的除数；合格接受步的增长倍率另固定为 2。 |
| `dtau_increase_threshold` | newton_threshold/4 | 非负有限实数，无量纲 | 接受步的 RMS 足够小才允许增长步长。 |
| `N_steps` | 1000 | 整数 ≥ 0 | 最大接受步数；0 时不推进。 |
| `t_max` | 1000 | 非负有限实数，s 或归一化时间 | 终止时间；0 时不推进，仍可写诊断。 |
| `alpha` | 1 | 有限实数 [0,1] | θ 隐式权重。0 显式，0 < α < 1 为 θ 方法；1 首步后向 Euler，之后用接受历史做变步长 BDF2。 |
| `max_newton_iter` | 4 | 整数 ≥ 1 | 每个尝试步允许的 Newton 迭代次数。 |
| `newton_threshold` | 0.02 | 非负有限实数，无量纲 | 常规 Newton 接受阈值（活动节点的相对剖面更新量 RMS；隐式残差另记诊断，不参与此阈值）。 |
| `newton_tolerance` | 0.1 | 非负有限实数，无量纲 | 达到迭代上限时允许的较宽接受阈值。 |
| `rms_converged` | 1e−16 | 非负有限实数，归一化空间变化率阈值 | 按各活动节点的相对空间平衡残差判断是否提前稳态终止；0 禁用，不等于 Newton 容差。 |
| `max_timestep_retries` | 20 | 整数 ≥ 0 | 同一已接受时刻还能重试的次数上限。 |
| `use_SI` | `false` | 布尔 | 为 true 时 dtau、dtau_max、t_max 为秒；只换算这三个量，倍率、RMS 阈值不换算。 |

<!-- 求解设置 | 平衡几何 | 平衡几何-geometry -->
<a id="geometry"></a>
### 平衡几何 `[geometry]`

根据输入文件选择几何和径向坐标。外部剖面与平衡数据必须使用一致的磁通标签。

- VMEC 与 DESC 使用 `torflux`。VMEC 仅读取已有平衡。在线平衡更新仅支持 DESC，要求参考小半径和活动壳体积保持在允许偏差内。
- Miller 与 GEQDSK 使用 `rminor`。GEQDSK 还需要恰好一个 GX 或 GS2-QL 几何提供程序。
- 要沿用平衡文件中的实际尺寸与磁场，保留[缩放总开关](#rescale-enabled)的默认值。

| 参数 | 默认 | 类型、单位或可选值 | 含义与生效条件 |
|---|---|---|---|
| `geo_option` | `"basic"` | `"basic"`、`"vmec"`、`"desc"`、`"geqdsk"`、`"miller"` | 圆形近似、VMEC wout、DESC 平衡、GEQDSK 或由读入文件提供的 Miller 几何。 |
| `geo_file` | 空字符串 | 文件路径 | VMEC 用 wout NetCDF；DESC 用原生平衡文件（通常 .h5）或 VMEC .nc；GEQDSK 用平衡文件，由后端读。 |
| `AspectRatio` | 0（basic 回退 4） | 正实数 R/a，无量纲 | basic 可设；VMEC、DESC、GEQDSK 由平衡确定；Miller 从输入数据确定。 |
| `iota23` | 0.75 | 正实数，无量纲 | 用于 ISS04 等的 ρ≈2/3 旋转变换；相关读入平衡可覆盖此值。 |
| `import` | `false` | 布尔 | Miller 必须启用，且共享 [import] 必须提供兼容几何；不用于替代 VMEC/ DESC 的 geo_file。 |
| `evolve_equilibrium` | `false` | 布尔；启用只支持 `desc` | 允许按输运压强触发重算。不能把固定几何的回归理解成已验证移动磁面守恒。 |
| `update_equilibrium` | 未设 | 布尔，历史别名 | 仅在 [geometry] 下等价于上项。两者同时出现且冲突会报错；[physics].update_equilibrium 不被读，官方旧算例保留该无效键。 |
| `desc_pressure_delta_threshold` | 1.25 | 启用时有限实数 ≥ 1 | 最大双向压强比超过该阈值才更新平衡。 |
| `desc_pressure_delta` | 2 | 启用时有限实数 ≥ 1 | 更新触发后，小于此双向压强比走扰动，大变化走完整求解。 |
| `desc_use_vmec_format` | 按文件后缀推断 | 布尔；保留未设可自动推断 | 控制 DESC 重算的输出格式及依赖 VMEC 格式的耦合路径，不改变输入读取器；.nc 时默认 true，原生格式默认 false。 |
| `desc_device` | `"auto"` | `"auto"`、`"cpu"`、`"gpu"` | 在导入计算后端前选择 JAX 设备；auto 优先可用 GPU。 |
| `geo_outputs` | `"geo/"` | 目录路径 | DESC 更新的平衡和日志目录，各次求解在隔离子目录。 |
| `use_beta_prime_alpha` | `false` | 布尔 | GS2-QL 用读入的 Miller β′_α 作为几何输入。 |
| `beta_prime_const` | `false` | 布尔 | 用初始或导入的 β′，而不是每次随剖面更新（现行 GS2-QL 分支）。 |
| `force_beta_prime_species` | `false` | 布尔 | 与 beta_prime_const 配合，沿用支持的 Miller 重启/几何所提供的 β′；不是所有几何均有该数据。 |
| `compute_surface_areas` | `true` | 布尔，兼容键 | 当前版本读取但无后续控制分支，不会关闭通量面面积计算。 |
| `overwrite` | `false` | 布尔，兼容键 | 当前 Geometry 只保存该键；不控制求解器后端各自的 overwrite。 |

<!-- 求解设置 | 尺寸与磁场 | 尺寸与磁场缩放-rescale -->
<a id="rescale"></a>
### 尺寸与磁场缩放 `[rescale]`

默认关闭整组缩放。直接使用 VMEC 或 DESC 的输入平衡时，可省略本节。旧输入若保留覆盖值而未开启，程序会在日志中提示。

```toml
[rescale]
enabled = false
```

- 关闭时忽略下表中除 `enabled` 之外的所有键，包括目标半径、磁场定义、场强和倍率。
- 开启后才应用各项设置。`L_mult = 1` 仅表示长度不再乘额外倍率，仍可覆盖半径或场强。
- 解析几何 `basic` 若需指定 `a_minor` 或 `Ba`，也要显式开启。可下载[双温度算例的新版输入](../W7X-ReLU-TeTi/index.html#data)。
- T3D 不会改写平衡文件。SFINCS 和 BEAMS3D 要求有效尺寸和场强与平衡一致。

| 参数 | 默认 | 类型、单位或可选值 | 含义与生效条件 |
|---|---|---|---|
| `enabled` | `false` | 布尔值 | 缩放总开关 `rescale.enabled`。设为 `true` 后才读取本组其他配置。 |
| `L_mult` | 1 | 推荐有限正实数，无量纲 | 线性尺度倍率；0 为历史输入，回退 1。体积随尺度的立方变化（适用的几何分支）。 |
| `L_def` | 空格（自动） | `"minor"`、`"major"` 或省略 | basic/VMEC 选择小/大半径为标度。VMEC 指定模式时须给对应的 a_minor 或 R_major；DESC、GEQDSK 走 a_minor 优先逻辑。 |
| `a_minor` | 0（未覆盖） | 正实数，m | 小半径标度，最终乘 L_mult；basic 若强制 minor 却为 0 回退 1 m。 |
| `R_major` | 0（未覆盖） | 正实数，m | 大半径标度，乘 L_mult；basic 走大半径而未给值时回退 4 m；VMEC 的 major 模式须给正值。 |
| `B_mult` | 1 | 推荐有限正实数，无量纲 | 磁场倍率；0 在常用几何分支回退 1。 |
| `B_def` | 空格（自动） | `"LCFS"`、`"volavgB"`、`"vmecB0"` 或省略 | basic/VMEC 的磁场规格。DESC、GEQDSK 主要使用 Ba 覆盖加倍率。 |
| `Ba` | 0（未覆盖） | 正实数，T | 边缘/参考磁场输入；VMEC 的 LCFS 模式可覆盖读入值，basic 默认 1 T。 |
| `volavgB` | 0（未覆盖） | 正实数，T | B_def=volavgB 时令体平均磁场达到给定标度；basic 将其作为 Ba。 |
| `vmecB0` | 0（未覆盖） | 正实数，T | B_def=vmecB0 时令轴上磁场达到给定标度；不是把 Btor 直接设为 B0。 |

<!-- 求解设置 | 组分 | 组分-species -->
<a id="species"></a>
### 组分与约束 `[[species]]`

每个组分对应一个数组表。组分所带的[辅助源](#source-aux)、[ReLU 参数](#flux-relu)和[规定通量](#flux-import)分别列在对应接口下。

| 参数 | 默认 | 类型、单位或可选值 | 含义与生效条件 |
|---|---|---|---|
| `type` | `"deuterium"` | 已知：`electron`、`hydrogen`、`deuterium`、`tritium`、`helium`、`boron`、`carbon`、`oxygen`、`neon`、`krypton`、`tungsten`，或带 mass 和 Z 的自定义离子名 | 不同组分名称必须唯一，须含电子和至少一个离子。 |
| `tag` | 内置 e、H、D、T、He、B、C、O、Ne、Kr、W 等，否则用 type | 字符串 | 日志、输出变量和文件导入缺省字段后缀。 |
| `mass` | 内置组分表 | 正有限实数，m_p | 质量乘质子质量；自定义离子显式提供。 |
| `Z` | 内置组分表 | 电子 −1、离子有限正数，e | 电荷数，参与准中性、碰撞与有效电荷。 |
| `adiabatic` | `false` | 布尔，至多一个物种 | 标记绝热响应并关闭该组分独立的密度和温度推进；仅固定状态不等于开启它。 |
| `bulk` | `false`（无标记则首个离子） | 布尔，至多一个且不能为电子 | 主离子选择。 |
| `use_as_reference` | 随 bulk（无显式选择则首个离子） | 布尔，至多一个 | 决定湍流/gyro-Bohm 归一化参考组分。 |
| `impurity` | 是否给定该组分的 Zeff 目标 | 布尔，至多一个离子 | 将该物种标为初始化杂质，参与准中性从属组分选择。 |
| `Zeff` | 未设 | 实数，满足 Z_eff,background < 目标 < Z_impurity | 初始化指定有效电荷并按电荷比例稀释其余离子；不同于 [physics].Zeff 的制动辐射系数设置。 |
| `qneut_species` | `false`（自动挑选从属根） | 布尔；至多一个，不可再给 density.equal_to | 此组分的密度由逐面准中性计算，而不是独立推进；当现有链接已恒等满足准中性时不必消去自由度。 |
| `density`、`temperature` | 空表 | 内联表 | 分别设置粒子密度和温度的初值/边界/演化自由度。 |

<!-- 求解设置 | 状态剖面 | 状态剖面-density-temperature -->
<a id="profiles"></a>
### 初值与边界 `density`、`temperature`

在各自的 `[[species]]` 中设置。密度单位为 10²⁰ m⁻³，温度单位为 keV。`import` 决定初值来源，`evolve` 决定启动后是否独立推进。

| 参数 | 默认 | 类型、单位或可选值 | 含义与生效条件 |
|---|---|---|---|
| `evolve` | `true` | 布尔 | 是否作为独立未知量。准中性、绝热或 equal_to 从属物种可移除此自由度。 |
| `equal_to` | 未设 | `"electron"` 或 `"0.5 * electron"`；系数有限且 > 0 | 全程保持与目标组分同类剖面的比例，不独立推进；拒绝循环。 |
| `init_to` | 未设 | 同 equal_to | 只在初始化按比例设置，之后按本组分 evolve 状态处理；同一剖面不可同时设 equal_to。 |
| `shape` | `"parabolic"` | `"parabolic"`、`"gaussian"`、`"exponential"`、`"manual"`、`"custom"` | 内置初始剖面表达；启用 import 时文件读入优先。 |
| `core` | 密度 4；温度 8 | 对应状态单位 | parabolic 默认核心幅值。 |
| `edge` | 未设（parabolic 回退：密度 0.5、温度 2） | 对应状态单位 | 外侧约束；读文件时若显式指定会覆盖最外径向点。指数及自定义分支具有各自的重标定逻辑。 |
| `sep` | 未设 | 对应状态单位 | parabolic 给非零 core 和 sep 时以 ρ=1 为参考边界；低于 lineavg/volavg 优先级。 |
| `lineavg` | 未设 | 对应状态单位 | parabolic/custom 目标算术节点平均，实现中为离散节点平均，不是合成诊断弦积分。 |
| `volavg` | 未设 | 对应状态单位 | parabolic/custom 目标体平均；parabolic 在没有有效 lineavg 时使用。 |
| `alpha` | 1 | 有限实数；平滑正剖面通常取正 | parabolic 的外幂 α。 |
| `alpha1` | 2 | 有限实数；平滑正剖面通常取正 | parabolic 的径向内幂；形状为 (1−x^alpha1)^alpha。 |
| `height` | 0 | 对应状态单位 | gaussian 峰值；须配合有效 integrated 或非零正幅值，保证初值正。 |
| `integrated` | 未设 | 状态单位 × m³ | gaussian 体积分归一化目标；非零时优先于 height。 |
| `width` | 0.1 | 正实数，ρ 的单位 | gaussian 标准差。 |
| `center` | 0 | 有限实数，ρ 的单位 | gaussian 中心。 |
| `coefs` | [0,0,0,0] | 数字数组，使用前四项；不足补 0 | exponential 的 c₀…c₃：c₀ exp(−c₁ρ²−c₂ρ⁴−c₃ρ⁶)；c₀ 用状态单位。 |
| `import` | `false` | 布尔 | 从共享 [import] 读初始状态；是否演化另由 evolve 决定。 |
| `key` | 未设 | 变量/列名字符串（单数） | 文件字段；ASCII/T3D 默认 n_<tag> 或 T_<tag>；JETTO 必须显式指定。 |
| `profstr` | 未设 | 两行数字字符串，以分号隔开半径和值；数值可逗号或空白分隔 | manual 用 PCHIP；横坐标是 ρ/ρ_edge，严格递增并覆盖节点，剖面值有限且正。 |
| `func` | 未设 | 含 `def init(rho): ...` 的多行 Python 字符串 | custom 参数；输入代码由本进程执行，仅使用可信 TOML；函数返回与网格长度匹配的值或标量。 |

<!-- 求解设置 | 边界与密度反馈 | 运行中反馈-time_dependence -->
<a id="feedback"></a>
### 边界与密度反馈

边界调整写在 `[time_dependence]`。按聚变增益调整加热的参数单列在[辅助加热反馈](#source-feedback)。

| 参数 | 默认 | 类型、单位或可选值 | 含义与生效条件 |
|---|---|---|---|
| `update_edge` | `false` | 布尔 | 允许按核心/边界比调高独立边界，保持组分链接和准中性约束；状态跳变重启 BDF 历史。 |
| `p_threshold_ratio` | 4 | 正有限实数，无量纲 | p_inner/p_edge 超过该值时允许增加 T_edge。 |
| `p_edge_multiplier` | 1.05 | 有限实数 ≥ 1，无量纲 | 尽管名称有 p，实际乘外侧温度，然后由 nT 重算 p。 |
| `T_edge_max` | 40 | 正有限实数，keV | 可调外侧温度上限。 |
| `n_threshold_ratio` | 4 | 正有限实数，无量纲 | n_inner/n_edge 超过该值时允许增加 n_edge。 |
| `n_edge_multiplier` | 1.05 | 有限实数 ≥ 1，无量纲 | 外侧密度调整倍数。 |
| `n_edge_max` | 40 | 正有限实数，10²⁰ m⁻³ | 可调外侧密度上限。 |

#### Sudo 密度控制 `[physics]`

| 参数 | 默认 | 类型、单位或可选值 | 含义与生效条件 |
|---|---|---|---|
| `scale_density_to` | 未设 | `"sudo_line"`、`"sudo_vol"` 或 `"正系数 * sudo_line"` 等 | 按 Sudo 密度极限重标定目标线平均/体平均；启用时不得与外部加热后端合用。 |

<!-- 数据与输出 | 共享文件 | 数据文件-import -->
<a id="files"></a>
### 共享数据文件 `[import]`

一次运行共用一张 `[import]` 表。初始剖面用 `key` 选择单个字段，体源和穿面通量用 `keys`。选中一帧后，文件读取器不会随输运时间自动换帧。

| 参数 | 默认 | 类型、单位或可选值 | 含义与生效条件 |
|---|---|---|---|
| `type` | 未设（不读） | `"columns"`（别名 `ascii/text/txt`）、`"trinity"`（`t3d`）、`"transp"`、`"jetto"` | 选择读取器。Import 通量仅接收 columns 或 trinity；TRANSP/JETTO 可提供状态/辅助源和支持的几何。 |
| `file` | 空字符串 | 路径 | ASCII 分列文本；T3D .log.npy/.nc/.bp；TRANSP ASCII U-file 的 *2d 文件；JETTO NetCDF。选择读取器后须给兼容文件。 |

<!-- 数据与输出 | ASCII |  -->
<a id="file-ascii"></a>
### ASCII 分列文本 `[import]`

`type = "columns"` 读取空白分列文本，`#` 开头的内容为注释。用 `columns` 指定列名，用 `divide_by` 进行单位换算。参见[导入体源](#source-ascii)和[导入穿面通量](#flux-ascii)。

| 参数 | 默认 | 类型、单位或可选值 | 含义与生效条件 |
|---|---|---|---|
| `columns` | [] | 字符串数组，名称唯一 | ASCII 逐列名称。状态/体源缺 rho 时会警告并假设均匀 [0,1]；通量必须给显式 rho。 |
| `divide_by` | []（各列视为 1） | 与 columns 等长的有限非零实数数组 | ASCII 各列先除以对应数，换算为所选剖面、体源或通量要求的单位。 |

<!-- 数据与输出 | T3D 快照 |  -->
<a id="file-t3d"></a>
### T3D 快照 `[import]`

`type = "trinity"` 或 `"t3d"`。读取器根据文件名后缀选择格式。使用[体源诊断](#source-t3d)与[通量诊断](#flux-t3d)时要分别核对单位和选帧。

| 参数 | 默认 | 类型、单位或可选值 | 含义与生效条件 |
|---|---|---|---|
| `frame` | −1 | 整数，Python 索引 | trinity 只选一帧；−1 为末帧，0 为首帧。通量要求所选帧诊断可用，坐标约定一致。 |

#### NetCDF4 `.nc`

`file = "state.nc"`。按 `grid`、`species`、`time` 和 `norms` 等分组读取。写出此格式需开启 `output_netcdf`。

#### NumPy `.npy`

`file = "state.log.npy"`。使用 Python pickle 恢复对象，只能加载可信来源的文件。若恢复 Miller 几何，还需同网格的 Miller 几何对象。

#### ADIOS2 `.bp`

`file = "state.bp"`。指定 BP 数据集路径，保留完整目录及其元数据。

<!-- 数据与输出 | TRANSP |  -->
<a id="file-transp"></a>
### TRANSP U-file `[import]`

`type = "transp"`。指定 ASCII `*2d` 文件，同目录需有匹配的 `*0d` 和 `*1d` 文件。此版本未实现 TRANSP NetCDF。可读取初始剖面和[辅助源](#source-transp)。

| 参数 | 默认 | 类型、单位或可选值 | 含义与生效条件 |
|---|---|---|---|
| `transp_time` | 0.0 | 时间戳数值，通常 s | TRANSP 的非零值选最接近时间片；建议显式指定非零时间，0 并不可靠地等同首帧。 |

<!-- 数据与输出 | JETTO |  -->
<a id="file-jetto"></a>
### JETTO NetCDF `[import]`

`type = "jetto"`。初始密度和温度要指定各自的变量名。也可[读取辅助源](#source-jetto)。

| 参数 | 默认 | 类型、单位或可选值 | 含义与生效条件 |
|---|---|---|---|
| `jetto_time` | 未设（末帧） | 有限时间戳数值，通常 s | JETTO 选最接近时刻；可使用 0。 |
| `jett0_time` | 未设 | 兼容别名 | 写的是数字 0；仅 jetto_time 未指定时生效。 |

<!-- 数据与输出 | 结果与检查点 | 结果与检查点-log -->
<a id="log"></a>
### 结果与检查点 `[log]`

`t3d case.in -l case.out` 可指定文本日志。`f_save` 决定快照和诊断输出的文件名。重启前先在 [IPO](io.html) 中核对时间帧与诊断有效性。

| 参数 | 默认 | 类型、单位或可选值 | 含义与生效条件 |
|---|---|---|---|
| `f_save` | 输入文件不带 .in 的路径 | 输出文件干路径字符串（非目录） | 为 .log.npy、.nc、.bp 分别生成文件名；历史值带已知后缀时先剥离，避免覆盖。 |
| `output_netcdf` | `false` | 布尔 | 按 NetCDF4 分组输出，适合跨语言读写、核对单位与诊断有效性。 |
| `output_adios2` | `true` | 布尔 | 输出 ADIOS2 BP；需要可用的 ADIOS2 环境。关闭仅改变输出格式。 |
| `n_write` | 1 | 整数 ≥ 1 | 每 N 个已接受时间步写检查点，停止后仍写末帧；不代表只保存 Newton 迭代后的时间点。 |

<a id="sources"></a>
## 源项

体源描述单位体积内的粒子产生率或加热功率。辅助源写入 `[[species]]`，内置物理开关写入 `[physics]`，外部沉积程序用 `[[source]]`。历史输入的 `[debug]` 仅在缺少 `[physics]` 时作为整表别名。

<!-- 辅助源 | 组分设置 | 辅助源-aux_particle_source-aux_power_source -->
<a id="source-aux"></a>
### 辅助粒子源与热源 `[[species]]`

`aux_particle_source` 控制加料，`aux_power_source` 控制加热。每个通道可独立选择高斯分布或文件输入，只进入对应的演化方程。

| 参数 | 默认 | 类型、单位或可选值 | 含义与生效条件 |
|---|---|---|---|
| `aux_particle_source`、`aux_power_source` | 空表 | 内联表 | 分别设置辅助加料和加热的体源。 |
| `density_source`、`pressure_source` | 未设 | 历史别名 | 与对应新键同现时旧表覆盖新表；建议只使用新键。 |

<!-- 辅助源 | 高斯分布 |  -->
<a id="source-gaussian"></a>
### 高斯源 `aux_particle_source`、`aux_power_source`

在目标组分内给出峰值或积分总量。`integrated` 按活动壳体积归一化，排除固定边界节点。下例向电子注入 0.2 MW，放在已有的电子 `[[species]]` 表内。

```toml
aux_power_source = { shape = "gaussian", integrated = 0.2, center = 0.0, width = 0.2 }
```

| 参数 | 默认 | 类型、单位或可选值 | 含义与生效条件 |
|---|---|---|---|
| `shape` | `"gaussian"` | 目前仅 `"gaussian"` | 不导入文件时的径向形状；代码求活动壳层平均。 |
| `height` | 0 | 有限实数；粒子 10²⁰ m⁻³ s⁻¹、热 MW m⁻³ | 规定体源峰值；integrated 未设才使用，允许有符号源或汇。 |
| `integrated` | 未设 | 有限实数；粒子 10²⁰ s⁻¹、热 MW | 以活动体积分为目标；显式 0 会覆盖 height 并给零源。分布太窄或大部分在域外会警告或拒绝。 |
| `width` | 0.1 | 正有限实数，ρ 的单位 | 非零高斯的标准差。 |
| `center` | 0 | 有限实数，ρ 的单位 | 非零高斯的中心。 |

<!-- 辅助源 | 加热反馈 |  -->
<a id="source-feedback"></a>
### 辅助加热反馈 `[time_dependence]`

每个接受步后，按聚变增益调整可控辅助热源的幅值，包括从文件初始化的辅助热源。外部程序的沉积功率计入总量，但不会被这个倍数缩放。

| 参数 | 默认 | 类型、单位或可选值 | 含义与生效条件 |
|---|---|---|---|
| `update_source` | `false` | 布尔 | 接受步后按 Q=P_fusion/P_aux 调整可控辅助热源幅值；外部后端沉积不随这个倍数乘；没有正的可控源时会跳过。不读取下一文件帧。 |
| `Q_threshold_low` | 2 | 非负有限实数，无量纲 | 低于阈值且仍有功率余量时增加辅助加热。 |
| `Q_threshold_high` | 10 | 有限实数 ≥ Q_threshold_low | 高于阈值时允许降低辅助加热，低高之间不调。 |
| `p_up_multiplier` | 1.01 | 有限实数 ≥ 1，无量纲 | 一次增加的幅值倍数。 |
| `p_down_multiplier` | 0.9 | 0 < 倍数 ≤ 1，无量纲 | 一次减少的幅值倍数。 |
| `p_aux_max_MW` | 100 | 有限实数 ≥ p_aux_min_MW，MW | 总辅助热功率上限；核算时包含外部沉积。 |
| `p_aux_min_MW` | 0.01 | 非负有限实数，MW | 总辅助热功率下限。 |

<!-- 内置物理 | 碰撞换热 | 内置物理-physics -->
<a id="source-collisions"></a>
### 组分间碰撞换热 `[physics]`

计算不同温度组分之间的库仑换热。若一个组分的温度固定，另一个组分仍可与之交换能量。径向新经典输运另见 [SFINCS](#flux-sfincs)。

| 参数 | 默认 | 类型、单位或可选值 | 含义与生效条件 |
|---|---|---|---|
| `collisions` | `true` | 布尔 | 启用物种间库仑能量交换；作用于 p 方程，不是径向新经典输运。 |

<!-- 内置物理 | α 加热 |  -->
<a id="source-alpha"></a>
### D–T 聚变与 α 加热 `[physics]`

由燃料密度和温度计算反应率，区分 α 粒子出生功率与局域沉积功率。无氘时该热源为零。

| 参数 | 默认 | 类型、单位或可选值 | 含义与生效条件 |
|---|---|---|---|
| `alpha_heating` | `true` | 布尔 | 启用 D–T α 沉积热源；出生与沉积分开诊断。 |
| `alpha_efficiency` | 1.0 | 实数 [0,1] | 出生 α 功率中进入模型局域能量源的份额。 |
| `f_tritium` | 0.5 | 实数 [0,1] | 没有单独氚剖面时，用现有氘密度按隐含 D/T 混合比例估算聚变。 |
| `f_helium` | 0 | 实数 [0,1] | 燃料稀释的现象学系数，使反应计算的 n_D 和 n_T 分别乘 (1−f_helium)；不是独立的氦粒子输运模型。 |

<!-- 内置物理 | 杂质辐射 |  -->
<a id="source-radiation"></a>
### 杂质辐射损失 `[physics]`

包含线辐射、复合辐射和轫致辐射。若同时开启单独的轫致辐射开关，优先使用此模型。

| 参数 | 默认 | 类型、单位或可选值 | 含义与生效条件 |
|---|---|---|---|
| `radiation` | `false` | 布尔 | 启用杂质辐射（线、复合、轫致）；与 bremsstrahlung 同为 true 时优先，不重复加上分离的轫致辐射项。 |

<!-- 内置物理 | 轫致辐射 |  -->
<a id="source-bremsstrahlung"></a>
### 轫致辐射 `[physics]`

只计算轫致辐射时，关闭 `radiation` 并打开 `bremsstrahlung`。电子能量损失取决于有效电荷剖面。

| 参数 | 默认 | 类型、单位或可选值 | 含义与生效条件 |
|---|---|---|---|
| `bremsstrahlung` | `false` | 布尔 | 单独启用基于 Z_eff 的轫致辐射。 |
| `bremstrahlung` | 继承 bremsstrahlung | 布尔，历史拼写 | 若存在会覆盖规范拼写；新文件不要使用。 |
| `Zeff` | 未设 → 由组分求 | 数值，或下列内联表 | 只规定该分支所用的有效电荷剖面；并非初始化杂质密度。仅在相关物理模型中使用。 |

<!-- 内置物理 | 有效电荷 | 轫致辐射使用的-physics-zeff -->
<a id="source-zeff"></a>
### 轫致辐射的有效电荷 `[physics].Zeff`

可直接设常量 `Zeff = 1.5`，也可在 `[physics.Zeff]` 中选择组分计算、文件导入或解析剖面。`[[species]]` 的 `Zeff` 另用于初始化杂质密度。

| 参数 | 默认 | 类型、单位或可选值 | 含义与生效条件 |
|---|---|---|---|
| `from_species` | 非空表为 false；空表/缺省为 true | 布尔 | 以 Σ Z_s² n_s / n_e 即时计算，优先于导入和预置形状。 |
| `import` | `false` | 布尔 | 从当前实现支持的 TRANSP U-file 读取 Z_eff；ASCII、T3D 或 JETTO 读者不提供该专用入口。 |
| `key` | 未设 | 变量名字符串 | TRANSP 默认依次用 ZEFFR / ZEFF。 |
| `shape` | `"parabolic"` | `"parabolic"`、`"gaussian"`、`"exponential"`、`"manual"` | 选择静态剖面，无 custom 模式。 |
| `core` | 0 | 实数；Z_eff 无量纲 | parabolic 核心幅值，应给物理合理的正值。 |
| `edge` | 0 | 实数；Z_eff 无量纲 | parabolic 外侧参数。 |
| `sep` | 0 | 实数；Z_eff 无量纲 | 非零时给 ρ=1 参考值，见 parabolic 分支。 |
| `volavg` | 未设 | 实数；Z_eff 无量纲 | parabolic 的指定体平均。 |
| `lineavg` | 未设 | 实数；Z_eff 无量纲 | parabolic 的指定算术节点平均，优先于 volavg。 |
| `alpha` | 1 | 有限实数 | parabolic 外幂，通常取正。 |
| `alpha1` | 2 | 有限实数 | parabolic 内幂，通常取正。 |
| `height` | 0 | 实数；Z_eff 无量纲 | gaussian 峰值。 |
| `integrated` | 未设 | 实数，体积积分单位 m³ | gaussian 非零时优先。 |
| `width` | 0.1 | 正有限实数，ρ 的单位 | gaussian 标准差。 |
| `center` | 0 | 实数，ρ 的单位 | gaussian 中心。 |
| `coefs` | [0,0,0,0] | 数字数组，使用前四项，不足补 0 | exponential 系数，公式同组分剖面。 |
| `profstr` | 未设 | 两行以分号隔开的数字字符串 | manual 的 ρ/ρ_edge 和正值数据，插值同组分。 |

<!-- 内置物理 | 湍流换热 |  -->
<a id="source-exchange"></a>
### 湍流能量交换 `[physics]`

使用通量模型提供的组分间能量交换项。该项进入局地能量方程，径向热通量另按磁面散度计入。

| 参数 | 默认 | 类型、单位或可选值 | 含义与生效条件 |
|---|---|---|---|
| `turbulent_exchange` | `false` | 布尔 | 将支持闭合提供的湍流物种能量交换加入压力源；不把径向热流本身变成交换源。 |

<!-- 文件导入 | 字段选择 |  -->
<a id="source-import"></a>
### 文件体源 `aux_particle_source`、`aux_power_source`

先设置[共享文件](#files)，再在目标组分的辅助源内设置 `import = true`。这会替代本通道的高斯源，仍可与独立物理源叠加。

| 参数 | 默认 | 类型、单位或可选值 | 含义与生效条件 |
|---|---|---|---|
| `import` | `false` | 布尔 | 使用共享 [import] 的体源列/场，替代高斯，不会关闭 collisions 等独立物理源；只进对应演化方程。 |
| `keys` | 未设 | 字符串或字符串数组，取决于文件格式 | ASCII、TRANSP、JETTO 可对多项求和；T3D 重启指定一个源诊断字段，读取后转换归一化，默认 Sn_aux_<tag> 或 Sp_aux_<tag>。 |

<!-- 文件导入 | ASCII |  -->
<a id="source-ascii"></a>
### ASCII 体源

在 [ASCII 文件设置](#file-ascii) 中声明 `rho` 和数据列。粒子源用 10²⁰ m⁻³ s⁻¹，热源用 MW m⁻³。多个列名的值相加，再对径向区间求平均。以下两列来自同一份加热数据文件。

```toml
[[species]]
type = "electron"
aux_power_source = { import = true, keys = ["P_ECRH", "P_aux"] }

[import]
type = "columns"
file = "heating.dat"
columns = ["rho", "P_ECRH", "P_aux"]
```

<!-- 文件导入 | T3D 快照 |  -->
<a id="source-t3d"></a>
### T3D 快照中的体源

[快照读取器](#file-t3d) 从 `.nc`、`.npy` 或 `.bp` 的指定 `frame` 读取一个源字段。`keys` 传入单个字符串，默认取 `Sn_aux_<tag>` 或 `Sp_aux_<tag>`。读取器先恢复旧单位，再按当前参考量归一化。网格改变时按径向壳层重叠映射。

```toml
[[species]]
type = "electron"
aux_power_source = { import = true, keys = "Sp_aux_e" }

[import]
type = "trinity"
file = "state.nc"
frame = 0
```

<!-- 文件导入 | TRANSP |  -->
<a id="source-transp"></a>
### TRANSP U-file 体源

用 [TRANSP 文件设置](#file-transp) 选取时刻。省略 `keys` 时，程序为电子和文件中第一种离子匹配可用通道。粒子项 `DNER` 和能量项 `DWER`、`DWIR` 在对应求和中取负。粒子源和功率密度分别按 m⁻³ s⁻¹、W m⁻³ 读入。

```toml
[[species]]
type = "electron"
aux_power_source = { import = true, keys = ["QECHE", "QOHM"] }

[import]
type = "transp"
file = "run2d.dat"
transp_time = 1.0
```

<!-- 文件导入 | JETTO |  -->
<a id="source-jetto"></a>
### JETTO NetCDF 体源

用 [JETTO 文件设置](#file-jetto) 选取时刻。`keys` 必须给出文件中实际存在的变量名，多个变量会相加。程序将 m⁻³ s⁻¹ 或 W m⁻³ 换算为内部单位。示例中的 `PDEP` 需按实际文件替换。

```toml
[[species]]
type = "electron"
aux_power_source = { import = true, keys = "PDEP" }

[import]
type = "jetto"
file = "jetto.nc"
jetto_time = 1.0
```

<!-- 外部程序 | BEAMS3D | beams3d-外部中性束源项 -->
<a id="source-beams3d"></a>
### BEAMS3D 中性束沉积 `[[source]]`

`source = "BEAMS3D"` 调用 `xbeams3d`。当前接口要求 `torflux` 和与 T3D 尺寸、磁场一致的 VMEC 格式平衡。程序将束线沉积相加，再插值到剖面节点。此接口已用合成数据检查，实际束注入工况仍需验证。

| 参数 | 默认 | 类型、单位或可选值 | 含义与生效条件 |
|---|---|---|---|
| `source` | 设置 [source] 时必填 | BEAMS3D（区分大小写） | 目前唯一注册的外部源；可用 [source] 单表或 [[source]] 数组。 |
| `label` | "BEAMS3D" | 唯一源项标签 | 输出分项名，多个束模型需不同标签；不能用 aux、alpha、rad、coll、heating。 |
| `particle_source` | false | 布尔值 | 是否加入热化后粒子源；启用时有功率的束同位素需匹配主离子（质量匹配容差 2%）。离子源与对应电荷权重的电子源同时构造。 |
| `power_source` | true | 布尔值 | 是否加入电子和主离子慢化能量沉积；与 particle_source 不得同时为 false。 |
| `beams3d_path` | 环境 BEAMS3D_PATH 或 "." | 含可执行 xbeams3d 的目录 | 显式 TOML 键优先。 |
| `beams3d_template` | 必填 | 含 &BEAMS3D_INPUT 的 Fortran namelist 路径 | 配置束能量、质量、功率、几何等本机参数；T3D 写入背景电子/离子温度（eV）、密度（m⁻³）、离子质量（kg）和 s=ρ²。 |
| `beams3d_outputs` | "beams3d" | 目录路径 | 输出根。每次运行和每次试算都用独立目录；从 beams3d_t3d.h5 读取径向网格、束粒子和电子/离子功率沉积。 |
| `beams3d_logfile` | "beams3d.log" | 文件名 | 每个真实作业的标准输出/错误日志。 |
| `run_command` | 省略 | 字符串（按 argv 解析） | 启动器前缀；省略时直接执行。 |
| `run_options` | "" | 字符串（按 argv 解析） | 追加到 -vmec t3d -collisions 的本机参数，不得用 -depo、-hitonly、-hit_only、-plasma。 |
| `implicit` | false | 布尔值 | true 时对独立 n,p 扰动重算沉积，形成外部源项 Jacobian；alpha=0 或无演化剖面时不执行扰动。 |
| `relative_step` | 0.001 | 有限实数 (0,1) | 隐式源项 Jacobian 的相对剖面扰动步长。 |

<a id="fluxes"></a>
## 通量

通量描述穿过径向界面的粒子率和热功率。每个 `[[model]]` 选择一个模型，组分专用参数仍写入对应的 `[[species]]`。可叠加的分量须采用兼容的热速度归一化，且不能重复计算同一贡献。

<!-- 公共设置 | 模型选择 | 通量模型-model-与外部源-source 模型选择与通用约定 -->
<a id="flux-model"></a>
### 模型选择 `[[model]]`

若省略模型表，程序默认尝试 GX。可用不同 `label` 区分各模型的诊断。GX 与 SFINCS 可配合使用，GS2-QL 和 GACODE NEO 使用另一种热速度约定。PowerBalance 必须单独使用。

| 参数 | 默认 | 类型、单位或可选值 | 含义与生效条件 |
|---|---|---|---|
| `model` | "GX" | 注册名或注明别名 | 选择通量模型。可写 [model] 或多个 [[model]]。没有该表时默认尝试 GX。多个通量模型通常叠加；PowerBalance 例外。 |
| `label` | 各模型表所示 | 非空字符串，不含 /；同一运行中各模型的输出标签唯一 | 用于分项通量输出，例如 Q_ReLU_MW_H。模型和独立源项各自有自己的标签空间。 |

<!-- 公共设置 | 梯度扰动 |  -->
<a id="flux-probes"></a>
### 梯度扰动 `[[species]]`

外部模型可通过扰动独立剖面的对数梯度估计通量导数。下列两个步长属于组分设置，GX 还提供自己的 `dkap_n` 和 `dkap_T`。

| 参数 | 默认 | 类型、单位或可选值 | 含义与生效条件 |
|---|---|---|---|
| `rel_step` | 0.5 | 非负有限实数 | 通量闭合的相对梯度探测步幅。 |
| `abs_step` | 0.5 | 非负有限实数 | 通量闭合的绝对梯度探测下限；有效探测步 max(rel_step×基准梯度绝对值, abs_step) 必须非零。 |

<!-- 内置模型 | ReLU | relu-闭合与规定通量绑定 relu-参数化通量 -->
<a id="flux-relu"></a>
### ReLU 参数化通量

`model = "ReLU"`。粒子通量的梯度响应取决于对数梯度与零通量梯度之差，并保留差值的符号。热通量的阈值作用于温度梯度。`D_neo` 单独叠加，关闭某一分支的 `slope` 仍可保留背景输运。

#### 模型设置 `[[model]]`

| 参数 | 默认 | 类型、单位或可选值 | 含义与生效条件 |
|---|---|---|---|
| `D_neo` | 0.0 | 有限实数；物理扩散应非负 | 经验背景项在粒子分支加 n κ_n D_neo，热分支加 p κ_p D_neo；不是自动 DKES/SFINCS 新经典系数。 |
| `power` | 1 | 有限实数 > 0 | 阈值后超额梯度的幂；可使用非整数，对反向梯度采用有符号幂。 |
| `noise` | 0 | 有限实数 [0,1] | 乘法噪声幅度；按物理步、组分、通量面、通道抽样。同一接受步的 Newton、扰动和重试共用该步抽样。 |
| `random_seed` | 10 | 非负整数 | 随机种子。 |
| `label` | "ReLU" | 输出标签 | 模型输出名称；模型名也接受 relu。 |

#### 组分设置 `[[species]]`

| 参数 | 默认 | 类型、单位或可选值 | 含义与生效条件 |
|---|---|---|---|
| `density_relu_flux`、`pressure_relu_flux` | 空表 | 内联表 | ReLU 的组分级粒子/热通量参数；后者虽名 pressure，阈值作用在温度梯度。 |

#### 粒子通量 `density_relu_flux`

| 参数 | 默认 | 类型、单位或可选值 | 含义与生效条件 |
|---|---|---|---|
| `density_relu_flux.critical_gradient` | 1.0 | 实数，无量纲 | 粒子通量零点 κc,0 的旧式名字；不是粒子 hard-ReLU 截止。 |
| `density_relu_flux.critical_gradient0` | 采用 critical_gradient | 实数，无量纲 | 覆盖粒子分支零点截距。 |
| `density_relu_flux.critical_gradient1` | 0.0 | 实数，无量纲 | 粒子零点沿 ρ 的线性变化系数。 |
| `density_relu_flux.slope` | 0.5 | 实数；非负为常见物理选择 | 粒子分支幅值；0 关闭该分支的梯度响应，保留 D_neo 项。 |
| `density_relu_flux.noise_frac` | 0.0 | 兼容键 | 当前读取但不用于 ReLU；使用模型级 noise。 |

#### 热通量 `pressure_relu_flux`

| 参数 | 默认 | 类型、单位或可选值 | 含义与生效条件 |
|---|---|---|---|
| `pressure_relu_flux.critical_gradient` | 2.0 | 非负阈值，无量纲 | 热分支温度对数梯度阈值截距的旧式名字。 |
| `pressure_relu_flux.critical_gradient0` | 采用 critical_gradient | 实数，无量纲 | 显式截距覆盖旧键；应与梯度系数一起保证所有活动面上的阈值非负。 |
| `pressure_relu_flux.critical_gradient1` | 0.0 | 实数，无量纲 | 热分支阈值沿 ρ 的线性变化系数；κc=κc,0+ρ κc,1。 |
| `pressure_relu_flux.slope` | 0.5 | 实数；非负为常见物理选择 | 热分支幅值；0 关闭该分支的梯度响应，保留 D_neo 项。 |
| `pressure_relu_flux.slope0` | 采用 slope | 兼容键 | 当前读取但未参与 ReLU 求值。 |
| `pressure_relu_flux.slope1` | 0.0 | 兼容键 | 当前读取但未实现组分斜率随半径变化。 |
| `pressure_relu_flux.noise_frac` | 0.0 | 兼容键 | 当前读取但不用于 ReLU；使用模型级 noise。 |

<!-- 内置模型 | ChangHinton | changhinton-解析新经典离子热通量 -->
<a id="flux-changhinton"></a>
### ChangHinton 新经典离子热通量

`model = "ChangHinton"`。在 Miller 几何下用解析模型估算第一种离子的热通量。

| 参数 | 默认 | 类型、单位或可选值 | 含义与生效条件 |
|---|---|---|---|
| `label` | "Chang-Hinton" | 输出标签 | 只支持 [geometry].geo_option = "miller"。用第一种离子及局域磁面参数估算热输运；无粒子通量。不另读扩散系数文件。 |

<!-- 内置模型 | RR | rr-rechester-rosenbluth-型电子热通量补项 -->
<a id="flux-rr"></a>
### RR 电子热通量

`model = "RR"`。Rechester–Rosenbluth 型补项只作用于电子能量方程。

| 参数 | 默认 | 类型、单位或可选值 | 含义与生效条件 |
|---|---|---|---|
| `alpha_rr` | 1.0 | 有限实数 ≥ 0 | 局部热通量系数；电子热通量与温度逆标长 κ_T,e 的三次方成正比，0 关闭该项；非零时需有限正的电子碰撞性。 |
| `label` | "RR" | 输出标签 | 模型输出名称，仅电子能量通道有此补项。 |

<!-- 内置模型 | PowerBalance | powerbalance-功率与粒子平衡通量 -->
<a id="flux-powerbalance"></a>
### PowerBalance 平衡通量

`model = "PowerBalance"`。先计算源项，再按活动壳层积分反推满足粒子和功率平衡的穿面通量。适合核对收支，不能用来独立预测剖面。

| 参数 | 默认 | 类型、单位或可选值 | 含义与生效条件 |
|---|---|---|---|
| `label` | "PowerBalance" | 输出标签 | 用源项在活动壳层中的积分反推穿面通量；是平衡诊断闭合而非独立预测输运，不能与其他通量模型或 turbulent_exchange 并用。 |

<!-- 文件导入 | Import 设置 | import-文件给定穿面通量 -->
<a id="flux-import"></a>
### Import 规定穿面通量

`model = "Import"` 读取固定的整磁面粒子率（10²⁰ s⁻¹）或热功率（MW），向外为正。文件数据需覆盖所有活动面，若含磁轴则轴上穿面量须为零。读取器在面上做线性插值，禁止外推。该项对剖面的导数为零。

| 参数 | 默认 | 类型、单位或可选值 | 含义与生效条件 |
|---|---|---|---|
| `label` | "Import" | 输出标签 | 模型每次运行只能注册一次；模型名也接受 import。配置 [import] 和相应组分的 particle_flux、heat_flux；必须至少启用一个活跃通道。 |

#### 组分设置 `[[species]]`

在需要导入的通道设置 `import = true`。只允许独立演化的通道。读入总通量后请勿再加上同一物理贡献。

| 参数 | 默认 | 类型、单位或可选值 | 含义与生效条件 |
|---|---|---|---|
| `particle_flux`、`heat_flux` | 空表 | 内联表 | 为 Import 模型绑定指定的穿面粒子率和热功率。 |
| `particle_flux.import`、`heat_flux.import` | `false` | 布尔；需启用 `[[model]] model="Import"` | 选择固定物理穿面率；粒子限独立 n 方程，热限独立 p 方程。 |
| `particle_flux.keys`、`heat_flux.keys` | `Gam_SI20_<tag>`、`Q_MW_<tag>` | ASCII 单个列名或不同列名数组；T3D 单个有量纲诊断名字 | ASCII 列相加；分别为 10²⁰ s⁻¹ 与 MW，正向外。不要把通量密度或 GB 通量当成穿面率，在所有活动面覆盖范围内按面插值，不外推。 |

<!-- 文件导入 | ASCII |  -->
<a id="flux-ascii"></a>
### ASCII 穿面通量

[ASCII 分列文本](#file-ascii) 必须显式提供 `rho` 列。径向坐标在 [0, 1] 内严格递增。`keys` 可以指定一个列名或一组不重复的列名，多个分量逐面相加。下面两列均用 MW。

```toml
[[model]]
model = "Import"

[[species]]
type = "hydrogen"
heat_flux = { import = true, keys = ["Q_neo", "Q_turb"] }

[import]
type = "columns"
file = "power.dat"
columns = ["rho", "Q_neo", "Q_turb"]
```

<!-- 文件导入 | T3D 快照 |  -->
<a id="flux-t3d"></a>
### T3D 快照中的穿面通量

[T3D 快照](#file-t3d) 只接受单个有量纲诊断名，默认取 `Gam_SI20_<tag>` 或 `Q_MW_<tag>`。不要读入 gyro-Bohm 归一化的 `pflux_*` 或 `qflux_*`。若原文件记录了 `t_diagnostics_valid`，所选帧必须为 1。旧运行的固定通道可能写成零，请先检查该通道是否参与演化。

```toml
[[model]]
model = "Import"

[[species]]
type = "hydrogen"
heat_flux = { import = true, keys = "Q_MW_H" }

[import]
type = "trinity"
file = "state.nc"
frame = 0
```

<!-- 外部程序 | GX | gx-陀螺动理学通量 -->
<a id="flux-gx"></a>
### GX 陀螺动理学通量

`model = "GX"`。按磁面和场线位置写出 GX TOML，读回 `.out.nc` 或 `.nc`。支持 VMEC、DESC、GEQDSK 和 Miller 几何。`GK_SYSTEM` 默认为 `local`，并支持 stellar、traverse、satori、perlmutter、polaris、summit。GPU 分配受 `CUDA_VISIBLE_DEVICES` 或 `nvidia-smi` 影响，Polaris 还需 `PBS_NODEFILE`。

| 参数 | 默认 | 类型、单位或可选值 | 含义与生效条件 |
|---|---|---|---|
| `gx_path` | 环境 GX_PATH，否则空目录前缀 | 含可执行 gx 的目录 | 显式 TOML 键优先。若未 dry_run，执行文件必须可执行。 |
| `gx_template` | "tests/regression/gx_template.in" | TOML 文件路径 | 物理及数值模板。保留分辨率、边界等模板设置；T3D 填入局域几何、组分和梯度，并追加诊断/重启项。 |
| `gx_outputs` | "gx/" | 目录路径 | 外部输出根；每个运行建隔离子目录，不复用旧运行的任意文件。 |
| `gx_logfile` | "gx.log" | 文件名 | 该后端日志，另有各次调用日志。 |
| `overwrite` | false | 布尔值 | 兼容旧输入。此提交读取但不用于放开跨运行输出复用。 |
| `gpus_per_gx` | 1 | 正整数 | 每个通量管使用的 GPU 数；Polaris 内置启动器上限为 4。 |
| `gx_max_concurrent` | 省略 | 正整数或省略 | 同一时间并行的 GX case 上限；本地/Polaris 还受分到的 GPU 组限制，自定义/其余集群启动器省略时为 1。 |
| `run_command` | 省略 | 字符串（按 argv 解析）或字符串数组 | 自定义启动命令前缀，如 "srun ..."；不交给 shell，不解释管道或重定向。 |
| `electromagnetic` | true | 布尔值 | 使用局域参考 β；false 写入很小的 5×10⁻⁴ 来近似静电极限。 |
| `zeta_center` | [0.0] | 有限标量或非空列表（弧度） | 仿星器通量管中心；多个位置用于场线平均或曲面插值。 |
| `theta_zeta_fluxes` | false | 布尔值 | 用有权重的周期 θ-ζ 曲面平均替代场线的算术平均；需多个不同位置并能覆盖曲面。 |
| `adiabatic_species` | 省略 | 已声明组分的 type 字符串或省略 | 指定由 GX 作为 Boltzmann 组分处理的粒子。species 中的 adiabatic 声明优先；参考组分必须为动力学组分，且至少有一个动力学组分。 |
| `collisionality_scaling_factor` | 1.0 | 有限实数（物理上非负） | 发送给 GX 的碰撞频率乘子。 |
| `qflux_scaling_factor` | 1.0 | 有限实数 | 返回 GX 热通量乘子，用于灵敏度测试。 |
| `tprim_shift` | 0.0 | 有限实数（无量纲） | 加到 GX 的温度逆标长 tprim 的常量偏移。 |
| `no_perturb_temperature` | [] | 组分 type 的字符串数组 | 这些独立温度不做 GX 有限差分扰动，例如某些 ETG 设置；不等于禁用 T3D 温度演化。 |
| `dkap_T` | 0.5 | 有限正实数（无量纲） | 计算 GX 温度梯度响应所用的绝对扰动下限。 |
| `dkap_n` | 0.5 | 有限正实数（无量纲） | 计算 GX 密度梯度响应所用的绝对扰动下限。 |
| `check_stalls` | false | 布尔值 | 监视子进程输出是否停止增长；资源排队时宜谨慎使用。 |
| `monitor_time` | 10 | 正实数（s，启用监视时） | 监视周期。 |
| `stall_abort_count` | 6 | 正整数（启用监视时） | 连续无增长检查达到此次数后中止。 |
| `build_ReLU` | false | 布尔值 | 使用 GX 结果估计各面代理模型，用于后续步；重试和几何变化可使代理失效。 |
| `nsteps_ReLU` | 1000 | 正整数（启用代理时） | 重新调用 GX 的物理步间隔，不是 Newton 迭代次数。 |
| `abort_on_nans` | true | 布尔值 | 检查最终汇总的粒子、热与交换通量是否全有限；关闭不会取消文件读取阶段的有限性检查。 |
| `no_restarts` | false | 布尔值 | true 禁用 GX 热启动。默认也只允许同几何且允许重启的同次运行数据，不等于从旧工作目录回放。 |
| `dry_run` | false | 布尔值 | 跳过 GX 可执行文件检查/启动，以产生 GX 输入。没有相应输出时不能完成有效的输运回算，不是无 GX 的求解模式。 |
| `chie_over_chii` | 0 | 有限实数（物理上非负） | 非零时以给定 χₑ/χᵢ 从离子热通量推定电子热通量；仅限绝热电子与一个动力学离子。 |
| `label` | "GX" | 输出标签 | 模型输出名称；模型名也接受 gx。 |

<!-- 外部程序 | GS2-QL | gs2-ql-线性陀螺动理学谱与准线性通量 -->
<a id="flux-gs2"></a>
### GS2-QL 准线性通量

`model = "GS2-QL"`。由 GEQDSK 或 Miller 提供几何，按 Fortran namelist 模板启动 GS2。读回 `.out.nc` 中的线性谱和几何诊断，谱积分至少需要两个不同的实际 `k_y`。

| 参数 | 默认 | 类型、单位或可选值 | 含义与生效条件 |
|---|---|---|---|
| `gs2_path` | 环境 GS2_PATH，否则空目录前缀 | 含 gs2 或 multigs2 的目录 | 显式 TOML 键优先；目标必须可执行。 |
| `mpiexec` | "mpirun" | mpirun、srun、multigs2、mpirun-multigs2 | 分别使用逐 case MPI/Slurm 启动或批量 multigs2；批量模式要求配套可执行程序。 |
| `gs2_template` | "tests/unit/gs2_template.in" | Fortran namelist 文件路径 | 线性 GS2 配置模板；T3D 写入几何、模态与组分并填必要输出开关。 |
| `gs2_outputs` | "gs2/" | 目录路径 | 外部作业输出根，每次 T3D 运行建独立子目录。输出 .out.nc 包括增长率、谱、通量响应等供准线性回算。 |
| `gs2_logfile` | "gs2.log" | 文件名 | 该后端日志。 |
| `overwrite` | false | 布尔值 | 传给 GS2 输入 namelist 写出函数的 force；重名 trial 仍拒绝，不表示允许重用旧结果。 |
| `cpus_per_gs2` | 1 | 正整数 | 每个 GS2 case 的 MPI 进程数；不超过 nproc。 |
| `nproc` | 1 | 满足 nproc ≥ cpus_per_gs2 的正整数 | 分配总进程数；并行 case 数为其与每 case 进程数比值的整数部分。 |
| `electromagnetic` | true | 布尔值 | 是否走电磁设置；false 关闭电磁势相关项。 |
| `gammaE` | 0 | 有限标量或长度 N_radial−1 的列表 | 各面归一化 E×B 剪切率；非零时气球角扫描必须覆盖计算所需区间。 |
| `bakdif_on_template` | false | 布尔值 | true 从原模板保留相关分布函数扩散设置；false 写入 fexpr=0.48、bakdif=0.05。 |
| `nky` | 2 | 整数 ≥ 2 | 默认 k_y 谱采样数；use_toroidal_n 时最终取 nn 的长度。 |
| `kymin` | 0.1 | 有限实数 | 归一化 k_y 扫描起点；谱积分需要至少两个不同的实际 k_y。 |
| `kymax` | 1.0 | 有限实数 | 归一化 k_y 扫描终点；建议大于起点。 |
| `theta0` | [] | 有限角度数组（弧度） | 非空则覆盖 ntheta0/th0min/th0max；多点数组必须从 0 严格递增。 |
| `ntheta0` | 1 | 正整数 | theta0 为空时使用的气球角采样数。 |
| `th0min` | 0 | 有限实数（弧度） | 气球角起点；多点要求从 0 开始。 |
| `th0max` | 0 | 有限实数（弧度） | 气球角终点；多点要求递增，并覆盖所需剪切积分区间。 |
| `use_toroidal_n` | false | 布尔值 | true 使用环向整数模数 nn 而非 k_y 均匀扫描。 |
| `nn` | 启用 use_toroidal_n 时必填 | 至少两项的环向模数列表 | 选定环向模，最终必须形成至少两个不同的实际 k_y。 |
| `label` | "GS2" | 输出标签 | 模型选择名为 GS2-QL 或 gs2-ql；热速度归一化为 √(2T/m)，不可与声明相反约定的模型混用。 |

<!-- 外部程序 | SFINCS | sfincs-局域新经典通量 -->
<a id="flux-sfincs"></a>
### SFINCS 局域新经典通量

`model = "SFINCS"` 逐面计算新经典粒子与能量通量。平衡固定时，电场和通量仍随当前剖面与梯度变化。参见[坐标转换与双极性检验](closures.html#sfincs)。

#### 平衡与输入

- 用 `torflux` 和实际尺寸、场强的 VMEC 格式平衡。DESC 初始输入也需要 `.nc`。建议[关闭缩放](#rescale)。
- 每次求值均写入 `rN = ρ = √s`、密度、温度及其对 ρ 的导数。位置与梯度坐标均为 3。模板中非零电场初猜用 `dPhiHatdrN = -aHat * Er` 表示。
- 使用 `RHSMode = 1`、`solveSystem = .true.` 与 `includePhi1 = .false.`。T3D 启用 Brent 双极求根，按参考质量设置 `Delta`，并设 `alpha = 1`、`nu_n = 0.00833`。

#### 运行与诊断

- 内置模板的 `&general` 使用 `Er_search_tolerance_f = 1e-12` 和 `NEr_ambipolarSolve = 32`。自定义模板保留自身求根设置。
- `GK_SYSTEM` 支持 local、perlmutter、stellar、polaris、summit。Polaris 需要 `PBS_NODEFILE`。自定义 `run_command` 应保留 PETSc 的 `-ksp_converged_reason` 输出。
- 检查每个试探电场的线性收敛记录，再按下表的容差核对原始电荷通量。固定组分的 T3D 面流率诊断可能为零。末帧须检查 `t_diagnostics_valid`。

#### T3D 模型参数 `[[model]]`

| 参数 | 默认 | 类型、单位或可选值 | 含义与生效条件 |
|---|---|---|---|
| `sfincs_path` | 工作目录 | 含 sfincs 的目录 | 非空环境 SFINCS_PATH 优先于此键。 |
| `sfincs_template` | "tests/regression/sfincs_template.namelist" | Fortran namelist 路径 | T3D 填好 VMEC 几何文件、组分、rho、密度/温度导数；支持 VMEC 或以 VMEC 格式导出的 DESC，要求 torflux。 |
| `sfincs_outputs` | "sfincs/" | 目录路径 | 作业输出根；每次 T3D 运行建隔离目录，按试次/面生成 input.namelist 和 sfincsOutput.h5。 |
| `sfincs_current_atol` | `1e-14` | 非负有限实数，无量纲 | 原始净电荷通量的绝对容差，控制接近零通量时的误差下限。 |
| `sfincs_current_rtol` | `1e-3` | 非负有限实数，无量纲 | 相对容差乘各组分电荷通量绝对值的最大值，再加绝对容差。该上限与求根残差容限取较小值。 |
| `sfincs_logfile` | "sfincs.log" | 文件名 | 该后端日志。 |
| `overwrite` | false | 布尔值 | 兼容旧输入。该提交读取但不用于跨运行复用。 |
| `run_command` | 省略 | 字符串（按 argv 解析）或字符串数组 | 自定义运行命令前缀；应按实际任务数分配资源。 |
| `cpus_per_sfincs` | 1 | 正整数 | 每 MPI 进程的线程数；通过 OMP_NUM_THREADS 传递。 |
| `mpis_per_sfincs` | 1 | 正整数 | 每个磁面 case 的 MPI 进程数。 |
| `cpus_total` | 可见 CPU 数（优先进程 affinity） | 正整数；至少覆盖一个 case | 最大并发 case 按 cpus_total / (cpus_per_sfincs × mpis_per_sfincs) 向下取整；Polaris 另受实分节点约束。 |
| `label` | "SFINCS" | 输出标签 | 模型选择名也接受 sfincs；SFINCS 输出换算后按 T3D √(T/m) 约定，可与 GX 相加。 |

#### 分辨率与稳态复检 `[[model]]`

在同一 SFINCS 模型表内启用[自动复检](closures.html#sfincs-convergence)。关闭 `evolve_equilibrium` 并保持平衡文件不变。在 `[time]` 中设置正的 `rms_converged`，为验证步预留步数和时间。联用 GX 且需要自动复检或导数复用时，关闭 GX 的 `build_ReLU`。下列容差用于比较两种精度下的解，单次求解仍须独立通过双极性检验。

```toml
[[model]]
model = "SFINCS"
sfincs_convergence = true
sfincs_check_interval = 10
```

| 参数 | 默认 | 类型、单位或可选值 | 含义与生效条件 |
|---|---|---|---|
| `sfincs_convergence` | `false` | 布尔 | 演化起点与稳态候选逐面完整检查，期间轮换抽查。最终需额外接受一步并复核稳态。 |
| `sfincs_check_interval` | 10 | 正整数 | 每隔指定数量的已接受时间步，在一个磁面联合加密。Newton 迭代与拒绝步不计。 |
| `sfincs_max_refinements` | 2 | 非负整数 | 每面在本次演化中允许提升工作精度的总次数。0 表示只检查，失败即报错。 |
| `sfincs_refinement_factor` | 1.25 | 大于 1 的有限实数 | 网格数乘此倍数后向上取整，两个角向网格向上取奇数。 |
| `sfincs_flux_rtol` | 0.02 | 非负有限实数 | 逐组分检查粒子通量、热通量时共用的相对容差。 |
| `sfincs_particle_atol` | `1e-12` | 非负有限实数，无量纲 | SFINCS 原始 `particleFlux_vm_rN` 的绝对容差。 |
| `sfincs_heat_atol` | `1e-12` | 非负有限实数，无量纲 | SFINCS 原始 `heatFlux_vm_rN` 的绝对容差。 |
| `sfincs_er_rtol` | 0.02 | 非负有限实数 | 双极电场的相对容差。 |
| `sfincs_er_atol` | `1e-3` | 非负有限实数，kV/m | 双极电场的绝对容差，也限定近零电场允许异号的范围。 |

#### 减少重复计算 `[[model]]`

以下开关可独立使用，详见[复用条件](closures.html#sfincs-reuse)。显式推进 `[time].alpha = 0` 自动跳过 SFINCS 梯度扰动。

| 参数 | 默认 | 类型、单位或可选值 | 含义与生效条件 |
|---|---|---|---|
| `sfincs_warm_start` | `false` | 布尔 | 基础计算沿用同一磁面上一接受步的基础电场初猜。扰动计算使用当前基础解的电场。 |
| `sfincs_cache` | `false` | 布尔 | 在一次运行内复用完全相同输入的结果，须保留原始作业日志和 HDF5。 |
| `sfincs_reuse_jacobian` | `false` | 布尔 | 同一时间步内按条件复用局部通量对梯度的导数。接受前用候选态复核隐式离散残差。 |

<!-- 外部程序 | KNOSOS | knosos-仿星器新经典通量 -->
<a id="flux-knosos"></a>
### KNOSOS 仿星器新经典通量

`model = "KNOSOS"`。先调用 `booz_xform` 将 VMEC 平衡转为 `boozmn.nc`。接口传递电子密度、主离子温度、电子温度和相应对数梯度。其他离子按痕量处理。内置启动支持 local（默认）、perlmutter、stellar 和 summit，其他环境需显式设置 `run_command`。

| 参数 | 默认 | 类型、单位或可选值 | 含义与生效条件 |
|---|---|---|---|
| `knosos_path` | 工作目录 | 含 knosos.x 的目录 | 非空环境 KNOSOS_PATH 优先于此键。 |
| `knosos_outputs` | "knosos/" | 目录路径 | 作业输出根。T3D 生成 input.model、input.species、input.surfaces、input.parameters 和 profiles_trin.txt，读每个面的 knosos_for_predictive.txt.NN。 |
| `knosos_logfile` | "knosos.log" | 文件名 | 该后端日志。 |
| `adiabatic_electrons` | false | 布尔值 | true 在输入中用绝热电子设定。不可与 T3D 独立电子输运状态混淆。 |
| `overwrite` | false | 布尔值 | 兼容旧输入。该提交读取但不用于跨运行复用。 |
| `run_command` | 省略 | 字符串（按 argv 解析）或字符串数组 | 自定义命令前缀。默认一个计算需 N_radial−1 个 CPU 任务。 |
| `cpus_total` | 本地可见 CPU 数；已知集群默认 N_radial−1 | 正整数且 ≥ N_radial−1 | 按 CPU 容量限定并发的 KNOSOS case 数。 |
| `DIRDB` | 省略 | 路径字符串 | 可选数据库路径，写入 input.surfaces；语义由 KNOSOS 决定。 |
| `DIRS` | 省略 | KNOSOS namelist 可解析的值（原样行文本） | 传给 input.surfaces 的后端选项；范围以所用 KNOSOS 版本为准。 |
| `SDKES` | 省略 | KNOSOS namelist 可解析的值（原样行文本） | 传给 input.surfaces 的 DKES 相关后端选项；范围以所用 KNOSOS 版本为准。 |
| `label` | "KNOSOS" | 输出标签 | 模型选择名也接受 knosos。需 booz_xform 和可预处理的 VMEC 格式几何；内部 KNOSOS 面坐标为 s=ρ²。 |

<!-- 外部程序 | NEO | neo-gacode-轴对称新经典通量 -->
<a id="flux-neo"></a>
### NEO 轴对称新经典通量

`model = "NEO"` 调用 GACODE NEO，使用 Miller 类局地几何，读写 `input.neo` 和 `out.neo.transport`。STELLOPT 的 `xneo` 计算有效波纹度，不属于这个接口。

| 参数 | 默认 | 类型、单位或可选值 | 含义与生效条件 |
|---|---|---|---|
| `neo_template` | 必填 | KEY=VALUE 文本路径 | 需 N_RADIAL=1、PROFILE_MODEL=1、SILENT_FLAG=0（可由接口补入）；SIM_MODEL 若显式指定为 1 或 2。使用 Miller 类几何的局域参数。 |
| `neo_outputs` | "neo" | 目录路径 | 作业输出根。每个磁面/扰动生成 input.neo，读 out.neo.transport。 |
| `qmax` | 0 | 有限实数；≤0 关闭 | 正值仅裁剪最内传输面热通量的绝对值（模型归一化）；保留方向。 |
| `mpiexec` | "mpirun" | mpirun、srun、local、none、空串 | NEO 每个 case 一个 MPI rank；local/none/空串不加启动前缀。 |
| `cpus_per_task` | 1 | 正整数 | 每 case 的 CPU 数，也是 OMP_NUM_THREADS。 |
| `nproc` | 可见 CPU 数 | 正整数且 ≥ cpus_per_task | 总 CPU 预算。 |
| `mem_per_cpu` | 5 | 正数（GB/CPU） | 仅 srun 时传入 --mem-per-cpu。 |
| `label` | "NEO" | 输出标签 | 模型选择名也接受 neo。GACODE_ROOT 必须指向包含 neo/bin/neo_parse.py 与 neo/src/neo 的安装；接口声明 √(2T/m) 约定。 |
