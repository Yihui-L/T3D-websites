# ReLU 电子与离子双温度输运

[在线算例](https://yihui-l.github.io/T3D-websites/W7X-ReLU-TeTi/)

在 W7-X 尺度的解析几何（`basic`，ρ = r/a）上，用 200 kW 高斯电子体热源驱动输运。电子和氢离子的密度固定，两个温度同时演化，两种组分的径向热功率都由 ReLU 闭合给出。主算例从相同的电子和离子温度剖面起步，到 1 s 时最内侧节点温度分别为 1.03648、0.95321 keV。此时电子通过碰撞向氢离子传递 93.397 kW，电子和离子分别向外输运 106.603、93.397 kW。

| 设置 | 输入文件 | 接受态数据（含初值） |
| --- | --- | --- |
| 主算例，9 个剖面节点，最大步长 5 ms | [ecrh_two_temperature.in](ecrh_two_temperature.in) | [main-accepted.nc](data/main-accepted.nc)，206 个状态 |
| 仅关闭碰撞，其他设置与主算例相同 | [no-collisions.in](no-collisions.in) | [no-collisions-accepted.nc](data/no-collisions-accepted.nc)，207 个状态 |
| 17 个剖面节点，最大步长 2.5 ms | [refined.in](refined.in) | [refined-accepted.nc](data/refined-accepted.nc)，414 个状态 |

## 运行与输出

新版 T3D-lyh 默认关闭 `[rescale]`。复现解析几何时，请使用已显式设置 `enabled = true` 的[主算例](current/ecrh_two_temperature.in)、[关闭碰撞对照](current/no-collisions.in)和[加密对照](current/refined.in)。原始输入和历史结果保留在原路径。

三组运行使用 T3D-lyh 修订 `d5ac1fe128b7ab0c841b213890e7e9d8b56920f3`。在已安装该版本的环境和独立的运行目录执行：

```sh
t3d ecrh_two_temperature.in -l ecrh_two_temperature.out
```

解析几何、初始剖面、电子热源和通量闭合均在输入文件中定义。另两组运行分别使用表中对应输入。三组原始输入都输出原生 NetCDF。

三个 `*-accepted.nc` 是从各自原始 NetCDF 提取的分析文件。选取 `time/t_iter_idx == 0`，在相同步号保留最后一条并检查 `time/t_diagnostics_valid == 1`。其中 `time_s` 是秒数，`step` 是接受步号。每个文件的全局属性记录对应原始输出和输入的 SHA-256。

| 物理量 | 变量 | 网格 / 单位 |
| --- | --- | --- |
| 密度、温度 | `n_e`, `n_H`, `T_e`, `T_H` | 剖面节点 `rho`；10²⁰ m⁻³、keV |
| 穿面热功率 | `Q_MW_e`, `Q_MW_H` | 界面 `rho_face`；向外为正，MW |
| 辅助、碰撞与总热源 | `S_aux_*`, `S_coll_*`, `S_tot_*` | 剖面节点；MW/m³ |
| 辅助、碰撞与总加热功率 | `P_aux_*`, `P_coll_*`, `P_tot_*` | 活动壳体积积分；MW |
| 热储能 | `W_MJ_e`, `W_MJ_H` | 活动壳体积积分；MJ |

`shell_volume_m3` 按外流面排列，不含固定边界节点。[功率时序 CSV](data/power_history.csv) 汇集三组独立运行（`main`、`no_collisions`、`refined`）。`dWdt_MW` 采用该步的时间离散阶数；初值没有到达步，对应储能变化率和残差记为 `nan`。[摘要 JSON](data/summary.json) 中的积分功率、`Q_out`、`dW` 和 `residual` 单位为 MW；以 `_W` 结尾的量以 W 计。

## 图与比较

- [两个组分的径向剖面 PNG](figures/ecrh_profiles_by_species.png) · [PDF](figures/ecrh_profiles_by_species.pdf)
- [温度与功率演化 PNG](figures/ecrh_two_temperature.png) · [PDF](figures/ecrh_two_temperature.pdf)

无碰撞对照检验组分间功率交换。加密对照同时改变径向与时间分辨率。两者均服务于该解析算例的数值检验；固定 W7-X VMEC 平衡的离子热输运回归见[另一算例](https://yihui-l.github.io/T3D-websites/W7X-ReLU-lyh/)。
