# T3D 径向输运手册与算例

[进入 T3D 手册与算例](https://yihui-l.github.io/T3D-websites/)

| 栏目 | 内容 |
| --- | --- |
| [使用手册](https://yihui-l.github.io/T3D-websites/Source-Code/) | 从输入平衡、几何和体源项出发，理解磁面平均守恒方程、通量闭合、径向离散、时间推进。通过 [IPO](https://yihui-l.github.io/T3D-websites/Source-Code/io.html) 查阅文件、重启和诊断。 |
| [输入参数索引](https://yihui-l.github.io/T3D-websites/Source-Code/parameters.html) | 分别查阅 [T3D 框架](https://yihui-l.github.io/T3D-websites/Source-Code/parameters.html#framework)、[源项](https://yihui-l.github.io/T3D-websites/Source-Code/parameters.html#sources)和[通量](https://yihui-l.github.io/T3D-websites/Source-Code/parameters.html#fluxes)。每个内置模型、文件导入方式和外部程序都有独立说明。 |
| [T3D-lyh 改动记录](https://yihui-l.github.io/T3D-websites/Source-Code/changes.html) | 按七次修订和计算环节查阅 51 项改动，追溯它们对守恒、求解和诊断的影响。 |
| [W7-X ReLU 离子热输运](https://yihui-l.github.io/T3D-websites/W7X-ReLU-lyh/) | 固定 VMEC 平衡、电子温度和密度，只推进氢温。两版均完成 8 个接受步，在 0.374056 s 比较温度剖面与离散功率收支。 |
| [ReLU 电子与离子双温度输运](https://yihui-l.github.io/T3D-websites/W7X-ReLU-TeTi/) | 在 W7-X 尺度的解析几何中施加 200 kW 电子加热。主算例推进至 1 s，另附关闭碰撞及加密网格与时间步的对照。 |

T3D-lyh 默认使用 VMEC 或 DESC 平衡给出的尺寸与场强。旧输入中需要保留的覆盖值须在 `[rescale]` 中设置 `enabled = true`。可查阅[缩放开关](https://yihui-l.github.io/T3D-websites/Source-Code/parameters.html#rescale)、[SFINCS 通量验收](https://yihui-l.github.io/T3D-websites/Source-Code/closures.html#sfincs)和[双温度算例的新版输入](https://yihui-l.github.io/T3D-websites/W7X-ReLU-TeTi/#data)。

在固定平衡上耦合 SFINCS 时，可在模型表设置 `sfincs_convergence = true`，由 T3D 完成[分辨率检查和验证步](https://yihui-l.github.io/T3D-websites/Source-Code/closures.html#sfincs-convergence)。开启后，交接末态前需确认程序成功退出，并核对[诊断与稳态标志](https://yihui-l.github.io/T3D-websites/Source-Code/io.html#sfincs-log)。[电场初猜、缓存与导数复用](https://yihui-l.github.io/T3D-websites/Source-Code/closures.html#sfincs-reuse)均可独立启用。

两例均提供输入、接受态 NetCDF、功率数据和剖面图。第一例的功率残差检验离散能量守恒，终点仍有储能变化。第二例采用规定的高斯电子热源。两例的结果都用于数值对照。

`main` 分支的 [Source-Code/](Source-Code/) 保存手册、网站共用资源和 [T3D-lyh 源码副本](https://github.com/Yihui-L/T3D-websites/tree/main/Source-Code/T3D-lyh)。[版本记录](Source-Code/SOURCE_VERSION.md) 说明副本的来源与核对方式。算例资料分别在 [W7X-ReLU-lyh/](W7X-ReLU-lyh/) 和 [W7X-ReLU-TeTi/](W7X-ReLU-TeTi/)。

`gh-pages` 与 `main` 同步整套文件，GitHub Pages 从 `gh-pages` 根目录静态发布。完整检出本仓库后，在仓库根目录运行 `python3 -m http.server 8765 --bind 127.0.0.1`，打开[本机首页](http://127.0.0.1:8765/)。
