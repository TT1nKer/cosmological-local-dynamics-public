# 为什么重建的引力与模拟里的速度差了 149 km/s？

在 FIRE-2 的 Thelma–Louise 模拟中，第 84 条矮星系轨道的投影视线速度改变了 **265.50 km/s**。把周围粒子的引力在 23 个时刻求和，再沿同一段轨道积分，得到 **414.37 km/s**。这里比较的是一条已知模拟轨道，两者都有明确的符号、投影轴、时间窗口和参考星系。真实杜鹃座的受力历史仍是另一个问题。[原始粒子力与误差](tucana_particle_sources.md) · [FIRE-2 官方数据说明](https://astrosims.flatironinstitute.org/fire)

## 同一颗恒星在相邻时刻给出了独立的速度记录

我们从公开快照取出当时被分配给这颗矮星系的每一颗恒星。用粒子编号、子编号和代际编号识别同一颗星。每一段只使用两个端点都属于这颗矮星系的共同成员，分别计算其速度变化，再求平均，避免成员更替在两批恒星之间制造表观加速度。恒星速度换算成物理特有速度，并加上相对主星系的哈勃项，与原星表的定义一致。[预先登记的检验](https://github.com/TT1nKer/cosmological-local-dynamics-public/commit/cb7f0f6) · [恒星输入文件](../results/tucana_followup/ThelmaLouise/stellar_tracer_series.zip)

| 相同约 110 亿年内的量 | km/s |
|---|---:|
| 暗晕星表记录的相对速度改变 | 265.50 |
| 同一批成员恒星逐段追踪后累加 | 275.63 |
| 原粒子引力重建 | 414.37 |
| 引力重建减去恒星追踪 | 138.74 |

23 个时刻共涉及 **542** 颗不同恒星，22 段全部有足够成员，每段可配对 **153 至 475** 颗。恒星追踪比暗晕星表多 **10.13 km/s**。保持同一颗星在所有时刻的重抽权重一致，4,000 次加权重抽给出 7.56 至 12.80 km/s 的中心 95% 区间。这个区间只反映有限成员的敏感性。用 $a\,v_{\rm pec}$ 再做一次端点检查，恒星比暗晕多 2.67 km/s。两条事先写下的预测均通过，分别是至少 18 段可配对、总运动差小于 40 km/s。22 段共享一条轨道，成员集合可以随星系形成与剥离而改变。[逐段人数、运动和抽样区间](../results/tucana_followup/thelma_stellar_tracers.json)

对主星系也做了独立检查。将 FIRE 的恒星中心与两个暗晕按位置一一匹配，逐时刻核对。所追的主星系在全部检查点上与恒星中心相差不超过 0.49 kpc。将参考速度改成恒星中心，差额从 148.87 变成 **151.63 km/s**。因此本文实际检验的两种中心选择和矮星系成员运动都只改变了差额的一小部分。[两套中心、逐时刻的相对速度](../results/tucana_followup/thelma_closure_bands.json)

## 差额不只出现在最早的一个时刻

| 回看时间 | 重建的引力冲量 | 暗晕速度改变 | 差额及一个粒子抽样标准误 |
|---|---:|---:|---:|
| 0 至 40 亿年 | 87.23 | 68.04 | +19.20 ± 14.83 |
| 40 至 80 亿年 | 137.90 | 82.82 | +55.08 ± 17.19 |
| 80 至约 110 亿年 | 189.23 | 114.64 | +74.59 ± 39.55 |

最早一段比全差额的一半仅多 **0.15 ± 22.62 km/s**。三个时间段共享边界快照，误差用完整协方差传播。预测在点估计上越过了预定门槛，余量远小于抽样误差。同时，中间一段已积累约 55 km/s 的差额。[时间分段与协方差](../results/tucana_followup/thelma_closure_bands.json)

## 引力势为什么没能直接定案

GIZMO 为高分辨率暗物质粒子存储了一个由完整模拟计算的引力势。我们读取了之前抽到的 **753,664** 行，并把相同磁盘块中的 **32,727,548** 行全部扫描了一遍，留下距离任一中心 450 kpc 内的 **5,456,587** 行。这些是跨时刻的行数。每个文件都核对了原行的三维坐标和一个用 HDF5 独立读取的势值。原始势按官方 GizmoAnalysis 1.1 的读取方式除以尺度因子。局部拟合吸收任意势零点。[FIRE 公开说明](https://arxiv.org/pdf/2202.06969) · [官方读取程序](https://pypi.org/project/gizmo-analysis/1.1/) · [提取清单与校验和](../results/tucana_followup/ThelmaLouise/potential_sampling.json)

一个方向上的势值变低，可能只是更靠近星系中心。要从中辨认外部引力的方向，先拟合球对称的径向势，再从三维线性项估算梯度，同时容许四极项。我们要求壳层内至少 32 行，坐标轴划出的八个方向区域都有数据，归一化设计矩阵条件数不超过 1,000。按八个区域等权，区内按抽样概率加权，并试了三个壳层尺度。已知输入的合成势检验覆盖常数、球形势、均匀外力、四极项以及附加内部偶极项，恢复的投影加速度绝对误差均小于 $2\times10^{-13}$ km/s/Gyr。[估计器与合成检验](../scripts/check_thelma_potential.py)

加密到完整磁盘块后，标准壳层里，主星系每个时刻有 9,188 至 149,487 行，却只有 **3/23** 个时刻覆盖八个方向。矮星系有 **20/23** 个时刻在标准壳层连一行也没有，另外三个时刻同样缺少方向。三种壳层下，两端同时合格的时刻都为零。局部空间相邻的粒子大量集中在相同磁盘块中，读取原块内的更多行可以大幅增加粒子数，却无法补上缺失的空间方向。没有把缺失的引力填成零，也没有从不连通的孤立时刻推算整条轨道的冲量。[每个快照的八方向计数与覆盖](../results/tucana_followup/thelma_potential.json)

独立势场检验没有确定差额来自哪类物质。原粒子抽样仍给出一个有定义的力估计。其空间取样、有限体积及中心内部加速度的处理，仍会影响绝对归因。恒星追踪能确定的是，先前速度记录的量级通过了独立检验。公开归档的小型恒星文件足以在离线环境重算这项结果。[离线分析代码](../scripts/check_thelma_stellar_tracers.py)

~~~sh
PYTHONPATH=src python3 scripts/check_thelma_stellar_tracers.py
PYTHONPATH=src python3 scripts/fetch_thelma_potential.py /tmp/fire-tucana-ThelmaLouise
PYTHONPATH=src python3 scripts/check_thelma_closure.py /tmp/fire-tucana-ThelmaLouise
PYTHONPATH=src python3 scripts/check_thelma_potential.py /tmp/fire-tucana-ThelmaLouise
PYTHONPATH=src python3 scripts/fetch_thelma_stellar_tracers.py /tmp/fire-tucana-ThelmaLouise
~~~

重做大文件提取时，先依照先前的粒子研究生成该目录的 23 个时刻、八个文件分块及星表缓存。下载步骤使用 h5py 和 requests。FIRE-2 数据由 Wetzel 等公开，Thelma–Louise 由 Garrison-Kimmel 等介绍，模拟使用 Hopkins 等开发的 GIZMO 和 FIRE-2 模型。本文的派生量与抽样限制由本研究负责。[原缓存生成步骤](tucana_particle_sources.md#reproduction) · [数据来源、许可及各模拟引用](https://astrosims.flatironinstitute.org/fire)
