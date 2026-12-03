# Lake Mendota 最终出图

在本目录打开 MATLAB R2020b，按顺序运行以下入口。密度估计使用 Statistics and Machine Learning Toolbox。Fig. 4 使用 Signal Processing Toolbox。

| 图件 | MATLAB 入口 |
| --- | --- |
| Fig. 1 观测序列 | data |
| Fig. 2 漂移、扩散方差、密度 | D1D2_levy |
| Fig. 3 转移密度和 CK 对照 | transition |
| Fig. 4 退出统计（六面板） | survival |
| Fig. 5 停留时间分箱概率 | Fig5 |
| Fig. 6 带宽敏感性 | Fig6 |

Fig. 2 使用全体有效状态—增量对作核权重分母，分子只纳入绝对值小于 1.5 的增量。Fig. 3–5 读取 Fig. 2 导出的系数。Fig. 6 用同一估计式逐档重拟合，0.8 h_S 对应 Fig. 2。Fig. 5 概率版的 C、D 显示 100 分钟箱内的概率，纵轴为 Residence time probability。

figures_out 存放 PNG 和 EPS 图片，CSV 和 MAT 输出存放在 data。手稿文件独立于本目录。

Fig. 3A 对每个展示的条件分箱做 6000 次匹配起点重复。Fig. 3B 使用 6000 条长轨道。Fig. 3D 的 CK 检验取 B 的第一条轨道。Fig. 5 的概率版由 Fig5.m 直接输出为 Fig5_probability.png 和 Fig5_probability.eps。

单独保留 levy_params.m 和 stblrnd.m。可在 MATLAB 执行 [alpha,beta,sigma] = levy_params() 查看 BGA 数据的 Lévy 参数。采样函数放在调用它的文件内。

Fig. 5 和 Fig. 6 的统计 CSV 写入 data/statistics，可用于查阅绘图数值和诊断。

先运行 data 生成 4 分钟截断序列。直接运行 levy_params 会打印 alpha、beta、sigma、k_alpha 和有效增量对数。Fig2 和 Fig6 由同一函数估计参数。
