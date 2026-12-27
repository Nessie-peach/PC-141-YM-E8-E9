# PC-141 · YM-E9 与 YM-E8　从周期读数确定基态配对

**本机研究稿。** 对正的转移算子，固定插入和时间切口，只增减空白时间。需要控制基态概率和反射二阶矩。本文给出额外周期的数量、相对时间宽度及读数误差之间的关系。结论适用于指定的测试。四维 Wilson 轨道上的前提和完整代表元问题尚未证明。

## 先看哪份证明

| 问题 | 结果与位置 |
| --- | --- |
| 允许依照读数选择下一次测量，至少需要多少次 | [adaptive.md](adaptive.md) 定理 7。给出预先选点的线性估计。即使已知能谱、插入并可自适应取样，误差趋零所需的条件相同。 |
| 原周期 $M$ 步，最多可延长 $L$ 步，读数精度需要多高 | [thermal.md](thermal.md) 定理 6 式 (30)。只给原周期条件时，精确数据需要且只需要 $L^2/M\to\infty$。若有固定比例的短周期界，条件变为 $L\to\infty$。 |
| 指定周期比可无限接近 1 时，什么能保证通常内极限 | [thermal.md](thermal.md) 推论 6.1。只给原周期条件时，周期比超过 1 的量求和须发散。若有固定比例的短周期界，[ratios.md](ratios.md) 第 3 节说明任何无限多不同周期比都足够。 |
| 相邻周期的差分是否足够 | [window.md](window.md) 定理 4、5。在固定热幂和界下，所有固定阶的经缩放差分有极限就足够。只取有限阶时有反例。 |
| 在每个周期读出所有固定阶关联会怎样 | [ratios.md](ratios.md) 定理 3。对预定的有限组周期比，插入范数可增长时，存在任意严格多数下界的等谱反例。 |
| 一个可以直接检查的单周期例子 | [proof.md](proof.md) 式 (1) 至 (12)。基态概率大于 $2/3$，Gram 值 1 和 4。聚类条件失败，读两倍周期即可区分该例。 |

每个定理只用相应小节列出的条件。定理 6 的反例可用一致有界的插入，匹配指定的两点族。定理 3 的反例匹配每个固定阶数，使用不同的插入范数条件。改变体积前要先证明固定体积的格距极限。要辨认指定相还需目标值和生成族条件。

## 程序和输出

Python 3.15.3 与 Ruby 2.6.10 标准库，有理数和整数运算。在本目录执行以下命令可以与保存的输出逐行对照。

~~~sh
python3 -I -B verify_period.py | diff - period_output.txt
ruby verify_paths.rb | diff - paths_output.txt
python3 -I -B verify_ratios.py | diff - ratios_output.txt
ruby verify_ratios.rb | diff - bounds_output.txt
python3 -I -B verify_window.py | diff - window_output.txt
ruby verify_thermal.rb | diff - thermal_output.txt
python3 -I -B verify_thermal.py | diff - thermal_series_output.txt
ruby verify_adaptive.rb | diff - adaptive_output.txt
python3 -I -B verify_estimator.py | diff - estimator_output.txt
~~~

| 证明 | 核验方式 | 文件 |
| --- | --- | --- |
| 单周期 | 多项式乘法、逐态求矩与独立的矩阵乘法 | [Python](verify_period.py) · [输出](period_output.txt) · [Ruby](verify_paths.rb) · [输出](paths_output.txt) |
| 周期比 | 子集枚举与两能级矩阵分块，另测复数算子和误差界 | [Python](verify_ratios.py) · [输出](ratios_output.txt) · [Ruby](verify_ratios.rb) · [输出](bounds_output.txt) |
| 窄时间窗口 | 整数计数、零点重数和差分系数 | [Python](verify_window.py) · [输出](window_output.txt) |
| 缩短周期与原周期 | 直接解节点方程并用完整矩阵求迹，另以保持根的多项式和能级重数独立核对 | [Ruby](verify_thermal.rb) · [输出](thermal_output.txt) · [Python](verify_thermal.py) · [输出](thermal_series_output.txt) |
| 询问次数与自适应策略 | 三维块按重数求迹，比较全程读数、停止时刻和基态值。另用有理插值方程和两类转移谱核对估计误差 | [Ruby](verify_adaptive.rb) · [输出](adaptive_output.txt) · [Python](verify_estimator.py) · [输出](estimator_output.txt) |

[研究日志](log.md)记录来源、失效条件和命令。程序检查有限模型及精确代数，未进行外部专家评阅。另见[多数点矩问题](../YM-E9-majority/README.md)与[共同稿件](../YM-E9-followup-draft.md)。
