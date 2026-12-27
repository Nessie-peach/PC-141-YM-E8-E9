# PC-141 · YM-E8 与 YM-E9　如何检验时间周期的影响

**本机研究稿，2026 年 12 月 27 日。** 设 $T$ 为最大特征值归一化到 1 的转移，$Z_q=\operatorname{Tr}T^q$。时间周期越长，通常越接近基态。本文要区分两种增长，一种是激发态的数量随空间增大而增加，另一种是待测量的区间占用更多时间步。

## 阅读入口

| 要回答的问题 | 本文结论 | 依据 |
| --- | --- | --- |
| 怎样在原空间盒内检验短周期迹 | 用四个配分函数形成上界，再用两层面作用的协方差估计。 | [定理 1，式 (1) 至 (7)](proof.md) |
| 哪些耦合在本文内有完整证明 | SU(2) 四维 Wilson 格点 $\beta_W<1/6$。若 $\beta_W=1/8$，$q$ 为偶数，则 $\log Z_q\le (84/11)V2^{-q}$。 | [单链谱隙，式 (8) 至 (12)](single-link.md) |
| 怎样控制原周期反射量 | 有界系数二范数的中心化面和乘积满足固定阶矩界。另给长时间环面 Poincaré 常数的必要下界。 | [插入与限制，式 (23) 至 (27)](insertions.md) |
| 观测超过半周期时，什么量决定误差 | 以两倍观测段长周期的方差归一化，最坏误差趋零当且仅当两倍空白长度的归一化迹趋于一。另有直接的 Hellinger 界。 | [定理 3](optimal.md) · [定理 2](slabs.md) |
| 只控制原周期基态概率会漏掉什么 | 各向异性 SU(2) 中，它可以与整段总变差同时趋于一。允许六个方向的面系数都严格为正。 | [定理 4，精确分界](planes.md) · [定理 5，横向相互作用](coupled.md) |
| 只看可收缩环能否区分 | 在长方体内取相同的矩形环线性组合。周期值趋于 1，基态值趋于 0，且两端分别有全部固定阶的矩收敛。 | [定理 6 和推论，式 (38) 至 (43)](boxes.md) |

**适用范围。** 正向格点推论使用固定有界的面作用系数和所述混合条件。反例让一个方向的面系数按 $N^2/\log N$ 增长，另五项趋零，时间支集超过半周期，环数增长。反例限制了可以从基态权重单独推出的结论。完整的 YM-D15 生成族、指定相、通常内极限、稠密性和四维质量隙仍未证明。

## 独立核验

在本目录执行以下命令。Python 3.15.3 标准库，运算均在本机完成。代码里的判据使用有理数或整数。增长维数例中的浮点数只供显示。

~~~sh
python3 -I -B verify_paths.py
python3 -I -B verify_lattice.py
python3 -I -B verify_planes.py
python3 -I -B verify_boxes.py
~~~

| 程序 | 检验内容 | 输出 |
| --- | --- | --- |
| [verify_paths.py](verify_paths.py) | 闭合路径枚举与谱公式、反射量、严格上界、等号及负谱对照。 | [paths_output.txt](paths_output.txt) |
| [verify_lattice.py](verify_lattice.py) | 格点面与链关系、单链方程、常数、横向支集及四元数 Haar 积分。每条横向链二次出现，单位球面二阶矩为 $\delta_{ij}/4$，代入四个坐标轴再平均能精确积分。 | [lattice_output.txt](lattice_output.txt) |
| [verify_planes.py](verify_planes.py) | 相邻 Bessel 函数之比，分别用连分式和 Haar 矩级数包围，保留尾界。 | [planes_output.txt](planes_output.txt) |
| [verify_boxes.py](verify_boxes.py) | 非交换群 $Q_8$ 的有限格枚举和特征标展开。SU(2) 的有限例沿用上一程序 $N=96$ 的区间并作有理数检验。 | [boxes_output.txt](boxes_output.txt) |

可执行检查不覆盖所有无穷序列。定理 4 至 6 的渐近结论依据解析证明。未从小尺寸数据拟合临界值。没有模拟 $96^4$ 或 $256^4$ 全格。

## 题面和比较材料

题面为 [Physics Commons, problem PC-141](https://openrsi.foundation/openrsi-physics/yang-mills/) 的 YM-E8、YM-E9。以下编号指 OpenRSI-Foundation/physics-commons 的公开投稿，版本指各自材料仓库的 Git 提交。核对范围见[研究记录](log.md)。

- **#4762**　Huai-Ming Yu、Qingyun Qian，hmyuuu/OP，0a4e194404d911bc078cf221c05dbbe819e74731，problems/PC-141-YM-E8/proof.md 第 9 节命题 4、式 (25) 至 (27)。本文复述单间隔情形，另处理较长观测段和实际格点条件。
- **#6341**　Denis Titov，DTitovAI/physics-commons-research，ba5938d7b70adecfe60c049269c734fa6e3a7fb9，pc-141-ym-e9-ordered-pairings/sections.md 第 1、3、5、6 节。参照其转移归一化和单链比较。第 6 节对紧群的示例取面系数小于 $1/18$，本文在 SU(2) 上另给式 (2)。
- **#4230**　Jinbo Zhang，powerofjinbo/su2-wilson-inequalities，d367744c4048d58e2340927e223a508d4dc94a5d，submission/full_space_su2.tex 第 3 节 One-spin gap 引理。球面单链下界已有证明，本文用角向与径向方程复核。
- **#7165**　Haoyu Sun，DavetheSlayer/pc-141-yang-mills，192c3c54065695329c5caecd68e4c48ae85adda3，ym-c1/proof.md 第 1 节定理 1，及官方 PCR-7165 的 evidence 栏。只将较大耦合区间作为外部条件。主文式 (2) 的推导与 $\beta_W<1/6$ 的结论不依赖该项。
- 本机上轮[周期假设式 (29)](../YM-E9-period/thermal.md)与[有序极限的配对关系](../YM-E9-period/ratios.md)用于说明本轮选题。本文各式可独立阅读。

本题没有官方自动检查程序。材料由 OpenAI Codex 协助推导、编程和核验，未接受独立专家评阅。保留本机会话和研究记录，尚未附公开轨迹。
