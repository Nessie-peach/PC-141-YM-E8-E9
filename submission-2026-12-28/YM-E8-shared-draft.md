> Historical draft written during the research. The final proof takes precedence; see the corresponding README.

# PC-141 · YM-E8　共享中心值对周期 Wilson 三阶响应测量的影响

本机待授权草稿。未公开。拟署名 iceRubra（HUST IBPE）。本轮推导、程序和核验由 Codex 协助。仅为有限格测量问题的部分结果。

## 研究问题

在同一四维各向同性 SU(2) 周期格上，能否利用已有的第三份切口样本降低镜像协方差耦合导数的测量方差，同时保留所有公共中心引起的协方差。取空间各边至少为 4，时间 $2m\ge8$，面权重 $\exp(y\operatorname{ReTr}U_p/2)$。沿两个相对的空间片条件积分。设 $X$ 为距切口 $s$ 步的全片作用，$S$ 为同半周的作用。目标为 $D=2\kappa_3(X^*,X,S)$。

## 结果

每批前两份切口的右半周单层均值之差乘左半周单层差，记为 $P$。以第三份独立切口的左半周作用 $Z$ 估计未知中心值。把逐项扣除的 $2PZ$ 的平均换成 $2\bar P\bar Z$。两者都保持正确期望。对 $M$ 批、右组 $r$ 条、左组 $l$ 条路径，方差之差精确为

$$
 4\left[\frac{\operatorname{tr}(C_PC_Z)}{(Ml)^2}
 -\operatorname{Var}(\bar P)\operatorname{Var}(\bar Z)\right].
$$

$C_P,C_Z$ 为所有位置的协方差矩阵。两种方差都含有 $16\operatorname{Cov}(X,X^*)^2\operatorname{Var}(\bar Z)$。独立抽样、$M\ge2$ 时，对任意有限非负耦合，节省与剩余的方差均至少为 $c mV^3/[Mrl(1+y)^6]$。内层精确积分时，只要 $y>0$，外层方差仍严格下降。

平稳随机单链更新每隔四倍自由链数记录一次，在 $0\le y\le1/8$、$r=l=L\le2^s$ 时，节省量和剩余量均为 $\Theta(mV^3/(ML^2))$。只跨批次共享、保留内层序号，则在所有有限耦合的平稳更新下都有严格改进。另给出独立批次省去第三份切口的精确方差，包含反向有序对的协方差。

## 支持材料与限制

[定义及外层证明](YM-E8-shared/identity.md) · [有限格和代价](YM-E8-shared/bounds.md) · [一般平稳正谱更新](YM-E8-shared/markov.md) · [排除自身和四维 Haar 值](YM-E8-shared/reuse.md) · [文献及 29 组核验](YM-E8-shared/README.md)。

独立样本的交叉组合有既有理论。此处考察特定 Wilson 测量的有限批次收益。计价单位为半周路径数或单链更新次数。未证明弱耦合连续轨道上的一致改进、完整生成族的有序极限或质量隙。
