# PC-141 · YM-E8　共享第三份切口的半周作用

## 1　同一批原始读数

四维周期格，空间三边均至少为 4，共 $V$ 点，时间 $q=2m\ge8$。各向同性 SU(2) Wilson 权重为归一 Haar 乘积乘 $\exp(y\sum_p\operatorname{ReTr}U_p/2)$ 并归一化，$y\ge0$。单层 $A_j$ 包含该步时间面和两端各半权的空间面。所有读数和耦合均无量纲。固定第 0、$m$ 片空间链 $B$，两个半周在反射后条件独立同律。左半周 $X=A_j$，$0\le j<m$，$S=\sum_{i=0}^{m-1}A_i$。右半周记星号。令 $s=\min(j,m-1-j)$，镜像中心距 $2s+1$，空白物理距离 $2sa$，$a$ 为格距。沿用[上轮式 (1) 至 (3)](../YM-E8-slab/identity.md)的目标

$$
 K=\operatorname{Cov}(X,X^*)=\mathbb E g^2,\quad
 D=\partial_y K=2\kappa_3(X^*,X,S),\quad
 g=\mathbb E[X|B]-\mathbb EX,\quad t=\mathbb E[S|B]-\nu,\quad \nu=\mathbb ES .
 \tag{1}
$$

这里 $D$ 为一个镜像全片测试的耦合导数。时间周期为 4 的倍数时单步镜像不能给偶数步的正中读数。没有对读数的大小关系求导。

取三条独立外层序列，每条含 $M$ 次完整周期记录。每次保留切口，按[上轮抽样方案](../YM-E8-slab/sampling.md)生成内层读数，或采用理想独立切口和条件独立副本。前两份切口的右组各取 $r$ 次，左组各取 $l$ 次。第三份切口的左组取 $l$ 次，整条序列与前两份独立。记外层下标 $i$、内层下标 $h$，右组平均差为 $U_i$。定义

$$
 P_{ih}=U_i(X_{1ih}-X_{2ih}),\quad Z_{ih}=S_{3ih},\quad
 H_{ih}=P_{ih}(S_{1ih}+S_{2ih}-2\nu),\quad b=\mathbb EP_{ih}=2K .
 \tag{2}
$$

每个左组的 $X,S$ 均取自同一条路径。给定切口时左右组独立，由反射和三阶中心矩展开有 $\mathbb EH_{ih}=D$。只在证明中用到 $\nu$。横线表示全体 $N=Ml$ 个位置的平均。原估计和共享估计分别为

$$
 T=\bar H-2\overline{P(Z-\nu)},\qquad
 T_c=\bar H-2\bar P(\bar Z-\nu)
 =\overline{P(S_1+S_2)}-2\bar P\bar Z .
 \tag{3}
$$

计算只需累计三个和。为减小数值相消，可同时从三份 $S$ 减去同一固定常数。不增加切口、路径或更新次数。

## 2　精确方差与协方差

**定理 1。** 外层与内层可有时间相关，只需各位置满足上述边缘律、整条第三份序列独立。设 $C_P,C_Z$ 为按 $(i,h)$ 排列的两个 $N$ 维向量的协方差矩阵。两个估计的期望均为 $D$，且

$$
 \begin{aligned}
 V_*&=\operatorname{Var}\bar H+4b^2\operatorname{Var}\bar Z,\\
 \operatorname{Var}T&=V_*+4\,\operatorname{tr}(C_P C_Z)/N^2,\\
 \operatorname{Var}T_c&=V_*+4\operatorname{Var}\bar P\operatorname{Var}\bar Z .
 \end{aligned}\tag{4}
$$

**证明。** 将 $P=b+(P-b)$ 代入。第三份序列的中心化向量与前两份独立，故两项修正均与 $\bar H$ 正交，彼此也正交。原估计最后一项的二阶矩含有所有两位置的协方差乘积，求和即为迹。共享估计最后一项是两个独立中心化均值的乘积。全过程保留 $H,P$ 的共同来源。特别地，不同批次共享的 $\bar Z$ 仍贡献 $16K^2\operatorname{Var}\bar Z$。

**独立情形。** 设切口批次独立，内层条件独立。记单批内单个分量的方差为 $p,z$，不同内层分量的协方差为 $p_0,z_0$，在 $l=1$ 时按另取独立副本定义。给定切口和 $U$ 后条件独立，故 $p_0=\operatorname{Var}(U(g_1-g_2))$，$z_0=\operatorname{Var}t$。定义
$p_l=p_0+(p-p_0)/l$，$z_l=z_0+(z-z_0)/l$，$F=[pz+(l-1)p_0 z_0]/l$，$G=p_l z_l$。直接在式 (4) 中求和得

$$
 \Delta=\operatorname{Var}T-\operatorname{Var}T_c
 =\frac4M(F-G/M),\qquad
 F-G=\frac{l-1}{l^2}(p-p_0)(z-z_0)\ge0 .
 \tag{5}
$$

只在每一批内部先共享第三份半周均值，节省 $4(F-G)/M$。再让各批使用同一个总均值，额外节省 $4(M-1)G/M^2$。这区分了两种来源。只在批次之间共享且保持内层序号一一对应，节省 $4(M-1)F/M^2$。

## 3　精确条件积分的外层收益

令两组内层均取精确条件期望，仍用 $M$ 批独立切口。此时 $P=(g_1-g_2)^2$，$Z=\nu+t_3$。故

$$
 \Delta_{\rm out}=\frac{4(M-1)}{M^2}(2\mathbb E g^4+2K^2)\operatorname{Var}t
 \ \ge\ \frac{16(M-1)}{M^2}K^2\operatorname{Var}t .
 \tag{6}
$$

式 (4) 的公共项中仍有 $16K^2\operatorname{Var}t/M$。仅第三份切口引起的方差，前后之比取共享值除以原值，为
$(b^2+p/M)/(b^2+p)$，其中 $p=2\mathbb E g^4+2K^2\ge b^2$。分母及 $\operatorname{Var}t$ 为正时，该比值至多 $(1+1/M)/2$。此比例仅用于第三份贡献。

**有限格严格性。** 任意上述空间长宽，$y>0$ 时均有 $K>0$ 和 $\operatorname{Var}t>0$。对第一项，用[谱展开](../YM-E8-reflection/bound.md)及[实际 Wilson 转移定理 5](../YM-E8-reflection/wilson.md)。在规范不变空间，未归一单步转移 $L$ 为紧致自伴正算子，有完备本征基和严格正本征值 $\lambda_i$。同一全片插入由 $L'$ 给出。中心化只减去 $L$ 的倍数。异能矩阵元至少有一个非零，对分离步数 $d=2s+1$ 以正权 $\lambda_i^{d-1}\lambda_j^{q-d-1}/\operatorname{Tr}L^q$ 乘模平方出现。故 $K>0$。

对第二项，用归一空间 Haar 作为切口参考测度，半周核 $Q=L^m$ 为两端各半权的积分核，严格正。切口密度正比于 $Q^2$。逐面求导有 $\partial_y\log Q=\mathbb E[S|B]$，这里在 $L$ 中使用未减常数的面迹。若 $\operatorname{Var}t=0$，则 $Q'=\nu Q$ 几乎处处成立，故为算子等式。在固定 $y$ 的本征基取异能矩阵元，

$$
 0=(Q')_{ij}=(L')_{ij}\sum_{k=0}^{m-1}\lambda_i^k\lambda_j^{m-1-k}.
 \tag{7}
$$

正系数与上述非零矩阵元矛盾。核的可微性由有限格紧致性直接给出。把面迹减常数只改变同能项。因而式 (6) 在 $M>1,y>0$ 严格为正，无需空间和时间边长相等。该论证未给随格距一致的正下界。在等边格上另可用[上轮式 (6)](../YM-E8-slab/identity.md)的定量界。
