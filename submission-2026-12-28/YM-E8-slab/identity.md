# PC-141 · YM-E8　用固定切口的两层积分估计三阶连通相关

## 1　时间几何及目标

四维各向同性 SU(2) Wilson 周期格，空间三边至少为 4，空间格点数 $V$，时间周期 $q=2m\ge8$。归一 Haar，面权重 $\exp(y\phi_p)$，$\phi_p=\operatorname{ReTr}U_p/2$，$y\ge0$。无量纲单层读数 $A_i$ 是一步时间面之和加两端各半片空间面之和，$P=\sum_i A_i$。固定切口在时间片 0、$m$，以 $B$ 表示这两片的全部空间链。给定 $B$ 后两个半周独立同律，其中第二半周先按时间反射。切口上的空间面按原有半权分别计入两段。

在左半周定义 $X=A_j$、$S=\sum_{i=0}^{m-1} A_i$，$0\le j<m$。右半周的镜像量记为 $X^*,S^*$。用 $s=\min(j,m-1-j)$ 表示插入距较近切口的整步数。镜像中心的较短距离为 $d=2s+1$，空白距离为 $2sa$，$a$ 是格距。所有界允许 $s=0$，用于分离的物理测试时要求 $2sa$ 有正下界。定义

$$
 K=\operatorname{Cov}(X,X^*),\qquad
 D=\partial_y K=\kappa_3(X,X^*,S+S^*)=2\kappa_3(X^*,X,S).
 \tag{1}
$$

本节的 $D$ 只表示导数。求导包含 $S$ 中与 $X$ 相同的一步。反射使两项相等。设

$$
 g(B)=\mathbb E[X\mid B]-\mathbb EX,\quad
 t(B)=\mathbb E[S\mid B]-\mathbb ES,\quad
 c(B)=\operatorname{Cov}(X,S\mid B).
 \tag{2}
$$

由条件独立有 $K=\mathbb E g^2$ 和 $D=2\mathbb E[g(c+gt)]$。在耦合区间里改变 $y$ 时，切口分布本身也变化。只保留 $2\mathbb E(gc)$ 会漏掉第二项。

**与前一轮的联系。** 这是[三阶公式](../YM-E8-cumulant/proof.md)在镜像位置的取值。$q\equiv2\bmod4$ 时可令 $d=m$。$q$ 为 4 的倍数时，单步镜像给奇数 $d$，例如 $m-1$，此时不直接给出 $K_m$。对后者可直接把 $X$ 换成中央相邻两步的均值，反射量为 $(K_{m-1}+2K_m+K_{m+1})/4\ge K_m$。式 (1) 对这个新组合给的是该组合的导数，不能对大小关系求导。本文的单步方差定理只使用上面写出的单步测试。

## 2　不需要事先知道任何中心值的估计量

取三个独立切口样本 $B_1,B_2,B_3$，每份都按同一周期 Wilson 测度的切口边缘抽取。条件于这三份切口信息 $\mathcal B$，分别生成两组独立的半周样本。每组内部每次抽样也条件独立。第一组每次在 $B_1,B_2$ 下读取 $X_1^*,X_2^*$，第二组在三个切口下读取 $(X_1,S_1),(X_2,S_2),S_3$，其中每个 $(X_i,S_i)$ 必须来自同一条半周路径。令

$$
 U=X_1^*-X_2^*,\qquad
 W_0=(X_1-X_2)/2,\qquad
 W_1=(X_1-X_2)(S_1+S_2-2S_3).
 \tag{3}
$$

分别将第一组的 $r$ 个 $U$ 和第二组的 $l$ 个 $W_i$ 求平均，输出 $T_i=\overline U\,\overline W_i$，$r,l\ge1$。同一组可以同时用于 $T_0,T_1$。只求 $T_0$ 时不用第三份切口。对 $M$ 组独立的外层样本再求平均，方差除以 $M$。

**定理 1。** 所有有限 $r,l$ 上，$\mathbb E T_0=K$，$\mathbb E T_1=D$。令 $u=\mathbb E(U\mid\mathcal B)$、$w_i=\mathbb E(W_i\mid\mathcal B)$，$v=\operatorname{Var}(U\mid\mathcal B)$、$z_i=\operatorname{Var}(W_i\mid\mathcal B)$，则

$$
 \operatorname{Var}T_i=A_i^{\rm out}+B_i^{\rm in}/r+C_i^{\rm in}/l+H_i/(rl),
 \quad
 (A_i^{\rm out},B_i^{\rm in},C_i^{\rm in},H_i)
 =(\operatorname{Var}(uw_i),\mathbb E[vw_i^2],\mathbb E[u^2z_i],\mathbb E[vz_i]).
 \tag{4}
$$

四个系数非负。这里的方差分解是已知条件乘积公式，见[文献核对](README.md)。以下研究式 (3) 选取的量及它们在实际 Wilson 测度上的系数。

**证明。** 用下标表示各份切口。直接在第二组中取条件期望得到
$u=g_1-g_2$，
$w_0=u/2$，
$w_1=c_1-c_2+u(t_1+t_2-2t_3)$。
独立性与 $\mathbb E g=\mathbb E t=0$ 给
$\mathbb E[u(c_1-c_2)]=2\mathbb E(gc)$，
$\mathbb E[u^2(t_1+t_2-2t_3)]=2\mathbb E(g^2t)$。这证明两个期望。给定切口，两组均值独立，二阶矩为 $u^2+v/r$ 与 $w_i^2+z_i/l$。乘开并减去总体均值平方即得式 (4)。

## 3　外层不可消去的方差

只增加内层样本数时，式 (4) 的首项始终保留。具体地，

$$
 A_0^{\rm out}=(\mathbb E g^4+K^2)/2\ge K^2,\qquad
 A_1^{\rm out}\ge 4\operatorname{Var}(t)(2\mathbb E g^4+6K^2)
 \ge32\operatorname{Var}(t)K^2 .
 \tag{5}
$$

第一式由 $\mathbb E u^4=2\mathbb E g^4+6K^2$。第二式只取固定前两份切口后 $-2u^2t_3$ 的条件方差。若已知中心值，或用不同外层数据共享均值，式 (5) 的下界不自动适用。

**四维等边环面的加强。** 若四个方向长度均为 $q$，记第 0 片的空间面和为 $J$，则 $\operatorname{Cov}(P,J)=\operatorname{Var}(P)/(2q)$，因为所有方向和位置的面等价且 $J$ 中有 $3V$ 个面。条件于 $B$，有 $\mathbb E[P\mid B]=2\mathbb E[S\mid B]$，$J$ 又由 $B$ 确定。故

$$
 \operatorname{Var}(t)\ge
 \frac{\operatorname{Var}(P)^2}{16 q^2\operatorname{Var}(J)} .
 \tag{6}
$$

[前轮式 (15)](../YM-E8-cumulant/mesh.md)给 $\operatorname{Var}(P)\ge c qV/(1+y)^2$。当 $y\le1/8$，由全格 Poincaré 界及 $\|\nabla J\|^2\le C V$，有 $\operatorname{Var}(t)\ge c' V$。任意 $y$ 上只使用 $\operatorname{Var}(J)\le9V^2$ 仍给 $\operatorname{Var}(t)\ge c''/(1+y)^4$。长宽不同的物理盒子需保留原协方差，不能使用换轴恒等式。
