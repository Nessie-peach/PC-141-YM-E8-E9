# PC-141 · YM-E8　三阶连通相关和耦合积分

## 1　同一周期上的问题

四维各向同性 SU(2) Wilson 环面，空间三边至少 4，共 $V$ 个空间点，时间周期 $q=2m\ge8$，格距 $a$。链用归一 Haar 测度。写 $\phi_p=\operatorname{ReTr}U_p/2$，六种面用同一无量纲耦合 $y\ge0$。每步 $A_i$ 包含该步全部时间面迹 $\phi_p$ 和两端各一半空间面迹，$F=6V$，$|A_i|\le F$。与[原定义](../YM-E8-response/wilson.md)只差常数。令

$$
 P=\sum_i A_i,\quad d\mu_y=e^{yP}d\sigma/\mathcal Z(y),\quad
 p(y)=\mathbb E_y P,\quad p'(y)=\operatorname{Var}_y P .
 \tag{1}
$$

这里 $\mathcal Z$ 是 Haar 积分，$Z_q$ 是转移除以顶本征值后的迹，两者不同。$p(0)=0$，$p(y)\le qF$。设 $K_l=\operatorname{Cov}_y(A_0,A_l)$，$0\le l<q$，上轮的 $C_j=K_{m+j}$。取两份插入间的较短中心距离 $d=\min(l,q-l)\ge2$，空白为 $(d-1)a$。用上划线表示减去周期均值。有限格直接求导得

$$
 K_l'=\mathbb E_y[\bar A_0\bar A_l\bar P]=\kappa_3(A_0,A_l,P).
 \tag{2}
$$

要求两次插入本身不显含 $y$。$P$ 包括插入所占的层、相邻层及另一半周期，没有删除接触项。对固定反射权重，写 $R(y)=\sum_l c_l K_l(y)\ge0$，$D\le R$，$D$ 是[等能块的权重](../YM-E8-reflection/bound.md)。$c_l$ 由反射位置权重的卷积给出，$\sum|c_l|\le\|w\|_1^2=:A$。下文取所有使用的 $l$ 中最小的 $d$。$w$ 可按耦合区间选取，区间内保持不变。

## 2　无需混合假设的三阶积分界

**定理 1。** 令 $H_d=2d-3$。对所有正耦合及零点，

$$
 |K_l'(y)|\le \frac{2\sqrt2 F}{\sqrt{q H_d}}\,p'(y),\qquad
 \int_u^v |K_l'(y)|dy\le
 \frac{2\sqrt2 F}{\sqrt{q H_d}}[p(v)-p(u)].
 \tag{3}
$$

$R$ 的导数与区间内总变差可在右端乘 $A$。特别是 $d/q\ge c>0$ 时，全部非负耦合上的总变差为 $O_c(AV^2)$，无需假定全作用的方差逐点随体积线性增长。

**证明。** 对 $1\le l\le q-1$，由[正转移](../YM-E8-reflection/wilson.md)有
$K_l=Z_q^{-1}\operatorname{Tr}(T^{l-1}B T^{q-l-1}B)$，其中 $B$ 为中心化的自伴单步插入。零次幂按恒等理解。时间面和两半空间面的对称安排保证自伴。把 $(i,k)$ 与 $(k,i)$ 本征项配对可知 $K_l\ge0$，$K_l=K_{q-l}$，且从 1 至 $m$ 非增。$K_0$ 是通常方差，Cauchy–Schwarz 给 $K_0\ge K_1$。故

$$
 \sum_{l=0}^{q-1}K_l=p'/q,\qquad
 K_r\le p'/[q(2r-1)]\quad(1\le r\le m).
 \tag{4}
$$

后一个估计只用中心及其左右各 $r-1$ 层。相邻插入共用一片的空间链，但仍是两个不同单步核的乘积。

平移及必要时反转时间，使插入中心为 $1/2,d+1/2$。取整数切口 $k$ 最靠近 $(d+1)/2$，另一个为 $k+m$。两份插入在相反半周。给定切口两片的全部空间链 $\mathcal B$ 后，两半周内部独立，反射使条件分布相同。这由 Wilson 指数按两段相加、每个时间链只在对应半段积分得到，切口空间作用依两半各取一半。若 $X$ 为任一份中心化插入，则

$$
 \|\mathbb E[X\mid\mathcal B]\|_2^2
 =\mathbb E[X\Theta X]=K_{r_X},\qquad r_X\ge d-1.
 \tag{5}
$$

确实，两个镜像间的有向距离为 $2k-1$ 或 $2d+1-2k$，均在 $[d-1,d+1]$，改用短弧仍至少为 $d-1$。镜像计算仅用于证明，不改变待测读数。由式 (4) 两个条件均值的范数均至多为 $\sqrt{p'/(qH_d)}$。

令 $P_1,P_2$ 为两半各 $m$ 步之和。各自方差不超过 $p'/2$，因为交叉协方差为非负 $K_l$ 之和，且两者方差相同。记左右中心化插入为 $X,Y$。于是
$|\mathbb E[XY\bar P_1]|=|\mathbb E[X\bar P_1\mathbb E(Y\mid\mathcal B)]|\le2F\sqrt{p'/2}\sqrt{p'/(qH_d)}$。另一半交换 $X,Y$。相加得到式 (3)，积分利用式 (1)。此处保留第三阶和中的符号，不主张每个局域项绝对值之和也满足同一界。

## 3　直接控制耦合积分

令 $I_i=[u_i,v_i]$ 分割 $[y_0,b]$，长度 $h_i$，每段在一个点读出 $R_i$，绝对误差 $\le e_i$。$p(v_i)-p(u_i)$ 用同时区间的上端减下端。令 $L=2\sqrt2 AF/\sqrt{qH_d}$。则任意 $y\in I_i$ 均有

$$
 R_i(y)\le \widehat R_i+e_i+L[p(v_i)-p(u_i)] .
 \tag{6}
$$

各段必须共用有效的 $A,d$，或分别计算。若 $p$ 精确，$h=\max h_i$，则仅由区间变化项造成的角度上界增加量至多

$$
 m\sum_i h_i\sqrt{L[p(v_i)-p(u_i)]}
 \le m\sqrt{(b-y_0)hL[p(b)-p(y_0)]}.
 \tag{7}
$$

这是 Cauchy–Schwarz，不要求给出任何三阶相关的数值。也可直接用全程 $qF$ 代替末项的均值差。测量误差按 $m\sum h_i\sqrt{2e_i}$ 另计。$d/q$ 有正下界，$A$ 有界时，由[上轮式 (27)](../YM-E8-reflection/application.md)的 $O(m(b-y_0)\sqrt{hqV^3})$ 改为 $O(mV\sqrt{(b-y_0)h})$。固定物理盒、$q\asymp a^{-1}$、$V\asymp a^{-3}$、区间长度固定时，保证此误差趋零的充分步长由 $o(a^{12})$ 放宽到 $o(a^8)$。这不说明真实积分本身小。更节省读数的方法见[分段解析估计](mesh.md)。

**不能由一般正性再省一个体积因子。** 取全空间和全时间共用的二值变量 $\sigma=\pm1$，每层 $A_i=F\sigma$，原权各半，倾斜后 $K_l=F^2\operatorname{sech}^2(qFy)$。两端切口都记录 $\sigma$，有条件独立和反射正性，非负对角转移可实现。总变差恰为 $F^2$。它具有全局约束，未要求严格正核。若要求正耦合处的严格正核，可在两态转移的对角权重 $e^{\pm yF}$ 之外加相同的正非对角常数 $\delta<1$，导数插入来自跳转时取零的层作用。取 $\delta\downarrow0$，在任意两个固定耦合处连续恢复相应差值。这一例子不属于 Wilson 作用。
