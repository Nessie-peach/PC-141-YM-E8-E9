# 较短周期的配分函数能减少多少额外读数

**PC-141 · YM-E8 和 YM-E9　指定配对的精度与时间长度**

原周期 $M$ 步，另有 $M+1,\ldots,M+L$ 步的观测。若能控制较短周期的配分函数，便能对更小的延长幅度作出判断。本文允许较短周期与原周期的相对差距随格距趋零，也处理完全没有额外幂和界的情况。证明给出两侧的判据，反例中的插入范数在格距序列上一致有界。

## 1　问题与结论

沿用[周期比证明](ratios.md)第 1 节的记号。有限维正定转移 $T$ 的最大特征值为 1 且简单，令 $x_i=\Lambda_i^M$，$Z(u)=\sum x_i^u$。对宽度 $d\le M/2$ 的同一个算子 $Y$，观测

$$
 G(u)=\operatorname{Tr}(T^{uM-d}Y)/Z(u),\qquad
 g=\langle\Omega,Y\Omega\rangle .
$$

$uM$ 是总步数，只延长空白间隔。固定 $1/2<c<1$、$K>1$、$C>0$、$0\le\bar\delta<1$。对每个 $M$ 选定 $0\le\delta_M\le\bar\delta$。假设

$$
 p_0=1/Z(1)\ge c,\quad Z(1-\delta_M)\le K,\quad
 Z(1)^{-1}\operatorname{Tr}(T^a Y^* T^b Y)\le C^2,\quad
 a,b\ge0,\quad a+b=M-2d .
 \tag{29}
$$

观测量的单位与 $C$ 相同，$a,b$ 为整数。若 $\delta_M=0$，取 $K=1/c$，则第二项自动成立。若有的是未作基态归一化的配分函数，在 $r=(1-\delta_M)M$ 为整数时可以用

$$
 \frac{\operatorname{Tr}T_{\rm raw}^{r}}
 {(\operatorname{Tr}T_{\rm raw}^{M})^{r/M}}
 =\sum_i p_i^{1-\delta_M}
 =\frac{Z(1-\delta_M)}{Z(1)^{1-\delta_M}} .
$$

该比值和 $p_0\ge c$ 共同给出所需的 $K$。例如原周期纯度 $\sum_i p_i^2\ge c$ 就足以保证 $p_0\ge c$。当 $r$ 非整数时式 (29) 是谱条件。取更短的整数步长 $\lfloor r\rfloor$ 所得的上界也能用，因为 $0<x_i\le1$。

令 $1\le L=L_M\le M$，$w=L/M$，$W=w+\delta_M$，$0\le\epsilon=\epsilon_M<1$。在式 (29) 的模型类内，取满足

$$
 |G_1(1+j/M)-G_2(1+j/M)|\le C\epsilon,\qquad 0\le j\le L
$$

的两模型，$\mathcal D_M$ 是 $|g_1-g_2|/C$ 的最坏上确界。容许维数增长。可要求两边使用同一宽度。比较的是一组指定读数在同一格距允许的基态差异。

**定理 6。** 以 $\log(1/0)=+\infty$ 约定精确数据。则

$$
 \boxed{\displaystyle
 \mathcal D_M\to0\quad\Longleftrightarrow\quad
 L W\to\infty\quad\text{且}\quad
 \frac{W\log(1/\epsilon)}{1+\log(W/w)}\to\infty .}
 \tag{30}
$$

| 可用的短周期控制 | 精确数据的充要条件 | 有误差时还须满足 |
| --- | --- | --- |
| 固定 $\delta_M=\delta>0$ | $L\to\infty$ | $\log(1/\epsilon)/(1+\log(M/L))\to\infty$ |
| $\delta_M=0$ | $L^2/M\to\infty$ | $(L/M)\log(1/\epsilon)\to\infty$ |
| $\delta_M=M^{-\gamma}$，$L=\lfloor M^\rho\rfloor$，$0<\rho,\gamma<1$ | $\rho>\min(1/2,\gamma)$ | 式 (30) 右边的第二项 |

第一行包括[定理 4](window.md)所用的 $\delta=2/3$。第二行说明了一个可检验的差异。当 $L=\lfloor\sqrt M\rfloor$ 时，一个固定比例的较短周期界足以让精确数据的最坏差异趋零。仅有原周期权重和反射条件时，即使已知所有这 $L+1$ 个精确读数，两个基态值仍可相隔一个与 $M$ 无关的正数。

## 2　充分性

将[式 (15) 至 (17)](ratios.md)的解析半平面改为 $\operatorname{Re}z\ge\alpha=1-\delta_M/2$。由 $\sum x_i|h_i|^2\le C^2/c$ 以及 $\sum x_i^{2\operatorname{Re}z-1}\le K$，原有的 $H_*=C\sqrt{K/c}$ 和 $R=C(1+c^{-1/2})/c$ 均可沿用。$\delta_M=0$ 时选取的节点严格大于 1。两份系统只在同一个 $M$ 上比较，故 $\alpha$ 相同。

对 $L\ge2$，取 $s=\lceil L/2\rceil$，$1\le n\le L-s$，使 $n+1$ 个节点为

$$
 u_i=1+\frac{s+i\lfloor(L-s)/n\rfloor}{M},
 \qquad 0\le i\le n .
$$

这些点在 $[1+w/2,1+w]$，间距至少 $w/(6n)$。故 $u_i+u_j-2\alpha\le2W$，$|b_i(u_j)|\ge |i-j|w/(12nW)$。式 (17) 的插值误差满足

$$
 E\le\frac{C\epsilon}{c^2}\frac{(24nW/w)^n}{n!}
 \le\frac{C\epsilon}{c^2}(72W/w)^n .
 \tag{31}
$$

取

$$
 n=\min\left(\lfloor L/2\rfloor,\,
 \left\lfloor\frac{\log(1/\epsilon)}{2\log(72W/w)}\right\rfloor\right)
$$

并约定精确读数取第一项。式 (30) 的两个条件使 $nW\to\infty$，因为 $W<2$ 且 $\log(72W/w)$ 与 $1+\log(W/w)$ 之比有正的上下界。因此 $n$ 终将为正且 $E\le C\sqrt\epsilon/c^2\to0$。取 $v=2+\sqrt{(n+1)W}$，逐项利用 $2(u_i-\alpha)\ge W$ 和 $v+u_i-2\alpha\le v+2$，

$$
 |P(v)|\le\exp\left(-\frac{(n+1)W}{v+2}\right)\to0.
$$

式 (17) 中的长周期项也趋于零，得充分性。对可数维正紧转移，若各观测迹存在并满足式 (29)，同一证明适用。此时可以直接对各项绝对收敛的谱和作上述估计。

## 3　把多项式变成同一个非对易插入的两种转移

以下为必要性准备一条构造。选固定整数 $q>1$，记 $\gamma=1-\delta_M$。假设有实系数多项式

$$
 f(z)=\sum_{n=0}^D a_n z^n,\qquad
 \sum |a_n|\le A,\qquad |a_0|\ge a_*>0 ,
 \tag{32}
$$

其中 $f$ 可以随 $M$ 变化，$A,a_*$ 与 $M$ 无关。先取与 $M$ 无关的充分小的常数 $\lambda>0$，使 $\lambda A\le1$。对 $n\ge1$ 取 $m_n=\lceil\lambda |a_n|q^{\gamma n}\rceil$，另取 $m_0=1$。省略 $m_n=0$ 的层。定义

$$
 e_n=\lambda a_n q^{\gamma n}/m_n,\qquad |e_n|\le1.
$$

每层放置 $m_n$ 对状态。每对的整周期相对权重分别为 $q^{-n},q^{-n-1}$，另一分支互换这两个权重。取各权重的 $1/M$ 次幂构成对角转移，再张量乘 $\operatorname{diag}(1,q^{-1/M})$，得到 $T_\pm$。在一对状态上的振幅始终分别为 $\sqrt{1+e_n},\sqrt{1-e_n}$。以这些振幅为对角元的算子记作 $D_0$，取

$$
 F=\eta D_0\otimes \begin{pmatrix}0&1\\1&0\end{pmatrix},
 \quad l=\lfloor M/4\rfloor,\quad Y_\pm=F T_\pm^l F .
$$

$F$ 自伴，与转移不对易，范数至多 $\sqrt2\,\eta$。两边用同一个 $F$，内部传播使用各自的转移，宽度 $d=l$。$F$ 的基态均值和周期均值均为零。原周期物理长度取一，时间步长为 $1/M$。简单基态来自第零层，两份谱相同。对 $t=\gamma,1$ 有

$$
 Z(t)=(1+q^{-t})^2\sum_{n=0}^D m_n q^{-nt}
 \le(1+q^{-(1-\bar\delta)})^2
 \left(1+\lambda A+\frac1{q^{1-\bar\delta}-1}\right).
 \tag{33}
$$

先取 $q$ 足够大使 $\lambda=0$ 时的右侧严格小于 $\min(K,1/c)$。后文的 $A$ 可依赖这个 $q$。再取足够小的固定 $\lambda>0$，两条权重条件即成立。$Y_\pm$ 均为对角矩阵，$|x_i^{-l/M}(Y_\pm)_{ii}|\le2\eta^2 q^{1/4}$。令 $2\eta^2 q^{1/4}\le C$ 就有式 (29) 的反射界。若只要求同一对角算子，也可取 $l=0$，这时 $Y=F^2$ 在两分支相同。

在任意 $u\ge1$ 处，第一因子第 $n$ 层的未归一化二阶读数之差为 $2\eta^2m_ne_n q^{-nu}(1-q^{-u})$。代入 $m_ne_n$，对 $n$ 求和，再乘第二因子的归一化翻转迹，得到

$$
 \begin{aligned}
 G_+(u)-G_-(u)
 &= 2\eta^2\lambda\,
 \frac{(1-q^{-u})f(q^{-(u-\gamma)})}
 {(1+q^{-u})\sum_n m_nq^{-nu}}\,
 \frac{q^{-l/M}+q^{-(u-l/M)}}{1+q^{-u}},\\
 g_+-g_- &= 2\eta^2\lambda a_0 q^{-l/M}.
 \end{aligned}\tag{34}
$$

因 $0\le l/M\le u$，最后一个因子至多为一，这也可由 $(1-q^{-l/M})(1-q^{-(u-l/M)})\ge0$ 看出。因此只要多项式在观测点处的模至多为 $2\epsilon$，再令 $4\eta^2\lambda\le C$，读数便满足给定误差。基态差却至少为 $2\eta^2\lambda a_*q^{-1/4}$。精确读数要求在各点严格为零。

## 4　构造有共同系数界的函数和多项式

对 $0<b<1$ 记 $B_b(z)=(b-z)/(1-bz)$。在单位圆盘内，$|B_b|\le1$。若 $\prod b\ge b_*>0$，且 $\sum(1-b)\le D_*$，则

$$
 f_0(z)=(1-z)^2\prod_b B_b(z)
 \quad\Longrightarrow\quad
 |f_0(0)|\ge b_*,\qquad
 |f_0'(z)|\le4+2D_*/b_* .
 \tag{35}
$$

允许重复节点。每个 $b\ge b_*$，并且
$|1-bz|^2-b|1-z|^2=(1-b)(1-b|z|^2)\ge0$。逐项求导即可得到式 (35)。对无限乘积，在 $|z|\le r<1$ 上用 $|1-B_b(z)|\le2(1-b)/(1-r)$ 可得局部一致收敛，导数界通过极限保留。

任意解析函数 $f_0=\sum a_n z^n$ 满足 $|f_0'|\le D'$ 且 $|f_0(0)|\le1$ 时，沿半径 $r<1$ 的圆积分 $|f_0'|^2$，不同整数频率正交，得到 $\sum_{n\ge1} n^2 |a_n|^2 r^{2n-2}\le (D')^2$。令 $r\uparrow1$，由 Cauchy–Schwarz 有 $\sum |a_n|\le1+\sqrt2 D'$。这里用 $\sum_{n\ge1}n^{-2}\le2$。故 Taylor 截断可在闭圆盘上一致逼近，且保留常数项。全部构造都有实系数。

**精确保留有限个根。** 对有限乘积，写 $P=(1-z)^2\prod(b-z)$，$Q=\prod(1-bz)^{-1}$。$Q$ 的 Taylor 级数在大于一的半径内收敛。取其多项式截断 $Q_D$ 使 $\|P\|_1\|Q-Q_D\|_1\le1$，下标 1 表示系数绝对值之和。卷积三角不等式给出 $\|P Q_D\|_1\le\|f_0\|_1+1$。这保留全部所需根和常数项。允许次数随格距增加。

## 5　必要性

**第一项。** 若某个子列满足 $LW\le A_0$，取

$$
 b_j=q^{-(\delta_M+j/M)},\qquad 0\le j\le L .
$$

若 $b_0=1$，由 $(1-z)^2$ 给出此根，其余节点使用式 (35)。由于 $\sum_j(\delta_M+j/M)\le(L+1)W\le 2A_0$，有 $\prod b_j\ge q^{-2A_0}$、$\sum(1-b_j)\le2A_0\log q$。第 4 节的保根多项式满足式 (32)。用式 (34) 就在全部节点上得到精确相等和固定的正基态差。

**第二项。** 若式 (30) 的第二项在某个子列上至多为 $A_1>0$，则 $\epsilon>0$，并且

$$
 \epsilon\ge \exp\big[-A_1(1+\log(W/w))/W\big].
$$

以下把 $s=\delta_M+u-1$ 的范围限制在 $[\delta_M,W]$，令 $z=q^{-s}$。

当 $\delta_M\ge w$ 时，取 $b=q^{-(\delta_M+w/2)}$，重复 $J=\lceil2A_1/W\rceil$ 次。$JW\le2A_1+2$，故式 (35) 有共同常数。写 $s_0=\delta_M+w/2$，由 $\sinh(t)/t$ 在正半轴上递增，

$$
 |B_b(q^{-s})|
 =\frac{\sinh(|s-s_0|\log q/2)}{\sinh((s+s_0)\log q/2)}
 \le\frac{|s-s_0|}{s+s_0}\le\frac{w}{4\delta_M+w}\le\frac{w}{2W}.
$$

所以 $|f_0(z)|\le (w/(2W))^J\le\epsilon$，最后用 $2\log(2W/w)\ge1+\log(W/w)$。

当 $\delta_M<w$ 时，取 $D=A_1(1+\log2)\log q$ 及

$$
 f_0(z)=(1-z)^2\exp\!\left[-D\frac{1+z}{1-z}\right].
 \tag{36}
$$

圆盘内 $\operatorname{Re}((1+z)/(1-z))>0$，所以 $|f_0'|\le4+2D$ 且 $f_0(0)=e^{-D}>0$。对上述实数 $z$，有 $1-z\le W\log q$。代回即得 $|f_0(z)|\le\epsilon$，在 $z=1$ 处取连续值零。

两种情况都能用第 4 节的 Taylor 截断，选取误差至多 $\epsilon$ 的多项式。于是观测区间上 $|f|\le2\epsilon$，且式 (32) 中的常数可在此子列共同选取。式 (34) 再次排除基态差趋零。定理 6 得证。

## 6　固定周期比集合的精确判据

**推论 6.1。** 只用式 (29) 中的 $p_0$ 与反射量条件。对预定的周期比集合 $\mathcal U\subset[1,\infty)$，要求每个固定 $u\in\mathcal U$ 的指定读数 $G_M(u_M)$ 沿格距有通常极限，其中实际周期比 $u_M\ge1$，$u_M M$ 为整数，$u_M\to u$。该假设对所有上述系统都能保证基态读数收敛，当且仅当

$$
 \boxed{\displaystyle\sum_{u\in\mathcal U,\ u>1}(u-1)=\infty .}
 \tag{37}
$$

和按有限子集和的上确界定义。无界集合自动满足条件。特别地，$1+1/j$ 足够，$1+2^{-j}$ 不足。该判据只涉及给定的 $Y$，不要求所有高阶词同时相同。

对无界集合用式 (16)。对有界集合取 $\alpha=1$，只用严格大于 1 的固定节点。取整误差由各节点附近的解析界单独控制，所用半径可取 $(u-1)/3$。令 $A$ 为上界，固定 $v>A$，有限节点集上的乘积满足

$$
 |P(v)|\le\exp\!\left(-\frac{2\sum_j (u_j-1)}{v+A-2}\right).
$$

先取两格距极限的差的上极限，再增加节点，最后令 $v\to\infty$，由式 (17) 即得充分性。

反之，若和有限，则大于 1 的节点至多可数。对每个节点使用 $b=q^{-(u-1)}$，有 $\prod b>0$ 且 $\sum (1-b)<\infty$。式 (35) 给出常数项非零、系数绝对可求和的函数，所有指定点均为其根。若有 $u=1$，用 $(1-z)^2$ 给出的连续零值。取 $\gamma=1$，在第 $M$ 步保留此函数的前 $M+1$ 个 Taylor 系数做式 (34) 的构造。各固定层的重数和振幅不随 $M$ 变化，$\sum m_n q^{-n}<\infty$。各指定周期的两个读数之差由一致逼近趋零，两者的平均由逐层支配收敛有极限。交替选择两分支，基态值沿奇偶子列有不同极限。该论证对任意趋于指定节点的整数取整都成立。

## 7　适用边界

式 (30) 是同一格距上最坏差异趋零的充要条件。跨格距收敛还需如式 (37) 那样的读数极限。若所有节点还具有同一有序目标，且式 (29) 的常数在大体积一致，可按[周期比证明](ratios.md)第 3 节与一维常量系统比较以传递目标。推论 6.1 的反例只匹配给定的二点族。要求更多插入时须区分[定理 3](ratios.md)的另一组模型。

式 (35) 用标准 Blaschke 因子，式 (36) 用圆盘到右半平面的分式变换。证明中的乘积界、系数估计、有限谱构造均已给出。独立的周期矩阵迹、根及有理系数核验见[程序说明](README.md)。目前没有在 YM-D15 证明式 (29)，也未给出完整生成族或物理能隙。

**核验用的尾部估计。** 在式 (36) 取 $D=1$，用 $f=e f_0=\sum a_nz^n$ 保持系数为有理数。其微分方程为 $(1-z)^2f'+(4-2z)f=0$。在半径 $r<1$ 的圆上有 $|f'|\le2e|2-z|$，故 $\sum n^2|a_n|^2\le20 e^2<152$。最后的不等式可用指数级数给出的 $e<11/4$。截到 $N$ 次后的统一余量至多为 $\sqrt{(152-\sum_{n=1}^N n^2|a_n|^2)/N}$。程序以此检验第 1024 次截断。
