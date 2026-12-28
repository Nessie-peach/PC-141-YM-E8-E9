# PC-141 · YM-E8　同一周期内的反射矩阵与等能贡献

本机推导，关联 YM-E9。本文的独立变量是两次插入相对半周期的位置。所有读数使用同一个有限空间盒、格距、耦合及时间周期。只改变两侧的空传播长度。记 $\log$ 为自然对数。

## 1　测量模型

时间步长为 $a$，周期 $q=2m$。$T$ 正半定，顶特征值 1 简单，$\rho_i=e^{-aE_i}$ 表示正的特征值，$Z=\operatorname{Tr} T^q$。取宽度 $r$ 步的有界插入 $Y$。令
$\mu=\operatorname{Tr}(T^{q-r}Y)/Z$，$B=Y-\mu T^r$，$g=\langle\Omega,Y\Omega\rangle$。中心化整个读数，保持原有的场相减项。选整数 $1\le N<m-r$，空白物理距离均至少为 $(m-r-N)a$。令 $R=Na$，对 $0\le j\le N$ 测量

$$
 C_j=\frac1{2Z}\sum_{\sigma=\pm1}
 \operatorname{Tr}\left(T^{m-r-\sigma j} B^* T^{m-r+\sigma j}B\right)
 =\int_0^\infty \cosh(jz/N)\,d\nu(z).
 \tag{1}
$$

在本征基中，每个有序对 $(i,k)$ 的质量为 $Z^{-1}(\rho_i\rho_k)^{m-r}|B_{ki}|^2$，位于 $z=R|E_i-E_k|$。两侧空白严格为正，零本征值不贡献。要求所用迹有限。$z$ 无量纲。若 $B$ 自伴，两项相同。$C_N$ 即给出整个区间的指数矩控制。下面使用已知 $C_N\le H$，$H>0$，及 $|\widehat C_j-C_j|\le H\epsilon$，$0\le\epsilon<1$。这些是同时成立的误差界，可以包含中心化误差。不假定噪声独立。$H=0$ 时所有读数都为零。

写 $D=\nu(\{0\})$。为避免简并空间中选基的任意性，必须保留整个等能块。由 #4762 第 9 节命题 4 的对角估计，

$$
 |g-\mu|^2\le (Z-1)D.
 \tag{2}
$$

事实上 $p_i=\rho_i^q/Z,\ d_i=B_{ii}/\rho_i^r$ 满足 $\sum p_i d_i=0$，$d_0=g-\mu$。对激发态用 Cauchy–Schwarz，得到 $|d_0|^2/(Z-1)\le\sum p_i |d_i|^2\le D$。$Z=1$ 时直接有 $g=\mu$。本轮讨论怎样利用有限精度读数限制 $D$。

## 2　可直接复核的上界

取 $2k\le N$，时间位置 $l=-k,\ldots,k$，反射矩阵和响应为

$$
 K_{lu}=C_{|l+u|},\qquad
 w_{-l}=w_l\in\mathbb R,\quad\sum_l w_l=1,\qquad
 F(z)=\sum_l w_l \cosh(lz/N).
$$

$K$ 是正半定矩阵，因为 $\cosh(x+y)=\cosh x\cosh y+\sinh x\sinh y$。对称权重消去双曲正弦项。令 $a_j=\sum_{|l+u|=j}w_lw_u$，同一读数只计一次。于是

$$
 D\le w^TKw=\int F(z)^2\,d\nu(z)=\sum_j a_j C_j
 \le U(w):=\sum_j a_j\widehat C_j+H\epsilon\sum_j|a_j| .
 \tag{3}
$$

实际使用时也可直接给每项不同的绝对半径。先合并相同读数总不会比使用 $\|w\|_1^2$ 更差。只需同时误差界，故可观察数据后选权重。即使 $\widehat K$ 本身不正半定，式 (3) 仍然成立。单取中心项以及 $H$ 也一直可用。若多个合格上界同时可得，取最小值。合格数据出现负的 $U$ 会与假设矛盾，须查证输入。

**定理 1，固定物理窗口的分辨能力。** 设 $0<d\le d_0<\infty$，$L=\min(N,\log(1/\epsilon))$，精确读数时 $L=N$。对下述保证只假设 $\nu$ 支持于 $\{0\}\cup[d,\infty)$，$C_N\le H$。取所有这些测度和容许误差上的最坏值。以 $H$ 为单位，记任意估计量恢复 $D$ 的最小最坏绝对误差为 $\mathcal R$。固定 $d$，当 $L\to\infty$，

$$
 \boxed{\quad \lim\frac{-\log\mathcal R}{\log L}=\frac{2d}{\pi}.\quad}
 \tag{4}
$$

即使要求输出保证不低于 $D$ 的单侧界，并限用式 (3) 的反射矩阵，也达到同一指数。对允许随格距变化的 $d$，最坏误差趋零的充要条件为 $d\log(2+L)\to\infty$。这里 $d=R\Delta$，$\Delta$ 仅要求是有非零矩阵元的不同能量之间的间隔下界。它与真空质量隙是两个条件。下界涉及任意有限维正转移和有界插入，并未证明 Wilson 族也有同样的困难。

## 3　显式构造与上界证明

取整数 $1\le n\le N/4$，$h=\lfloor N/(4n)\rfloor$。只使用位置 $l=jh$，$-n\le j\le n$，因此矩阵两侧至少保留 $(m-r)a-R/2$ 的空白。仍使用 $C_N\le H$ 控制高能量。对任意 $S>0$ 定义

$$
 \eta=\exp\big(\pi S-\tfrac35 n e^{-\pi S}\big).
$$

若 $\eta\le1/2$，存在下述实对称归一权重，满足 $\|w\|_1\le e^{10n}$，且对所有 $z\ge0$，

$$
 \left|F(z)-\frac{\cos(S\sqrt{z^2-d^2})}{\cosh(Sd)}\right|
 \le 4\eta e^{z/2}.
 \tag{5}
$$

根号为负数的平方根时，分子按幂级数读作双曲余弦。故若 $\nu((0,d])\le H b_d$，有

$$
 0\le\frac{U(w)-D}{H}
 \le 2b_d(1+4\eta)^2+
 2\big(\operatorname{sech}(Sd)+4\eta\big)^2
 +2\epsilon e^{20n}.
 \tag{6}
$$

在式 (6) 中可将 $b_d$ 取为 $\nu((0,d))/H$，因为 $z=d$ 已可使用第二项的界。证明是将 $F^2/\cosh z$ 分区估计，使用 $e^z/\cosh z\le2$。没有任何间隔信息时，式 (3) 仍是有效的上界。

**构造目标函数。** 记 $J=\operatorname{diag}(1,-1)$，$X$ 为交换两个坐标的矩阵。矩阵 $izJ+dX$ 的平方为 $(d^2-z^2)I$，所以式 (5) 中的目标等于
$\operatorname{Tr} e^{S(izJ+dX)}/(2\cosh(Sd))$。按 $dX$ 展开为有序时间积分，迹只保留偶数次交换。给定 $2p$ 次交换，时间在 $[0,S]$ 的有序单纯形上均匀，初始符号各半，令 $v$ 为符号随时间的积分。第 $p$ 项的概率为 $(Sd)^{2p}/((2p)!\cosh(Sd))$，$|v|\le S$。这就给出一个对称概率 $\gamma$，使目标为 $\int e^{ivz}d\gamma(v)$。该展开绝对收敛，也可逐次积分验证矩阵微分方程。

**插值。** 对每个固定 $z\ge0$，函数 $e^{tz-z/2}$ 在 $|\operatorname{Re}t|<1/2$ 内模不超过一。$\zeta=\tan(\pi t/2)$ 将此带域映到单位圆盘。记映射后的函数为 $f$，取

$$
 \zeta_j=\tan\frac{\pi jh}{2N},\qquad
 P(\zeta)=\prod_{j=-n}^n\frac{\zeta-\zeta_j}{1-\zeta_j\zeta},
 \qquad p_j(\zeta)=\frac{P(\zeta)}{P'(\zeta_j)(\zeta-\zeta_j)} .
$$

在节点处取连续值。沿圆内半径趋向一的圆周积分 $f(u)P(\zeta)/(P(u)(u-\zeta))$，留数定理和 $|P|=1$ 的边界值给

$$
 |f(\zeta)-\sum_j p_j(\zeta) f(\zeta_j)|\le
 \frac{|P(\zeta)|}{1-|\zeta|}.
 \tag{7}
$$

对 $t=iv$，$\zeta=i\tanh(\pi v/2)=i\tau$。各实节点模至多 $\tan(\pi/8)<1/2$。每个圆盘因子模平方与 1 的差的绝对值为
$(1-\zeta_j^2)(1-\tau^2)/(1+\zeta_j^2\tau^2)\ge(3/5)e^{-\pi S}$。
再用 $(1-|\tau|)^{-1}\le e^{\pi S}$，式 (7) 右侧至多为 $\eta$。

两节点间的圆盘距离 $|(\zeta_i-\zeta_j)/(1-\zeta_i\zeta_j)|$ 至少为 $|i-j|/(8n)$，因为 $h/N\ge1/(8n)$ 且 $\pi/(2(1+\tan^2(\pi/8)))>1$。故 $|P'(\zeta_j)|\ge(n!)^2/(8n)^{2n}\ge(8e)^{-2n}$。去掉第 $j$ 个因子后得 $|p_j|\le2(8e)^{2n}$。

以 $\widetilde w_{jh}=\int p_j(i\tanh(\pi v/2))d\gamma(v)$ 为初值。由共轭和镜面对称，它们为实数且左右相同。式 (7) 乘回 $e^{z/2}$ 并积分给未归一响应的误差至多 $\eta e^{z/2}$。在 $z=0$ 处可知总和与 1 相差至多 $\eta$。除以总和，得到式 (5) 及 $\|w\|_1\le4(2n+1)(8e)^{2n}\le e^{10n}$。理论构造只为证明存在性，有限数据的数值权重经严格归一化后可以直接代入式 (3)。

**选择次数。** 充分大的 $L$ 取 $n=\lfloor L/40\rfloor$，$S=(\log n-2\log\log n)/\pi$。此时 $\eta$ 比每个固定逆幂都小，噪声项不超过 $2\sqrt\epsilon$。在间隔假设下 $b_d=0$，式 (6) 给出

$$
 \mathcal R\le C_{d_0}
 \exp\left[-\frac{2d}{\pi}(\log L-2\log\log L)\right].
 \tag{8}
$$

常数对 $0<d\le d_0$ 一致。若只有近零权重控制，取任意 $d=d_L$ 使 $b_d\to0$ 且 $d\log L\to\infty$ 也足够。下界与精度的必要性见[第二部分](lower.md)。
