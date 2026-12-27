# 基态权重任意小时的周期反射检验

**PC-141 · YM-E8　近基态判据的延伸**

在[近基态证明](proof.md)例 5 中，每种固定倍数、固定阶数的归一化插入迹都趋零，基态读数仍会振荡。这里允许每个格距测量的阶数不同。先由低阶数据选取一个有限阶数，再对同一插入测量两个高阶反射量。这样可以对近基态空间上的最大误差给出两侧界。另一种检验只比较两个格距的周期数据，连目标极限值也不必预设。

下文的阶数选择和极限判据均为数学推导，输入视为精确值。没有对统计测量的相消误差作稳定性承诺。

## 1　传播后的算子范数

沿用[式 (1) 至 (3)](proof.md) 的 $\rho_i,D,B,C_z,P_{\eta,N},U_N,U_*$。固定物理体积 $k$ 和测试，取 $L=jM$，令

$$
 T_N=(S/\Lambda_0)^M,\quad
 Y_{j,N}(z)=S^{(L-\ell)/2}C_z S^{(L-\ell)/2},\quad
 X_{j,N}(z)=Y_{j,N}(z)/\Lambda_0^L,\quad
 G_{j,N}(z)=\|X_{j,N}(z)\|_{\rm op}.
 \tag{15}
$$

在正谱空间的矩阵元上，$X_j(z)=T^{j/2}(D-zI)T^{j/2}$。乘积按左边有定义的算子理解。特别地，$X_j(z)=X_j(0)-zT^j$。假设各固定格距下 $Y_j$ 为 Hilbert–Schmidt 类，$S^{2L}$ 为迹类。为取得双向结论，另设在某一固定 $j_0$ 有

$$
 \limsup_{N\to\infty}G_{j_0,N}(0)<\infty . \tag{16}
$$

由 $\|T\|=1$，把 $0$ 换为任意固定 $z$ 也成立。此条件在第 2 节可用周期数据检验。近基态证明式 (6) 蕴含它，因为 $G_j(0)^2\le s_j H_j(0)$。这里不要求任何固定周期有统一的基态权重下界。

**定理 3。** 在式 (16) 下，

$$
 \boxed{\quad U_*(z)=\lim_{j\to\infty}\limsup_{N\to\infty}G_{j,N}(z).\quad}
 \tag{17}
$$

证明。写 $P=P_{\eta,N}$，$j\ge j_0$。有

$$
 (1-\eta)^j U_N(\eta,z)\le G_{j,N}(z)\le
 U_N(\eta,z)+2(1-\eta)^{(j-j_0)/2}G_{j_0,N}(z).
 \tag{18}
$$

左边在 $P$ 上把 $P X_j P$ 两侧的 $T^{j/2}$ 分别求逆，逆的范数至多为 $(1-\eta)^{-j/2}$。右边首先用 $\|P X_j P\|\le U_N$。其余项写成 $(I-P)X_j+P X_j(I-P)$。由

$$
 X_j=T^{(j-j_0)/2}X_{j_0}T^{(j-j_0)/2}
$$

可知每项都至少有一侧在窗口外受到抑制。式 (18) 得证。零谱分量在正间隔后为零。$G_j$ 随 $j$ 不增。先取 $N$ 的上极限。左界在固定 $j$ 下令 $\eta\downarrow0$，右界在固定 $\eta$ 下令 $j\to\infty$ 再令 $\eta\downarrow0$。由式 (16) 得式 (17)。

条件 (16) 限制窗口以外的增长。例如取 $\rho=(1,1/2)$ 与 $D=\operatorname{diag}(0,N)$。则 $U_*(0)=0$，但每个固定 $j$ 有 $G_{j,N}(0)=N2^{-j}$。若没有式 (16)，式 (18) 左界仍给出从周期检验到近基态结论的单向推论。

## 2　按低阶读数选择有限反射次数

固定 $j,N,z$，略去这些下标。设

$$
 F_n=\operatorname{Tr}[(Y^*Y)^n],\quad
 W_n=\frac{F_n}{Z_{2nL}},\quad
 P_n^{\rm tr}=\frac{Z_{4nL}}{Z_{2nL}^2},\qquad n\ge1.
 \tag{19}
$$

这里 $P_n^{\rm tr}$ 是数值，与窗口投影区分。循环移动半步传播因子即得

$$
 F_n=\operatorname{Tr}[(S^{L-\ell} C_z^* S^{L-\ell} C_z)^n].
$$

每个间隔都是整数步，恰有 $2n$ 个插入。$W_1=H_{j,N}(z)$。若 $W_1=0$，则 $Y=0$，直接取两界均为零。否则定义

$$
 \mathcal L_n=\left(P_n^{\rm tr}\frac{W_{2n}}{W_n}\right)^{1/(2n)},
 \qquad
 \mathcal U_n=\left(\frac{W_n}{P_n^{\rm tr}}\right)^{1/(2n)} .
 \tag{20}
$$

**定理 4。** 令 $d_n^Y=F_n^2/F_{2n}$、$d_n^S=1/P_n^{\rm tr}$。二者无量纲。对每个 $n$ 有

$$
 \mathcal L_n\le G\le\mathcal U_n,\qquad
 \frac{\mathcal U_n}{\mathcal L_n}
   =(d_n^Y d_n^S)^{1/(2n)}
   \le (d_1^Y d_1^S)^{1/(2n)} .
 \tag{21}
$$

证明。对正迹类算子 $K$，若 $A_n=\operatorname{Tr}K^n>0$，则 $A_{2n}/A_n\le\|K\|^n\le A_n$。对 $K=Y^*Y$ 和 $K=S^{2L}$ 分别使用，分子下界除以分母上界，分子上界除以分母下界，得到式 (20) 至 (21)。又由 Cauchy–Schwarz 不等式，$A_{m+1}/A_m$ 随 $m$ 不减，故

$$
 \frac{A_{2n+2}}{A_{2n}}\ge
 \left(\frac{A_{n+1}}{A_n}\right)^2 .
$$

这说明 $A_n^2/A_{2n}$ 随 $n$ 不增。对两个算子都适用。证明不要求 $Y$ 自伴或与 $S$ 对易。

给定相对区间宽度 $\varepsilon>0$，由 $d_1^Y d_1^S=W_1^2/[(P_1^{\rm tr})^2 W_2]$ 选

$$
 n=\max\!\left(1,\left\lceil
 \frac{\log(d_1^Y d_1^S)}{2\log(1+\varepsilon)}
 \right\rceil\right). \tag{22}
$$

可直接比较 $(1+\varepsilon)^{2n}$ 与乘积以避免对数取整误差。这样 $G\le\mathcal U_n\le(1+\varepsilon)G$。固定 $j,N$ 时 $W_n^{1/(2n)}$ 也趋于 $G$，因为它位于两界之间。对每个 $j,N$ 取 $\varepsilon=1/j$，用式 (22) 的有限 $n(j,N,z)$ 代替无穷次幂，得到

$$
 U_*(z)=\lim_{j\to\infty}\limsup_{N\to\infty}
 \mathcal U_{n(j,N,z)} . \tag{23}
$$

只检验零值时可用任意固定的有限正 $\varepsilon$。式 (23) 沿用式 (16)。式 (21) 还说明在固定 $j_0$ 用 $\varepsilon=1$ 得到的上界是否一致有界，正好检验式 (16)。本节限制的是反射次数和相对区间宽度。测量最高需长达 $4nL$ 的周期，$n$ 可随 $N$ 无界增长。

## 3　不指定共同极限值的两个格距检验

同一个 $k$ 和测试下，独立取两个格距指标 $N,N'$。各自使用原长度 $M,M'$、原切口及本身的减项。以下张量积仅用于将两套标量读数相乘，不要求两个空间有自然的向量对应。令

$$
 \Delta_{j,N,N'}=
 X_{j,N}(0)\otimes T_{N'}^j-T_N^j\otimes X_{j,N'}(0),\qquad
 b_j=\lim_{h\to\infty}\sup_{N,N'\ge h}\|\Delta_{j,N,N'}\| .
 \tag{24}
$$

**定理 5。** 在式 (16) 下，$b_j\to0$ 当且仅当存在 $z$ 使 $U_*(z)=0$。从 $b_j\to0$ 推出共同极限的方向无需式 (16)。

证明。对任意 $z$，式 (24) 同时将两个 $X(0)$ 换成 $X(z)$ 不改变差，因此 $\|\Delta\|\le G_{j,N}(z)+G_{j,N'}(z)$。由式 (17) 得第一方向。反过来，令 $d_N=D_{00,N}$。分别将两侧限制在第二个系统的一个基态上，或限制在两个系统的基态上，得到

$$
 \|\Delta_{j,N,N'}\|\ge G_{j,N}(d_{N'})\ge |d_N-d_{N'}|.
 \tag{25}
$$

若 $b_j\to0$，则 $d_N$ 为 Cauchy 序列，记极限为 $z$。再用 $G_{j,N}(z)\le\|\Delta_{j,N,N'}\|+|d_{N'}-z|$ 得 $\limsup_N G_{j,N}(z)\le b_j$。式 (18) 左界推出 $U_*(z)=0$。证明中基态值只用于论证，检验不需要测量基态。

**所需周期读数。** 写 $L'=jM'$，在式 (19) 至 (22) 中用

$$
 Y^\Delta=Y_{j,N}(0)\otimes (S')^{L'}- S^L\otimes Y_{j,N'}(0),\qquad
 Z_{2nL}^\Delta=Z_{2nL}(S) Z_{2nL'}(S')
$$

代替原始算子和配分函数。第二个正算子换为 $S^{2L}\otimes(S')^{2L'}$。其最大特征值是 $\Lambda_0^{2L}(\Lambda'_0)^{2L'}$，所以同样的证明给出 $\|\Delta\|$ 的两侧界。展开交替的 $2n$ 个因子，每个位置选择第一套的插入和第二套的空段，或相反并带负号。张量积取迹变成两个独立周期迹的乘积。每个空位仍保留完整传播长度。直接展开 $F_n^\Delta$ 有 $2^{2n}$ 项，$F_{2n}^\Delta$ 最多有 $2^{4n}$ 项。此检验需要额外的混合排列读数。有限次数不保证计算量随格距增长缓慢。

## 4　阶数为何可能随格距增长

用[例 5](proof.md) 的 $N+1$ 个能级和 $z=0$。对固定 $j$ 令 $u=4^{-jn}$。有

$$
 G=1,\qquad W_n=\frac{1+u}{1+Nu},\qquad
 d_n^Y=\frac{(1+u)^2}{1+u^2},\qquad d_n^S=\frac{(1+Nu)^2}{1+Nu^2}.
 \tag{26}
$$

若 $n=o(\log N)$，则 $Nu^2\to\infty$，$d_n^S/N\to1$，$1\le d_n^Y\le2$。故 $W_n^{1/(2n)}\to0$ 且 $\mathcal U_n/\mathcal L_n\to\infty$。相反，对固定容差，式 (22) 给出 $n=O(\log N)$。更具体地，若 $n/\log N\to\alpha>0$，直接对式 (26) 取对数得

$$
 \lim\log\frac{\mathcal U_n}{\mathcal L_n}
 =\frac{2(1-\alpha j\log4)_+-(1-2\alpha j\log4)_+}{2\alpha},
 \qquad x_+=\max(x,0). \tag{27}
$$

这里给出的对数尺度针对式 (20) 的区间和未经修正的幂次读数。它没有断言每种使用精确周期数据的方法都需要这么高的阶数。对这个例子本身，有限格距的一次均值的符号就能区分两种排列。

## 5　可核验范围

[verify_powers.rb](verify_powers.rb) 用有理数比较非正规矩阵的直接迹、已知奇异值、两个不同周期的乘积展开、零算子和双格距反例。另用 [verify_orders.py](verify_orders.py) 对式 (22)、(26) 做整数和分数运算。见 [powers_output.txt](powers_output.txt) 与 [orders_output.txt](orders_output.txt)。幂次的极限由不等式和式 (27) 给出。有限项检验不提供目标 Wilson 族上的动力学输入。

与 [#7244](https://github.com/OpenRSI-Foundation/physics-commons/issues/7244) 定理 4 的多重能级读数相比，这里使用反复插入后的最大奇异值来控制窗口内所有矩阵元。#6341 的 majority.md 第 1 节和 #7253 定理 1、3 研究原周期重复反射及热权重条件，所用资料版本列在[空间证明第 5 节](../YM-E8-spatial/proof.md)。这里允许读数的总周期和插入次数一起增长。幂和比的界是正算子的基本性质，本文给出的是在这些数据条件下的窗口判据、选阶公式及双格距检验。没有假定这些额外读数已在 YM-D15 上取得。
