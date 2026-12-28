# 从各时间层耦合相同的面作用自相关估计短周期迹

PC-141 · YM-E8，涉及 YM-E9。以下是本机推导。给定正的有限格距，所有周期使用相同的空间格、测度、物理单位和观测量。此处的“局域”指每项只含一个面。为控制整个迹，仍须对空间求和，并控制一段耦合区间。

## 1　只改变一种参数

取四维 SU(2) Wilson 周期格，时长 $q=2m\ge4$，空间格点数 $V$。用归一 Haar 测度，$\phi_p=\operatorname{ReTr}U_p/2$。令任意非负空间面系数保持不变，将时间面系数同时取为 $s b_i$，$0\le s\le1$，$i=1,2,3$。指数中的时间部分为 $s\sum_j A_j$，其中

$$
 a_j(x)=\sum_i b_i(\phi_{0i}(j,x)-1),\qquad A_j=\sum_x a_j(x).
$$

所有耦合与时间步数均无量纲。$A_j$ 是对 $s$ 求导所得，定义中没有额外的 $s$。不同时间层采用相同的作用。在 $s=1$ 读出待研究的系统。这里允许三种时间面系数与三种空间面系数全部相等。

记未归一转移为 $S_s$，最大特征值为 $\Lambda_s$，$T_s=S_s/\Lambda_s$，$Z_q(s)=\operatorname{Tr}T_s^q$。单步核在两端各用一半空间作用，积分步内时间链，得到乘法、规范投影和中心卷积的组合，见 [#10351 主文第 2 节](https://github.com/Nessie-peach/PC-141-YM-E8-E9/blob/cb4b3640397f2fc7e4a36ebcaaabd85794a522d9/YM-E8-seams/proof.md)。正的时间面系数给正半定卷积，零系数给常数投影。核严格为正，最大本征值简单，有限格上核和导数有界。$S_0=|w\rangle\langle w|$，$w$ 为单片空间权重的平方根。故 $Z_q(0)=1$。以下不要求体积一致的转移谱隙。

**定理 1。** 记 $G_\ell(s)=\operatorname{Cov}_{q,s}(A_0,A_\ell)$，其中两项都按同一周期测度中心化。令

$$
 g_q(s)=G_m(s)=V\sum_x\operatorname{Cov}_{q,s}(a_0(0),a_m(x)),\qquad
 L_q=m\int_0^1\sqrt{g_q(s)}\,ds .
 \tag{1}
$$

则 $g_q\ge0$，并且

$$
 \theta_q(1):=\arccos Z_q(1)^{-1/2}
 =\arctan\sqrt{Z_q(1)-1}\ \le L_q.
 \tag{2}
$$

所以当 $L_q<\pi/2$ 时，$Z_q-1\le\tan^2 L_q$，基态概率至少为 $\cos^2 L_q$，$\log Z_q\le-2\log\cos L_q$。当 $L_q\to0$ 时，最后一个上界为 $L_q^2+O(L_q^4)$。若系统为独立因子的乘积，可分别求界并将对数上界相加。对任意较长周期，由 $0\le T_1\le1$，同一迹上界仍有效。若只知 $L_q\ge\pi/2$，式 (2) 本身不给有限上界。

**证明。** 固定 $s$，写 $T=T_s$，$Z=Z_q(s)$，$D=S_s'/\Lambda_s$。单层求导给 $D$，同时对全部层求导给 $q$ 个相同项。令 $\mu=\mathbb E_{q,s}A_0$，$D_c=D-\mu T$。时间平移与反射给

$$
 \mu=Z^{-1}\operatorname{Tr}(T^{q-1}D),\qquad
 G_\ell=Z^{-1}\operatorname{Tr}(T^{\ell-1}D_c T^{q-\ell-1}D_c)
 \quad(1\le\ell<q).
 \tag{3}
$$

$D_c$ 自伴。时间层不同，式中没有二阶单层导数。谱展开的每一项均非负。取 $T$ 的本征值 $\rho_i$，顶态 $i=0$。在 $\rho_i>0$ 处令 $p_i=\rho_i^q/Z$，$d_i=(D_c)_{ii}/\rho_i$。式 (3) 保留对角项并使用 $\sum p_i d_i=0$，得

$$
 g_q\ge\sum_i p_i |d_i|^2\ge |d_0|^2/(Z-1)
 \quad(Z>1).
 \tag{4}
$$

第二步对所有激发项作 Cauchy–Schwarz。这正是 #4762 第 9 节反射比较的单层形式。顶态归一向量为 $\Omega_s$，由简单本征值求导得 $\Lambda_s'/\Lambda_s=\langle\Omega_s,D\Omega_s\rangle$。所以

$$
 (\log Z_q)'=q(\mu-\Lambda_s'/\Lambda_s)=-q d_0,
 \qquad |\theta_q'|\le m\sqrt{g_q}.
 \tag{5}
$$

只对顶态求导，激发谱允许简并和交叉。若终点 $Z_q=1$ 结论直接成立，否则从含终点的 $Z_q>1$ 区间左端按连续性积分。空间平移给式 (1)。证明也适用于满足上述核条件、秩一初值和导数插入条件的其他群。

**常数与限制。** 取两状态 $P_{ij}=1/2$，$S_s=P+s r(I-P)$，$0<r<1$。插入用每条转移权重的对数导数。$Z_q=1+(sr)^q$，$D_c$ 与 $T$ 同时对角化，只有一个激发项，式 (2) 等号成立。这个例子给一般转移矩阵的常数检验，不能证明 SU(2) 的最优常数。再取 $d$ 状态、$P_{ij}=1/d$，则所有激发项的 $d_i$ 相同，仍取等号，终点 $Z_q=1+(d-1)r^q$ 可无界。只给一个大于等于 $\pi/2$ 的长度上界无法排除这种增长。

## 2　保留一个局域观测量的辅助时间自相关

以下给出式 (1) 中的可替换上界，辅助时间 $t$ 与物理 Euclidean 时间步数分开。把周期分为两个宽 $m$ 的半段，端点为第 0 和第 $m$ 片，固定两端全部空间链 $\mathcal B$。在左半段取关于中点对称的量

$$
 H=\begin{cases}
 A_{(m-1)/2},&m\ \text{奇},\\
 (A_{m/2-1}+A_{m/2})/2,&m\ \text{偶}.
 \end{cases}
$$

右半段取反射副本。两半给定 $\mathcal B$ 后条件独立，条件均值相同。记 $H_c=H-\mathbb E H$，$P_t$ 是只更新左半段内部、固定 $\mathcal B$、保持条件分布的可逆连续时间 Markov 半群。可取每条内部链以速率 1 按条件 Haar 加权律重取。则

$$
 g_q\le
 \operatorname{Var}(\mathbb E[H\mid\mathcal B])
 \le C_q(t):=\langle H_c,P_tH_c\rangle
 \le \operatorname{Var} H,\qquad t\ge0 .
 \tag{6}
$$

奇数情形第一步为等号。偶数情形条件方差项等于 $(G_{m-1}+2G_m+G_{m+1})/4$。式 (3) 对称化后由算术几何平均得 $G_{m-1}+G_{m+1}\ge2G_m$。中间不等式使用 $C_q(t)=\|P_{t/2}H_c\|_2^2$，条件均值投影保持不变。不需要估计所有测试函数的收敛速度。

更具体地，令 $-\mathcal L$ 为半群的非负生成算子，$\nu$ 为 $H_c$ 的谱测度。对任意 $\omega>0$，

$$
 C_q(t)=\int_{[0,\infty)}e^{-ut}d\nu(u)
 \le \nu([0,\omega])+e^{-t\omega}\operatorname{Var}H .
 \tag{7}
$$

零频含固定端点能够预测的部分。若在目标序列上，有可积上界使 $m\int_0^1[\sqrt{\nu_s([0,\omega_s])}+e^{-t_s\omega_s/2}\sqrt{\operatorname{Var}_s H}]ds\to0$，就有 $Z_q\to1$。高频项允许多项式增长的方差。低频项只涉及指定的空间和，仍待获得。若只知道单个位置的预测方差，用 Cauchy–Schwarz 逐对估计一般引入 $V^2$，无法直接代替式 (1)。有限样本自相关的点估计也不能当作严格上界。

## 3　固定物理支集与重整化

在目标耦合上取时间宽度 $d\le M/2$ 的测试 $F$，沿用原有的混合系数、相减项、平移和切口。令 $Y_F$ 为宽 $d$ 的归一转移插入，$\mu_F=\mathbb E_M F$，$Y_c=Y_F-\mu_F T^d$。给定 $a,b'\ge0$ 且 $a+b'=M-2d$，定义同一周期可读的分离反射量

$$
 R_F=\operatorname{Tr}(T^aY_c^*T^{b'}Y_c)/Z_M.
$$

用 [#10351 插入证明第 2 节](https://github.com/Nessie-peach/PC-141-YM-E8-E9/blob/cb4b3640397f2fc7e4a36ebcaaabd85794a522d9/YM-E8-seams/insertions.md) 中的反射平方和，保留该量，得对任意偶数 $q\le M$ 且 $L_q<\pi/2$，

$$
 |\mathbb E_M F-\langle\Omega,Y_F\Omega\rangle|
 \le\sqrt{Z_M-1}\sqrt{R_F}\le\tan L_q\,\sqrt{R_F}.
 \tag{8}
$$

$a,b'$ 可各留正的物理长度，使两份插入不接触。这里 $d$ 可以随格距倒数增长，$R_F$ 的单位是 $|F|^2$。对原词、平移反射乘积及中心化所用的均值分别验证。若每个充分大的外层标签 $k$ 下，格距趋零时右侧趋零且周期配对有极限，则基态配对具有同一内层极限。若只知右端的内层上极限在 $k\to\infty$ 后趋零，仅能比较聚点，内层收敛还要证明。全生成族、共同相、真空唯一性和非零 OS 向量都不由式 (8) 保证。
