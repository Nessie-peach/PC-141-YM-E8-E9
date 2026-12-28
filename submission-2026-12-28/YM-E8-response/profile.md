# 平面族上自相关积分的分界与所需耦合区间

PC-141 · YM-E8。此处检验[定理 1](proof.md)的新输入，已公开的平面转移谱作为参照。

## 1　可解路径

四维 SU(2) 空间周期格三边均为 $N$，时间周期 $q=2m=\tau N+O(1)$，$\tau>0$。只让 $(0,1)$ 面具有系数 $sb$，其中 $b=\kappa N^2/\log N$，$\kappa>0$。定义

$$
 B=N^2,\quad A=qN,\quad r_k(y)=I_k(y)/I_1(y),\quad r=r_2,
 \qquad u_k(s)=r_k(sb)^{A/2},\qquad u=u_2(1).
$$

在零点按连续性定义。$B$ 是平面数，$A$ 为每个平面的总面数。由 [#10351 式 (28)](https://github.com/Nessie-peach/PC-141-YM-E8-E9/blob/cb4b3640397f2fc7e4a36ebcaaabd85794a522d9/YM-E8-seams/planes.md)，单平面转移的本征向量与 $s$ 无关，单步本征值比为 $r_k(sb)^N$。因此式 (3) 的非对角项为零。令 $v(s)=(u_1(s),u_2(s),\ldots)$，$\widehat v=v/\|v\|_2$，$L_q(s)$ 表示式 (1) 积分到 $s$。直接微分得

$$
 m^2g_q(s)=B\|\widehat v'(s)\|_2^2
 =B\operatorname{Var}_{p}\!\left(\frac{A}{2}\,b\,(\log r_k)'(sb)\right),
 \qquad p_k=\frac{u_k(s)^2}{\sum_i u_i(s)^2}.
 \tag{9}
$$

各平面的层和独立，方差相加。右端导数是对 Bessel 函数自变量求导。$k=1$ 项为零。

每个 $r_k$ 非减，$r_k\le r^{k-1}$，见 [#10351 平面谱第 1 节](https://github.com/Nessie-peach/PC-141-YM-E8-E9/blob/cb4b3640397f2fc7e4a36ebcaaabd85794a522d9/YM-E8-seams/planes.md)与[式 (34) 后的积分表示](https://github.com/Nessie-peach/PC-141-YM-E8-E9/blob/cb4b3640397f2fc7e4a36ebcaaabd85794a522d9/YM-E8-seams/coupled.md)。对 $s>0$，各项可逐项求导，下面第 2 节的导数界和几何界在任何远离零的闭区间给出一致可和控制。投影到单位球面后的导数长度至多 $\|v'\|_2$，后者至多 $\sum_{k\ge2} u_k'$。积分从正数趋零，使用各项非负及单平面式 (2) 得

$$
 \arctan u_2(s)\le L_q(s)/\sqrt B
 \le\sum_{k\ge2}u_k(s)\le\frac{u_2(s)}{1-u_2(s)} .
 \tag{10}
$$

**定理 2。** 令 $D_N=3A/(4b)$。有

$$
 L_q=(1+o(1))Nu=(1+o(1))N^{1-3\tau/(4\kappa)},\qquad
 \log Z_q=(1+o(1))L_q^2 .
 \tag{11}
$$

证明使用 $r(b)=1-3/(2b)+O(b^{-2})$ 和 $A/b^2\to0$。下界为 $B\log(1+u^2)$，上界由每个独立平面分别用式 (2) 得 $-2B\log\cos(L_q/\sqrt B)$，两者均等价于 $Bu^2$。因此即使总长度超过 $\pi/2$，按独立因子使用的上界仍有正确首项。没有因子分解的系统不能套用这一步。

取 $12\mid N$，$q=N/3$。新输入 $L_q$ 在 $\kappa<1/4$、$=1/4$、$>1/4$ 时分别趋于 $0,1,\infty$。在分界上按平面相加的对数上界趋于 1，与既有的 $Z_q\to e$ 一致。这里检验的是自相关判据，原迹分界取自 #10351。

## 2　终点读数会遗漏什么

对固定 $x\ge0$，

$$
 \frac{L_q(1-x/D_N)}{L_q(1)}\longrightarrow e^{-x},\qquad
 \sqrt{g_q(1)}=(1+o(1))\,N u\frac{3N}{2b}\longrightarrow0 .
 \tag{12}
$$

第一式由式 (10) 及 $\log u_2(s)=-D_N/s+O(A/b^2)$（$s\ge1/2$）得到。归一的长度有 $1-e^{-x}$ 的比例集中于最后 $x/D_N$ 的耦合区间。只取固定的 $s<1$ 为积分终点，所得比例趋零。

对第二式，设 $R_j(y)=I_{j+1}(y)/I_j(y)$。这是密度正比于 $e^{yz}(1-z^2)^{j-1/2}$ 的均值。分部积分给 $R_j/y=\mathbb E(1-z^2)/(2j+1)$。随 $y>0$ 增加，$|z|$ 的密度比随 $|z|$ 增加，因为权重为 $\cosh(y|z|)$。故 $0\le(\log r_k)'(y)\le(k-1)/y$。对固定 $j$，将 $w=y(1-z)$ 代入积分，密度正比于 $e^{-w}w^{j-1/2}(2-w/y)^{j-1/2}$。将 $w\le y$ 部分最后一项展开至常数，余项为 $O_j(w/y)$，尾部指数小。前两矩与形状参数 $j+1/2$ 的单位率 Gamma 律相差 $O_j(1/y)$。因此

$$
 R_j=1-(j+1/2)/y+O_j(y^{-2}),\qquad
 R_j'=\operatorname{Var}z=(j+1/2)y^{-2}+O_j(y^{-3}).
$$

在式 (9) 中除去 $m^2$ 后，单层对数导数为 $Nb(\log r_k)'(b)$。$k=2$ 项等价于 $3N/(2b)$，其概率等价于 $u^2$。对任意固定 $K$，$3\le k\le K$ 项对二阶矩贡献为 $O_K((N/b)^2u^4)$。其余贡献至多 $O_K(N^2u^{2K})$。固定 $K$ 足够大使 $b^2u^{2K-2}\to0$ 即可。由于非平凡表示总概率趋零，均值的平方比二阶矩低阶。这就证明式 (12)。相同论证对 $1/2\le s\le1$ 一致，$s\le1/2$ 时另可用式 (10) 直接控制积分。

所以**单独要求目标耦合处 $g_q(1)\to0$ 不足以保证 $Z_q\to1$**。例如 $\tau=1/3,\kappa=1/2$ 时，$\sqrt{g_q(1)}\sim3(\log N)/\sqrt N$，而 $L_q\sim\sqrt N$。该反例不排除带 $m$ 因子的更强终点估计加上独立的耦合一致性条件。

## 3　独立的标量恒等式

设 $\varphi=\cos\theta$，$\sigma_b$ 为单面 Wilson 概率，$f_k(\varphi)=\chi_{k-1}(\theta)/k$。则 $\mathbb E_{\sigma_b} f_k=r_k$，$\mathbb E_{\sigma_b}(\varphi f_k)=r_k'+r r_k$。直接对两个不同面在环面上的标量边缘积分，见[式 (13)](fields.md)，其协方差是以概率 $r_k^A/\sum_i r_i^A$ 取的 $(\log r_k)'$ 的方差。在各平面上两层各有 $N$ 个面，得到 $B N^2 b^2$ 乘此方差，和式 (9) 相同。这条计算不对转移本征向量求导。
