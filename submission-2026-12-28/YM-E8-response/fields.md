# 固定物理支集的单面迹、重整化与可区分程度

PC-141 · YM-E8，涉及 YM-E9。取[平面族](profile.md)的终点 $s=1$，格距以空间边长为单位，$a_{\rm lat}=1/N$。$A=qN$，$q=\tau N+O(1)$，$b=\kappa N^2/\log N$。这里不要求 $q$ 为偶数。比较同一空间盒中原周期与基态的读数，测试只依赖各个 $(0,1)$ 面的归一化迹 $\varphi_p=\operatorname{ReTr}U_p/2$，不提供不同面之间的群方向。允许同时观察一个时间周期内的全部这类数值。

## 1　单个平面

以 $\sigma_b$ 表示密度正比于 $e^{b\varphi}(1-\varphi^2)^{1/2}$ 的单面概率，$r_k=I_k(b)/I_1(b)$，$r=r_2$，$f_k(\cos\theta)=\sin(k\theta)/(k\sin\theta)$。$\mathbb E_{\sigma_b} f_k=r_k$。在单平面中任选 $s$ 个不同面，基态的标量分布为 $\sigma_b^{\otimes s}$，原周期相对它的密度为

$$
 D_s=\frac{\displaystyle\sum_{k\ge1}r_k^{A-s}\prod_{p=1}^s f_k(\varphi_p)}
               {\displaystyle z},\qquad z=\sum_{k\ge1}r_k^A .
 \tag{13}
$$

证明可在各被测面上各乘一个光滑类函数。按 [#10351 式 (39) 的边积分](https://github.com/Nessie-peach/PC-141-YM-E8-E9/blob/cb4b3640397f2fc7e4a36ebcaaabd85794a522d9/YM-E8-seams/boxes.md)，环面上所有表示指标相同，维数总指数为零。被测面原系数 $r_k$ 换成该函数与 $f_k$ 在 $\sigma_b$ 下的乘积积分。令时间周期在固定空间和 $b$ 下趋向无穷，仅余 $k=1$，得到基态律。多项式测试的乘积确定概率。下节还证明当 $s=A$ 时对充分大的 $N$，级数在二次均方下也绝对可和，故密度陈述对一般可测事件成立。

**定理 3。** 选 $B'\sim cN^2$ 个不同平面，各取 $s\sim\alpha N^2$ 个面，$0<c\le1$，$0<\alpha\le\tau$，$s\le A$。以 $\nu$ 表示这些面在基态下的联合标量律，$D$ 为原周期相对于它的密度。记

$$
 X_N=\frac b{N^2}\sum_{\rm 所选面}(\varphi_p-r),\qquad
 \epsilon_N=\frac{N^2}{b}\,r^{A-1}
 \sim \frac{\log N}{\kappa}N^{-3\tau/(2\kappa)}.
$$

则有以下带首项的估计

$$
 \|D-1-\epsilon_N X_N\|_{L^2(\nu)}=o(\epsilon_N),\qquad
 \chi^2=\mathbb E_\nu(D-1)^2\sim\frac{3c\alpha}{2}\epsilon_N^2,\qquad
 d_{\rm TV}\sim\sqrt{\frac{3c\alpha}{4\pi}}\,\epsilon_N .
 \tag{14}
$$

这对每个固定 $\kappa,\tau>0$ 都趋零。对 $\|F_N\|_{L^2(\nu)}\le1$ 的任意标量测试，最大期望差为 $\sqrt{\chi^2}$，由归一化的 $X_N$ 渐近达到。具体地，两律下 $X_N$ 均值之差为 $(3c\alpha/2+o(1))\epsilon_N$。允许测试范数增长时，$o(1/\epsilon_N)$ 足以使期望差趋零，而 $X_N/\epsilon_N$ 给出非零极限差。

## 2　证明与无限表示的控制

写 $\sigma^2=\operatorname{Var}_{\sigma_b}\varphi=r'(b)\sim3/(2b^2)$。在一个平面上，分子减去均值后首项为 $r^{A-s}(\prod\varphi_p-r^s)$。写 $\varphi_p=r+\delta_p$。不同指标集的 $\delta$ 乘积两两正交。因此第一阶项为 $r^{A-1}\sum\delta_p$，其余项的平方范数为

$$
 r^{2A}\big[(1+\sigma^2/r^2)^s-1-s\sigma^2/r^2\big]
 =O(r^{2A}s^2/b^4).
$$

这是因为 $s/b^2\to0$。第一阶项的范数等价于 $r^A\sqrt{3s/2}/b$。

以下控制 $k\ge3$。写 $h_k=\mathbb E_{\sigma_b} f_k^2$。独立性与 $|f_k|\le1$ 给出

$$
 \left\|r_k^{A-s}\left(\prod f_k-r_k^s\right)\right\|_2
 \le\sqrt{s\operatorname{Var}_{\sigma_b}f_k}\ h_k^{(A-1)/2}.
 \tag{15}
$$

这里使用 $h_k^s-r_k^{2s}\le s(h_k-r_k^2)h_k^{s-1}$，$r_k\le\sqrt{h_k}$。对每个固定 $k$，$f_k(\varphi)$ 为多项式，$f_k(1)=1$，故方差为 $O_k(b^{-2})$。由[相邻比的展开](profile.md)，$\log r_k=-(k^2-1)/(2b)+O_k(b^{-2})$，$h_k=r_k^2+O_k(b^{-2})$。因此每个固定 $k\ge3$ 的式 (15) 为 $o(r^A\sqrt{s}/b)$。

为控制余下无穷项，用正弦和式或 SU(2) 特征标乘法得到

$$
 h_k=k^{-2}\sum_{j=0}^{k-1}(2j+1)r_{2j+1}
 \le k^{-2}\sum_{j=0}^{k-1}(2j+1)r^{2j}.
 \tag{16}
$$

当 $k\ge2$ 时，$j\ge\lceil k/2\rceil$ 的系数和至少占一半。因此 $h_k\le(1+r^k)/2\le\exp[-c_0\min(k/b,1)]$，$c_0>0$ 与 $N,k$ 无关。几何级数另给 $h_k\le C b^2/k^2$。未中心化乘积的范数至多为 $h_k^{A/2}$，中心化只会使它减小。对 $K\le k\le b$ 求和，所得上界为 $e^{-c_0 AK/(2b)}/(1-e^{-c_0 A/(2b)})$。对 $b<k\le C_1 b$ 求和为 $O(b e^{-c_0 A/2})$。取 $C_1>2\sqrt C$，余下用积分比较 $\sum_{k>C_1 b}(\sqrt C b/k)^A=O((1+b)2^{-A})$。因为 $A/b$ 与 $\log N$ 成固定正比至低阶，先取固定 $K$ 足够大便有三项合计为 $o(r^A\sqrt{s}/b)$。这也保证式 (13) 的二次均方收敛。

$z=1+O(r^A)$。合并以上结果，单平面 $D_s-1$ 与第一阶项的距离为 $o(r^A\sqrt s/b)$。对 $B'$ 个独立平面的密度作乘积展开。各平面中心化误差按平方相加，两个以上平面同时出现的项的平方和为 $O((B'sr^{2A}/b^2)^2)=O(\epsilon_N^4)$。即得式 (14) 的第一式。$X_N$ 在基态下的方差趋于 $3c\alpha/2$，得第二式。由于 $b(\varphi-r)$ 的任意固定阶绝对矩一致有界，独立和满足 Lyapunov 条件，$X_N$ 趋于均值零、方差 $3c\alpha/2$ 的正态分布。二阶矩有界保证绝对一阶矩收敛。将 $d_{\rm TV}=\mathbb E_\nu|D-1|/2$ 代入即得第三式。上确界和达到首项的测试由 Cauchy–Schwarz 与式 (14) 得到。

## 3　固定时间支集和接触项

取有限多个有界、分段连续、支集在同一基本盒内部的实值测试函数，允许固定的物理时间平移和反射，按相同位置取样。以 $x_p$ 表示面心。令

$$
 X_N(f)=\frac{b}{N^2}\sum_p f(x_p/N)(\varphi_p-r)
 \tag{17}
$$

其中 $x_p$ 按格点单位计。每个物理长度单位含 $N$ 个格点。该归一化使独立面的固定体积方差为常数量级。它只用于这个检验模型，未主张 Ward 归一化。

在基态下，每个 $j\ge2$ 阶联合累积量是 $b(\varphi-r)$ 的第 $j$ 阶累积量乘以 $N^{-2j}\sum_p\prod_i f_i(x_p/N)$。一致矩界来自[式 (12) 的积分估计](profile.md)，对任意固定次数同样成立。于是二阶极限为 $\frac32\int f_1 f_2\,d^4x$，高阶趋零，线性均值为零，全部固定阶联合矩收敛到相应的 Gaussian 白噪声矩。式 (14) 取全部面，配合固定多项式的基态二阶矩界，把所有这些结论传递到原周期。用相同相减项计算任意固定阶多项式和它的反射乘积均可。

若正时间支集及其反射在周期上分离，中心化多项式的反射配对极限为零，因为 Gaussian 极限中两组量独立。普通方差的非零极限只来自接触项。这说明该类标量只给出空的非真空 OS 测试，无法据此验证 YM-D15 的非零应力迹要求。

作为同一系统内的比较，取 $\tau=1$、$\kappa=2$，四边占比均为 $1/3$，整体平移到正时间且与反射分离。式 (14) 对全部单面迹给出总变差趋零。[#10351 式 (38)](https://github.com/Nessie-peach/PC-141-YM-E8-E9/blob/cb4b3640397f2fc7e4a36ebcaaabd85794a522d9/YM-E8-seams/boxes.md) 对长方体内全部链给出的分界为 $4/3$，只用一族可收缩矩形环即有总变差趋一。决定差别的是面与面之间的群方向信息。上述两类测试均来自真正的格点 Wilson 积分，耦合族具有各向异性。
