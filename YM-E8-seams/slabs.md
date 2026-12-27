# 直接比较整段观测的概率分布

**PC-141 · YM-E8。** 在[主文](proof.md)的模型中，周期有 $q$ 步。观测区间包含连续的 $d+1$ 片空间链及其间的 $d$ 层时间链，$0\le d\le q-1$。区间内允许任意有界可测函数，函数可以随格距改变。此文直接估计整段链变量的联合分布，可处理 $2d>q$，也可处理不光滑的观测量。

## 1　定理与条件

取 $\ell=\lfloor(q-d-1)/2\rfloor$，$r=q-d-1-\ell$，记 $D=\ell$。在 $q$ 片中给观测段前后分别留 $\ell,r$ 片，把连接末片与首片的一层时间面视作切口。在同一空间、格距、耦合下另取时间长 $Q\to\infty$ 的一列环面，$Q\ge 2q$。在每个长环面上以两处切口围出位置完全相同的 $q$ 片。假设短环面的单切口与长环面的双切口在面系数由 $b$ 变至 0 的过程中均满足主文式 (1)，共用 $C$。在长环面上可依次改变两层。常数允许依赖 $q$ 和空间大小，须对所选长环面一致。

原周期、开边界 $q$ 片以及无限时间基态在这段上的边缘概率密度分别记为 $p_q,p_{\rm op},p_\infty$，参照测度为段内 Haar 概率 $\sigma_d$。定义

$$
 h(p,p')=\|\sqrt p-\sqrt {p'}\|_{L^2(\sigma_d)},\qquad
 d_{\rm TV}(p,p')=\tfrac12\|p-p'\|_{L^1(\sigma_d)}.
$$

取主文的 $\lambda>0,J>0$，令

$$
 L(D)=\min\!\left\{\sqrt C,\
  \left(\sqrt C+\frac{1}{2\sqrt J}\right)
  e^{-\lambda D/(1+CJ)}\right\}.
$$

**定理 2。** 在上述条件下，

$$
 \boxed{\quad d_{\rm TV}(p_q,p_\infty)\le h(p_q,p_\infty)
 \le \tfrac32 b\sqrt{21V}\,L(D)=:\varepsilon_d.\quad}
 \tag{13}
$$

当 $0<b<1/6$ 且 $J<\gamma=3/2-9b$，还可在 $L(D)$ 的最小值中加上 $\sqrt\gamma\,e^{-\lambda D}/(\gamma-J)$。$b=0$ 时两分布相同。任取观测函数 $F$ 与常数 $c$，只要右端有限，

$$
 |\mathbb E_q F-\mathbb E_\infty F|
 \le \varepsilon_d\sqrt{2\big(\mathbb E_q|F-c|^2+
                  \mathbb E_\infty|F-c|^2\big)} .
 \tag{14}
$$

有界函数还可用 $2\varepsilon_d\|F-c\|_\infty$。由此在 $b,C$ 有固定上界的区间，$q-d$ 的增长快于 $\log V$ 且趋于无穷时，对整个观测段同时成立总变差收敛。式 (14) 对无统一上界的函数仍须检验两端矩。只有一个端点的二阶矩时，另见[较短观测段](insertions.md)。

## 2　消去观测函数的梯度

固定一处正在改变的切口，令 $g=A_j$。对观测段内任意实值 $F\in L^2$，证明

$$
 |\operatorname{Cov}(F,g)|\le L(D)\sqrt{\operatorname{Var}(F)}\,\|\nabla g\|_2.
 \tag{15}
$$

此处距离指圆周时间坐标。主文式 (6) 的权重改用 $w_e=\exp(\lambda\min(r_e,D))$，其中 $r_e$ 为链中点到切口所依赖链的时间坐标集的距离。截断不增大距离差，故 $J$ 不变。段内每一条链的权重都等于 $e^{\lambda D}$。令 $B_w=\sum_e w_e B_e$，$h_u=P_u g$，记 $Q_w(u)=\sum_e w_e^2\|\nabla_e h_u\|_2^2$。由主文式 (6)，

$$
 -Q_w'/2\ge\|B_w h_u\|_2^2-J Q_w,\qquad
 \int_0^\tau e^{-2Ju}\|B_w h_u\|_2^2\,du\le\|\nabla g\|_2^2/2 .
$$

令 $F_0=F-\mathbb E F$。对段外链 $e$，先对这条链作条件积分即得 $\langle F_0,B_e h_u\rangle=0$。因此

$$
 \langle F_0,Bh_u\rangle=e^{-\lambda D}\langle F_0,B_wh_u\rangle.
$$

由时间积分的 Cauchy–Schwarz 不等式，

$$
 |\langle F_0,g-P_\tau g\rangle|
 \le e^{-\lambda D}\sqrt{\frac{e^{2J\tau}-1}{4J}}
       \|F_0\|_2\|\nabla g\|_2.
$$

末项 $|\langle F_0,P_\tau g\rangle|$ 至多为
$\sqrt C\,e^{-\tau/C}\|F_0\|_2\|\nabla g\|_2$。这里仅 $g$ 需要规范不变。取 $\tau=\lambda D/(J+1/C)$ 或 0 得式 (15)。

在自足区间，[式 (10) 的加权版本](single-link.md)还给出 $\|B_wh_u\|_2^2\ge\gamma Q_w$。记 $\alpha=\gamma-J>0$，则

$$
 -Q_w'-\alpha Q_w\ge(\alpha/\gamma)\|B_w h_u\|_2^2,\qquad
 \int_0^\infty e^{\alpha u}\|B_w h_u\|_2^2 du
 \le\gamma\|\nabla g\|_2^2/\alpha .
$$

用 $\int_0^\infty e^{-\alpha u}du=1/\alpha$ 再作一次 Cauchy–Schwarz 估计，得到式 (13) 指明的附加上界。

## 3　从单切口响应到基态

设切口系数为 $sb$，段内配置为 $X$。由有限维积分求导，段内密度的对数导数为

$$
 \partial_s\log p_s(X)
 =\mathbb E_s[g-\mathbb E_sg\mid X].
$$

式 (15) 对所有段内 $L^2$ 函数成立，用上述条件均值自身作 $F$，得其 $L^2(p_s)$ 范数至多 $L(D)b\sqrt{21V}$。于是

$$
 \|\partial_s\sqrt{p_s}\|_{L^2(\sigma_d)}\le L(D)b\sqrt{21V}/2.
$$

短环面打开一次得到 $p_{\rm op}$。长环面打开两次，外侧分量积分后被归一化分母抵消，观测段分布同样为 $p_{\rm op}$。三个切口操作到观测段的距离都至少为 $D$。沿参数积分及三角不等式给出 $h(p_q,p_Q)\le\varepsilon_d$，常数独立于 $Q$。

固定当前空间盒和格距，$T^{Q-d}$ 在迹范数下趋于 $|\Omega\rangle\langle\Omega|$，因为 $T$ 迹类且顶特征值简单。段内有界可测函数 $F$ 经过内部积分定义 $Y_F$，每步用 $S/\Lambda$。对 $d=0$ 它是乘法算子，对 $d>0$ 核的绝对值至多 $\|F\|_\infty T^d(x,y)$，因此 $\|Y_F\|\le\|F\|_\infty$。由此

$$
 \mathbb E_Q F=\operatorname{Tr}(T^{Q-d}Y_F)/Z_Q
 \longrightarrow\langle\Omega,Y_F\Omega\rangle
$$

在 $\|F\|_\infty\le1$ 上一致。这里用全片空间，在端点对非规范不变函数无需增添投影，空传播自带规范平均。这给出基态边缘密度和总变差收敛。因 $h^2\le 2d_{\rm TV}$，可令 $Q\to\infty$。再由 $p-p'=(\sqrt p-\sqrt{p'})(\sqrt p+\sqrt{p'})$ 得式 (13)、(14)。

## 4　适用尺度

在 $\beta_W=1/8$ 时取 $\lambda=2\log2$，则

$$
 \varepsilon_d\le \frac{3\sqrt{126}}{11}\sqrt V\,4^{-D}.
 \tag{16}
$$

例如 $q=256,V=256^3,d=224$，左右空片数为 15、16，界小于 $1.17\times10^{-5}$。这里观测段占总步数 $7/8$。这是理论上界，未用于拟合数值数据。

若令 $C$ 随格距增大，只要式 (13) 的右端趋零，仍有总变差结论。取 $J=1/C$ 时需要控制 $b\sqrt{VC}\exp(-\lambda D/2)$。不能把有限盒中某个固定 $Q$ 的常数用到整个 $Q\to\infty$ 的比较。长观测段估计比主文单周期迹界多用到长环面的输入。
