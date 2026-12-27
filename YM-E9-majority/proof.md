# 有限阶矩能把权重超过一半的读数定位到多准确

**PC-141 · YM-E9 的标量子问题，兼及 YM-E8 的有限周期数据**

在 [Physics Commons #7253](https://github.com/OpenRSI-Foundation/physics-commons/issues/7253) 定理 2 第一部分的紧支集条件下，有限阶矩给出随阶数倒数减小的定位误差。这里给出最坏情形的首项常数，构造同一观测量下逼近该常数的两个等谱模型。只研究其中一个有界标量测试。没有证明共同相、稠密性或目标 Wilson 族的物理能隙。

## 1　问题与结论

令 $L\ge1$ 为已知矩的最高次数，$1/2<c<1$。取支集在 $[0,1]$ 的两个概率测度 $\mu,\nu$，分别在 $x,y$ 处有至少 $c$ 的质量，且 $0$ 至 $L$ 次矩一致。定义

$$
 D_L(c)=\sup |x-y|,\qquad
 d=2\lfloor (L-1)/2\rfloor+1,\quad
 \lambda=\frac{1-c}{c},\quad
 s=\sin\left(\frac{\arcsin\lambda}{d}\right).
 \tag{1}
$$

这里 $d$ 是不超过 $L$ 的最大奇数。$D_L$ 是同一组数据所容许的两种答案之间的最大距离。若要求只报一个数且按绝对误差评价，最优最坏误差为 $D_L/2$。对每组可实现数据取可行位置上下确界的中点即得上界，任意两种相容答案给出下界。

**定理。** 当 $d\ge3$ 时，

$$
 s\le D_L(c)\le
 \min\left\{\lambda,\frac{2s}{1+s},(1+\sin(\pi/d))s\right\}.
 \tag{2}
$$

当 $d=1$ 时 $D_L(c)=\lambda$。若另外要求 $x+y=1$，所有 $L$ 下的上确界恰为 $s$。因此

$$
 \boxed{\lim_{L\to\infty} L D_L(c)=\arcsin((1-c)/c).} \tag{3}
$$

区间 $[0,B]$ 的距离和误差都乘 $B$。一般位置只确定了渐近首项，有限 $L$ 的精确值尚未由式 (2) 确定。特别地，#7253 取 $L=4m$，则 $4m D_{4m}(c)$ 趋于式 (3) 的右侧。$c=1$ 时一次矩即可确定位置。$c\downarrow1/2$ 的极限不包括 $c=1/2$ 的非唯一多数点情形。

## 2　用可以平移和缩放的奇次多项式给出上界

作仿射变换 $t\mapsto2t-1$，把支集换到 $[-1,1]$。两个目标点记为 $m-h,m+h$。此时 $h=|x-y|$，关于零同时反转后可设 $0\le m\le1-h$。从每个概率测度取出恰好 $c$ 的指定点质量。对任意次数不超过 $L$、在 $[-1,1]$ 上模不超过一的多项式 $P$，余下两个测度的总质量各为 $1-c$，所以

$$
 |P(m+h)-P(m-h)|\le2\lambda. \tag{4}
$$

取一次多项式即得 $h\le\lambda$。令

$$
 P_d(t)=\sin(d\arcsin t)=(-1)^{(d-1)/2}T_d(t).
$$

$T_d$ 是第一类 Chebyshev 多项式。$P_d$ 为奇多项式，在 $[-1,1]$ 上模不超过一。对任意

$$
 \frac{\arcsin\lambda}{d}<\alpha<\frac{\pi}{2d}
$$

都有 $\sin(d\alpha)>\lambda$。若 $h\ge(1+m)\sin\alpha$，则将 $P_d$ 作用在 $(t-m)\sin\alpha/h$ 上，变换后的自变量仍在 $[-1,1]$ 内，两个目标点给出相反的 $\sin(d\alpha)$，违反式 (4)。因此 $h\le(1+m)s\le(2-h)s$，这也给出 $m=0$ 时的精确上界。

为得到一致的首项，以下设 $d\ge3$。取

$$
 \theta_j=j\pi/d,\qquad b_j=\sin\theta_j\cos\alpha,\qquad 0\le j\le(d-1)/2.
$$

选最大满足 $b_j\le m$ 的 $j$。则 $0\le m-b_j\le\sin(\pi/d)$。这是因为相邻正弦值的差不超过第一次增量。最后一点到 1 的距离至多为 $1-\cos^2(\pi/(2d))\le\sin(\pi/d)$。若

$$
 h\ge (1+\sin(\pi/d))\sin\alpha ,
$$

置 $u=\cos\theta_j\sin\alpha/h$，就有

$$
 u(1+m)\le 1+b_j,\qquad u(1-m)\le1-b_j.
$$

第一式用 $(1+m)/(1+b_j)\le1+\sin(\pi/d)$。第二式用 $u\le1$ 及 $m\ge b_j$。故 $t\mapsto b_j+u(t-m)$ 将整个区间送入自身，又恰把两点送到 $\sin(\theta_j\pm\alpha)$。两个角均在 $[-\pi/2,\pi/2]$ 中，复合 $P_d$ 后的读数差的绝对值为 $2\sin(d\alpha)$，再次违反式 (4)。令 $\alpha$ 从上方趋于 $\arcsin(\lambda)/d$，得到式 (2) 的第三个上界。

## 3　匹配下界与严格正的等谱构造

写 $d=2r+1$。取 $P_d$ 在正半轴上的交替极值点

$$
 t_j=\sin\frac{(2j+1)\pi}{2d},\quad 0\le j\le r,\qquad
 P_d(t_j)=(-1)^j.
$$

对 $0<a\le s<t_0$，令

$$
 h_j(a)=\frac a{t_j}
 \prod_{l\ne j}\frac{a^2-t_l^2}{t_j^2-t_l^2}.
$$

任何次数不超过 $d$ 的奇多项式均可写为 $tQ(t^2)$，$\deg Q\le r$。在 $t_j^2$ 作插值，得到

$$
 P(a)=\sum_j h_j(a)P(t_j),\qquad
 \operatorname{sgn} h_j(a)=(-1)^j,\qquad
 \sum_j|h_j(a)|=P_d(a).
 \tag{5}
$$

最后一步将 $P_d$ 代入。取 $a=s$，给 $+a$ 质量 $c$，给 $-(-1)^jt_j$ 各分配 $c|h_j(a)|$。总和是 $c(1+\lambda)=1$。式 (5) 使至 $d$ 次的所有奇矩为零。将测度沿原点反射，偶矩自然相同，奇矩也相同，故至 $L$ 次矩都一致。移回 $[0,1]$ 后两个多数点距离为 $s$。这证明全部下界和式 (3)。

**所有能级权重严格为正。** 若取 $a<s$，记 $b=P_d(a)<\lambda$。给 $+a$ 质量 $c$，给 $-a$ 质量 $\delta>0$，再给 $-(-1)^jt_j$ 质量 $(c-\delta)|h_j(a)|$。只需

$$
 0<\delta<\frac{1-c-cb}{1-b}
$$

就有正的剩余质量，可均分给所有 $\pm t_j$。这样两种反射取向都在同一组 $d+3$ 个位置上具有正质量，且 $c$ 为唯一最大权重。令 $a\uparrow s$ 逼近任意精度。两模型在 $d+2$ 次已有差别，因为对奇多项式 $t\prod_{j=0}^r(t^2-t_j^2)$，其期望为 $(c-\delta)a\prod_j(a^2-t_j^2)\ne0$，反射后变号。

在固定共同基底上取 $A=\operatorname{diag}((1+t)/2)$，其中 $t$ 遍历全部符号位置。以两组概率 $p_i$ 分别构造 $S=\operatorname{diag}(p_i^{1/M})$。两组正转移等谱，空配分函数在任意相同周期都相等。$A$ 不变且与两个转移均对易，所以原周期任意时间切口的 $l$ 点读数就是 $l$ 次矩。同一数据不能把两种基态读数的距离压到式 (2) 下界以下。这里允许维数随 $L$ 增加，含插入的数据限于原周期。

**可以使插入不对易。** 先取 $c'>c$ 作上面的构造，另加一个独立的转移因子 $\operatorname{diag}(1,\xi^{1/M})$，其中 $0<\xi\le c'/c-1$。新基态概率为 $c'/(1+\xi)\ge c$。设 $X$ 交换附加的两个基向量，用

$$
 \widetilde A=\frac{A\otimes I+\epsilon I\otimes (I+X)/2}{1+\epsilon},\quad\epsilon>0.
$$

它仍在 $0$ 和 $I$ 之间，且不与转移对易。每个周期迹按因子展开后，第一系统只需至 $L$ 次矩，第二系统在两模型间相同。基态差只除以 $1+\epsilon$。先让 $a$ 逼近相应的 $s(c')$，再令 $c'\downarrow c$、$\epsilon\downarrow0$，下界仍是同一个上确界。

## 4　从非对易的原周期插入迹得到矩

本节为有限维的独立推导。假设 $S$ 正定，$0\le A\le I$ 为零步插入，$S$ 的不同特征值为 $\Lambda_e$，谱投影为 $P_e$。假设两模型等谱，且最大特征值简单，原周期基态概率至少为 $c>1/2$。令 $\mathcal R$ 是全部不同特征值比的集合，$b=|\mathcal R|$，含 1。假定 $M\ge1+(L-1)b$。可从同一周期正整数切口排除非零能量差。

对 $2\le l\le L$，独立选 $n_i\in\{1,\ldots,b\}$，$1\le i<l$。取

$$
 \frac{1}{Z_M}\operatorname{Tr}\left[
 S^{M-\sum_i n_i}A S^{n_1} A\cdots S^{n_{l-1}}A
 \right].
$$

展开谱投影。若第一段的能级为 $e$，剩余段的能级为 $e_i$，传播权重就是 $\Lambda_e^M\prod_i(\Lambda_{e_i}/\Lambda_e)^{n_i}$。令

$$
 f(x)=x\prod_{q\in\mathcal R\setminus\{1\}}\frac{x-q}{1-q}
     =\sum_{n=1}^b f_n x^n .
$$

用系数 $\prod_i f_{n_i}$ 将所有读数相加，只有 $e_i=e$ 的项留下。故获得的 $l$ 次矩为

$$
 \frac1{Z_M}\sum_e\Lambda_e^M\operatorname{Tr}_{P_e}
   \big[(P_e A P_e)^l\big].
 \tag{6}
$$

一次矩由单点读数直接给出。这些是把各能级子空间内压缩矩阵的特征值按每态概率加权后的概率矩。基态读数为该测度的一个至少占 $c$ 的点。于是只要上述格点上的周期读数相同，式 (2) 就适用。这里需要足够多的时间切口和精确数据，特征值比靠近一时系数可能很大。无统一维数或谱间隔条件时，不能直接将这个有限维插值用于连续极限。

## 5　对前一个三点问题的具体答案

取六个位置及权重如下。第二模型交换每对正负位置的权重，观测量固定为 $A=(I+\operatorname{diag} t)/2$。

| $t$ | $1/8$ | $-1/8$ | $1/2$ | $-1/2$ | $1$ | $-1$ |
| --- | --- | --- | --- | --- | --- | --- |
| 第一模型的 $12288p_i$ | 8192 | 512 | 191 | 2711 | 491 | 191 |

总质量一，基态概率 $2/3$。两个模型的原周期一次至四次读数完全相同，基态值分别为 $9/16$ 和 $7/16$。第五次读数开始不同。两个模型随格距指标交替出现时，前四阶都有格距极限，基态没有。可令 $M=N$ 并保持周期物理长度固定，正时间间隔的分配不影响这些对易迹。由此，[三能级例](../YM-E8-parity/proof.md)中三点足够区分取向的结论不能推广到一般有限维模型。

## 6　与已有结果的关系和核验

- Denis Titov，[#6341](https://github.com/OpenRSI-Foundation/physics-commons/issues/6341)，版本 ba5938d7b70adecfe60c049269c734fa6e3a7fb9，majority.md 第 2 节式 (M4) 及第 3 节。该文在格距极限后提取循环矩。这里第 4 节只处理有限谱和有限步数。
- Haoyu Sun，[#7253](https://github.com/OpenRSI-Foundation/physics-commons/issues/7253)，版本 d1ce2904009ba9ee17baa51bb63691fd2d7bd759，ym-e9/proof.md 定理 2 第 1 部分式 (2.1) 至 (2.3)。该处已经给出紧支集上 $O(1/m)$ 的上界。这里对同一标量问题给出首项常数、对应下界和等谱构造。没有把结论扩展到其无界支集版本或全部频率测试。
- [verify_majority.py](verify_majority.py) 利用有理数区间和幂矩直接计算下界并检验有限例。另用 [verify_filter.rb](verify_filter.rb) 对非对易例直接计算式 (6) 所需的所有周期迹，比较简并子空间压缩矩与逐时刻线性组合。见[构造输出](majority_output.txt)和[周期输出](filter_output.txt)。一般的上界、下界和极限来自证明。有限核验未检验 YM-D15 的假设。
