# 两处时间切口给出的周期迹和插入误差界

**Physics Commons PC-141 · YM-E8，兼及 YM-E9。** 同一空间环面、格距和耦合。下文中 $q$ 是时间步数，$V$ 是空间格点数，$b=\beta_W$ 是乘在 $\operatorname{ReTr}U_p/2-1$ 上的无量纲系数。本文证明有限格点结论。给定轨道上的弱耦合估计、连续场的构造和质量隙仍待解决。

## 1　要控制的量

取四维 SU(2) Wilson 周期格，四边长至少为 4。每个正向链变量取归一 Haar 测度，每个正方形取一个方向。记

$$
 \phi_p=\tfrac12\operatorname{ReTr}U_p,\qquad
 U=\sum_p b_p(\phi_p-1),\qquad d\mu=e^U d\sigma/\mathcal Z .
$$

原系统 $b_p=b\ge0$。单步转移为 $S$，最大特征值 $\Lambda$，$T=S/\Lambda$。设

$$
 Z_q=\operatorname{Tr}T^q,\qquad p_0(q)=1/Z_q,\qquad
 \mathcal P_q=Z_{2q}/Z_q^2 .
$$

$\mathcal Z_q=\Lambda^q Z_q$ 是原配分函数。取两层时间正方形，分别从时间 $0$ 和 $l$ 向下一片延伸，$1\le l<q$。令其耦合分别为 $sb,tb$，其余不变，$0\le s,t\le1$。记

$$
 A_j=b\sum_{p\ \text{从}\ j\ \text{延伸到}\ j+1}(\phi_p-1),\qquad
 D=\min(l,q-l)-1 .
$$

和式只含时间正方形。用非归一化 Hilbert–Schmidt 度量 $g(X,Y)=\operatorname{ReTr}(X^*Y)$。假设这族周期测度在光滑规范不变实值函数上满足

$$
 \operatorname{Var}_{s,t} f\le C\sum_e\int|\nabla_e f|^2\,d\mu_{s,t}.
 \tag{1}
$$

常数对两个参数一致，可随格距或盒子变化。此处要求改变两层面耦合，所有链变量仍然参与积分。

**定理 1。** 对 $b>0,\lambda>0$ 记

$$
 J=b\big(\cosh\lambda+2\cosh(\lambda/2)-3\big),\qquad
 H(D)=\min\left\{ C,\ (C+J^{-1})e^{-\lambda D/(1+CJ)}\right\}.
$$

则

$$
 \boxed{\quad
 0\le\log Z_q\le I_q(l):=\int_0^1\!\!\int_0^1
  \operatorname{Cov}_{s,t}(A_0,A_l)\,ds\,dt
 \le E_q:=21 b^2 V H(D).\quad}
 \tag{2}
$$

特别地，取 $l=\lfloor q/2\rfloor$，$J=1/C$，则

$$
 \lambda=2\operatorname{arcosh}\frac{\sqrt{9+2/(bC)}-1}{2},\qquad
 E_q\le42 b^2VC\, e^{-\lambda(\lfloor q/2\rfloor-1)/2}.
 \tag{3}
$$

当 $b=0$，$Z_q=1$。对 $0<b<1/6$ 可独立取 $\gamma=3/2-9b$，$C=1/\gamma$，且对 $0<J<\gamma$ 还可在 $H(D)$ 的最小值中加入 $e^{-\lambda D}/(\gamma-J)$。该区间的证明见[单链估计](single-link.md)。较大区间须另有式 (1) 的依据。

## 2　两个切口给出上界的方向

先只用转移结构。若 $W$ 为一片内空间面的权重，$w=W^{1/2}$，$P$ 为顶点规范平均投影，则 $S=wP K P w$，其中

$$
 K(x,y)=\prod_e \exp\{b(\tfrac12\operatorname{ReTr}x_e^*y_e-1)\}.
$$

这里的乘积遍历一片的正向空间链，$w$ 兼作乘法算子。时间链积分作一次顶点平均，同时规范变换保持 $K$ 不变，两次投影等效于一次。$K$ 是正半定核，因为指数的幂级数逐项是实内积的张量幂，系数非负。其特征映射的平方范数为 $K(x,x)=1$，积分给出迹类分解。夹上有界乘法和投影仍为正迹类。核严格为正，最大特征值简单，因为变号的实值极大向量取绝对值会严格增大 Rayleigh 商。相应单位向量记为 $\Omega$。非零谱在物理子空间上。这个推导也适用于紧群酉表示，以表示维数代替 2。

去掉一层时间面，核 $K$ 在这一层变为常数一，相应单步转移变为 $|w\rangle\langle w|$。因此 $n$ 片的开边界积分为

$$
 O_n=\langle w,S^{n-1}w\rangle,\qquad
 R_n=\frac{O_n}{\Lambda^n}=\frac{\langle w,T^{n-1}w\rangle}{\Lambda}.
$$

$T^0$ 取恒等，$0\le T\le1$ 给出 $R_n\ge R_{n+1}>0$。对 $F(s,t)=\log\mathcal Z(s,t)$，有限格上可在积分下求导，混合导数恰为式 (2) 的协方差。四个角上的积分依次为 $\mathcal Z_q,O_q,O_q,O_lO_{q-l}$。故

$$
 I_q(l)=\log\frac{\mathcal Z_q O_l O_{q-l}}{O_q^2}
 =\log Z_q+\log\frac{R_l}{R_q}+\log\frac{R_{q-l}}{R_q}.
 \tag{4}
$$

后两个对数均非负。这里不要求每一点的协方差非负，也不要求开边界的基态重叠有体积一致下界。式 (4) 甚至给出不需要求 $\Lambda$ 的上界。一般不能把右侧后两项省去并保留等号。

## 3　协方差的局域估计

固定一组 $(s,t)$，以下内积和范数均取该测度。记 $B_e=\nabla_e^*\nabla_e$，$B=\sum_e B_e$，$P_u=e^{-uB}$。$u$ 是辅助扩散参数，与格点时间方向分开。紧致光滑乘积流形上的椭圆算子有离散谱，规范作用保持度量和测度，故 $P_u$ 保持规范不变性。对不同链 $e,f$ 和光滑实值 $h$，两次分部积分给出

$$
 \langle B_e h,B_f h\rangle
 =\|\nabla_f\nabla_e h\|_2^2
 -\int (\nabla_e\nabla_f U)(\nabla_e h,\nabla_f h)\,d\mu .
 \tag{5}
$$

具体地，$B_f=-\Delta_f-\nabla_f U\cdot\nabla_f$，$\nabla_e$ 通过 $B_f$ 时只有漂移系数产生额外项，两个坐标的联络相互独立。设 $m_{ef}$ 为共用面数。一个 Hilbert–Schmidt 单位切向量的算子范数为 $1/\sqrt2$，因为 SU(2) 的无迹反 Hermitian 生成元有相反的两个本征值。取逆保持度量，面上另两因子为酉矩阵，故每一项混合 Hessian 的范数至多 $b/2$。式 (5) 因而至少为 $-(b/2)m_{ef}\|\nabla_e h\|_2\|\nabla_f h\|_2$。

给每条链以其中点的时间坐标，空间链为整数，时间链为半整数。令 $r_e$ 为它到 $g$ 所依赖链的时间坐标集的圆周距离，$w_e=e^{\lambda r_e}$。对 $h=P_u g$ 置 $Q(u)=\sum_e w_e^2\|\nabla_e h\|_2^2$。展开平方有

$$
 -\tfrac12 Q'(u)
 =\Big\|\sum_e w_e B_e h\Big\|_2^2
 +\sum_{e<f}(w_e-w_f)^2\langle B_e h,B_f h\rangle .
 \tag{6}
$$

用 $(w_e-w_f)^2=2w_ew_f[\cosh(\lambda(r_e-r_f))-1]$ 和 $2xy\le x^2+y^2$，右侧至少为 $-JQ$。具体地，每行的代价是 $(b/2)\sum_{f\ne e}m_{ef}[\cosh(\lambda(r_e-r_f))-1]$，上界如下。

| 链 | 参与的跨时间项 | 行上界 |
| --- | --- | --- |
| 空间链 | 两面，各有一条相距 1 的空间链和两条相距 $1/2$ 的时间链 | $b[(\cosh\lambda-1)+2(\cosh(\lambda/2)-1)]$ |
| 时间链 | 六面，各有两条相距 $1/2$ 的空间链 | $6b(\cosh(\lambda/2)-1)$ |

第一行上界较大或相等，因为 $\cosh\lambda-1\ge4(\cosh(\lambda/2)-1)$。于是 $Q(u)^{1/2}\le e^{Ju}\|\nabla g\|_2$。

若 $f,g$ 为规范不变函数，依赖链的两组时间坐标相距至少 $D$，对任意 $\tau\ge0$ 有

$$
 \operatorname{Cov}(f,g)=\int_0^\tau\!\langle\nabla f,\nabla P_u g\rangle\,du+
 \operatorname{Cov}(f,P_\tau g).
$$

积分项的绝对值至多为 $e^{-\lambda D}(e^{J\tau}-1)\|\nabla f\|_2\|\nabla g\|_2/J$。由式 (1) 与谱分解，末项至多为 $C e^{-\tau/C}\|\nabla f\|_2\|\nabla g\|_2$。取 $\tau=\lambda D/(J+1/C)$ 或 0，得

$$
 |\operatorname{Cov}(f,g)|\le H(D)\|\nabla f\|_2\|\nabla g\|_2.
 \tag{7}
$$

只为控制式 (2) 时，还可保留未估计的末项。由半群自伴性，其绝对值至多为 $\sqrt{\operatorname{Var}(P_{\tau/2}A_0)\operatorname{Var}(P_{\tau/2}A_l)}$。故两项特定的自相关上界就可代替全局谱假设。

每个 $A_j$ 涉及 $6V$ 条空间链，每条只参加一面，另有 $V$ 条时间链，每条参加六面。由于单面梯度每链至多 $b/\sqrt2$，

$$
 \|\nabla A_j\|_2^2\le (6V+36V)b^2/2=21b^2V.
$$

两组坐标恰相距 $D$。代入式 (7) 并积分即证式 (2)，解 $CJ=1$ 得式 (3)。
