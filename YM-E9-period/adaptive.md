# 可以自行选择下一个周期时，至少需要多少次测量

**PC-141 · YM-E8 和 YM-E9　确定性自适应取样，给定时间配对**

在[定理 6](thermal.md)中，所有允许时长的数据都可以使用。这里再限制测量次数。每次测量可根据之前的结果决定新周期，允许测量前已知观测量、转移谱、各能级重数及所有空配分函数。待确定的是观测量与各能级的相对位置。

## 1　数据与定理

固定 $1/2<c<1$、$K>1$、$C>0$ 和 $0\le\bar\delta<1$。取式 (29) 的模型和符号。原周期有 $M$ 步，一次测量选择一个 $M+j$ 步的周期，$0\le j\le L\le M$，$L\ge1$。至多测量 $B=B_M$ 次，$1\le B\le L+1$。每次可得到 $G(1+j/M)$ 的近似值，每个绝对误差不超过 $C\epsilon$，$0\le\epsilon<1$。不要求误差独立。允许重复查询。目标是 $g=\langle\Omega,Y\Omega\rangle$，用最坏绝对误差除以 $C$，对所有确定性策略取下确界，记作 $\mathcal R_M$。

写 $w=L/M$、$W=w+\delta_M$。有界矩条件是原周期的一个反射量和 $Z(1-\delta_M)\le K$，其中 $0\le\delta_M\le\bar\delta$。$\delta_M=0$ 时允许 $K=1/c$。所说的已知谱不含转移本征向量，给出整个转移矩阵将是另一个问题。

**定理 7。** 仍以 $\log(1/0)=+\infty$。则

$$
 \boxed{\displaystyle
 \mathcal R_M\to0\quad\Longleftrightarrow\quad
 B W\to\infty\quad\text{且}\quad
 \frac{W\log(1/\epsilon)}{1+\log(W/w)}\to\infty .}
 \tag{38}
$$

上界通过预先选定的时间步和显式线性估计得到，计算时不需要转移谱。下界即便进一步提供以下数据也成立。

- 两点问题中已知同一个有共同范数界的自伴插入 $F$，其周期和基态均值为零。$Y=FT^lF$，$l=\lfloor M/4\rfloor$。预先给出 $F$ 的矩阵和 $T$ 的全部特征值。
- 每个被选周期可同时读出所有整数切口的两点函数，每一项的误差仍不超过 $C\epsilon$。基态 Gram 值对应 $l=0$，相同结论也适用。
- 两个难以区分的模型在同一格距上维数相同，所有空配分函数相同，且在开始询问以前可以固定成两个模型。其维数没有对格距共同的上界。

这里已知的基本插入是 $F$。对于复合观测 $FT^lF$，未知的内部传播属于待辨认的物理系统。若只研究固定矩阵 $Y$ 的单次插入问题，可直接取 $l=0$，这时 $Y=F^2$ 也完全已知。

## 2　显式的上界算法

令 $\theta=(1-c)/c$。选择固定 $0<\kappa\le1/2$ 使 $\theta^{1-\kappa}K^\kappa\le\sqrt\theta$，例如取 $\kappa=-\log\theta/[2(\log K-\log\theta)]$。用新的半平面边界 $\alpha=1-\kappa\delta_M$。由 $\sum_{i>0}x_i\le\theta$ 和 Hölder 不等式，

$$
 \sum_{i>0}x_i^\alpha
 \le\left(\sum_{i>0} x_i\right)^{1-\kappa}
    \left(\sum_{i>0}x_i^{1-\delta_M}\right)^\kappa\le\sqrt\theta .
$$

因此在 $\operatorname{Re}z\ge\alpha$ 上 $|Z(z)|\ge1-\sqrt\theta$。又 $2\alpha-1\ge1-\delta_M$，由[式 (15)](ratios.md) 的论证，归一化函数 $G=H/Z$ 的模不超过 $A_*=C\sqrt{K/c}/(1-\sqrt\theta)$。这一处用到了严格多数。

沿用[式 (31)](thermal.md)的节点，令

$$
 n=\min\left(B-1,\lfloor L/2\rfloor,
 \left\lfloor\frac{\log(1/\epsilon)}{2\log(72W/w)}\right\rfloor\right),
 \qquad v=2+\sqrt{(n+1)W}.
$$

精确数据略去第三项。在式 (38) 的条件下 $nW\to\infty$，故只须处理 $n\ge1$。有限预算若 $n=0$，直接报告任一可用节点的读数并用式 (16) 加测量误差作界。记 $b_i(z)=(z-u_i)/(z+u_i-2\alpha)$，$P=\prod b_i$，$y_i$ 为近似读数。取

$$
 \widehat g=\sum_{i=0}^n A_i(v)y_i,\qquad
 A_i(v)=\frac{4(v-\alpha)(u_i-\alpha)}
 {(v+u_i-2\alpha)^2}
 \prod_{j\ne i}\frac{b_j(v)}{b_j(u_i)} .
 \tag{39}
$$

这组系数没有使用复数周期的测量值。其误差界为

$$
 |\widehat g-g|
 \le R\theta^{v-1}+A_*|P(v)|+C\epsilon(72W/w)^n ,
 \qquad R=C(1+c^{-1/2})/c .
 \tag{40}
$$

**证明。** 在边界为 $\operatorname{Re}z=\alpha$ 的右半圆盘内，考虑

$$
 \frac{G(z)P(v)}{P(z)}
 \frac{2(v-\alpha)}{(z-v)(z+v-2\alpha)} .
$$

各极点的留数为 $G(v)$ 和 $-A_i(v)G(u_i)$。大圆弧的积分趋零。直线段上 $|P(z)|=1$，最后一个因子的模为 $2(v-\alpha)/[(v-\alpha)^2+(\operatorname{Im}z)^2]$，沿整条直线积分等于 $2\pi$。留数定理给出精确插值误差上界 $A_*|P(v)|$。式 (39) 的第一因子至多为一，仍有 $u_i+u_j-2\alpha\le2W$，由式 (31) 的同一乘积估计得到测量误差项。再加式 (16) 即得式 (40)。

每个节点有 $2(u_i-\alpha)\ge w+2\kappa\delta_M\ge2\kappa W$，故 $|P(v)|\le\exp[-2\kappa(n+1)W/(v+2)]$。式 (40) 中三项均趋零。若单独要求某一固定的 $v>2$，式 (40) 本身仍成立。

## 3　在询问前就能固定谱与观测量

设某个子列有 $BW\le A$。对任何至多 $B$ 个不同的被询问节点 $u$，令 $\gamma=1-\delta_M$，$b=q^{-(u-\gamma)}$，$q>1$ 为稍后固定的整数。若 $b=1$ 就略去该因子。其余节点满足

$$
 \prod b\ge q^{-A},\qquad \sum (1-b)\le A\log q .
$$

用[式 (35)](thermal.md) 的因子，定义 $f_0(z)=(1-z)^4\prod B_b(z)$。常数项至少为 $q^{-A}$。还可得到与所选节点、$M$ 和策略无关的二阶导数界。记 $b_*=q^{-A}$，则

$$
 |B_b'(z)|\le\frac{2(1-b)}{b_*|1-z|^2},\qquad
 |B_b''(z)|\le\frac{4(1-b)}{b_*^{3/2}|1-z|^3}.
$$

逐项求两次导，四次因子抵消分母，剩下的和由 $\sum(1-b)$ 及其平方控制。保留全部零点时，写 $f_0=P_0Q$，其中 $P_0=(1-z)^4\prod(b-z)$、$Q=\prod(1-bz)^{-1}$。因 $Q$ 的解析半径大于一，可对 $Q$ 取充分长的 Taylor 截断，使乘回 $P_0$ 后函数及前两阶导数在闭圆盘上的误差都小于一。得到多项式 $f$，各所需根和常数项保留。

对固定 $M$，候选周期只有 $L+1$ 个。对所有可能的至多 $B$ 个节点的集合取上述多项式次数的有限最大值 $D_M$。将短多项式的高次系数补零。于是可以在任何询问发生以前给出共同的次数和系数界

$$
 f(z)=\sum_{n=0}^{D_M}a_nz^n,\qquad
 |a_0|\ge q^{-A},\qquad |a_n|\le D_* /(n+1)^2 .
 \tag{41}
$$

对 $n\ge2$ 最后一式来自 $n(n-1)|a_n|\le\sup|f''|$，头两项用函数模的共同上界。$D_*$ 与 $M$ 无关。取有限最大值只用于证明模型存在，未要求实际列出全部选点策略。

## 4　每层三个状态的转移

取 $m_0=1$，对 $1\le n\le D_M$ 取

$$
 m_n=\left\lceil\frac{\rho q^{\gamma n}}{(n+1)^2}\right\rceil,\qquad
 e_n=\lambda a_n q^{\gamma n}/m_n\quad(0\le n\le D_M).
$$

先取足够大的 $q$，再取固定的充分小的 $\rho>0$。可令

$$
 (1+2q^{-(1-\bar\delta)})
 \left(1+\rho\sum_{n\ge1}(n+1)^{-2}+\frac1{q^{1-\bar\delta}-1}\right)
 <\min(K,1/c).
 \tag{42}
$$

再选固定 $\lambda>0$ 使 $\lambda D_*\le\min(1,\rho)/2$，则 $|e_n|\le1/2$。重数与任何实际选点无关。

每层取 $m_n$ 个三维块。在共同的正交基 $a,b,h$ 上取 $F=\eta(|a\rangle\langle h|+|h\rangle\langle a|)$，其中 $\eta>0$ 固定。两个分支的转移在每块的整周期相对权重都为 $q^{-n},q^{-n-1},q^{-n-1}$。最大权重的单位特征向量取为

$$
 v_{n,\pm}=\sqrt{(1\pm e_n)/2}\,a+\sqrt{(1\mp e_n)/2}\,b .
$$

令 $P_{n,\pm}$ 为其投影，则单步转移是
$q^{-n/M}[P_{n,\pm}+q^{-1/M}(I-P_{n,\pm})]$。基本插入 $F$ 固定，$\|F\|=\eta$。所有周期的单点读数为零，基态均值也是零。$Z(u)=(1+2q^{-u})S(u)$，$S(u)=\sum_n m_n q^{-nu}$。式 (42) 同时控制 $Z(1)$ 和 $Z(\gamma)$。$n=0$ 只有一个块，故基态简单。对于 $Y=FT^lF$，第 $n$ 层各块有 $\|Y\|\le\eta^2q^{-nl/M}$。用块维数乘算子范数给出反射量上界 $3\eta^4 S(1)/Z(1)$。选择 $3\eta^4\le C^2$ 即可。

令 $t$ 为以原周期为单位的两点间距，$0\le t\le u$。设 $Q=q^{-t}+q^{-(u-t)}$。每块的翻转把 $h$ 与两种源态相连，振幅模平方分别为 $\eta^2(1\pm e_n)/2$ 及 $\eta^2(1\mp e_n)/2$。逐条路径求迹得

$$
 G_\pm(u,t)=\frac{\eta^2}{2(1+2q^{-u})}
 \left[Q+2q^{-u}\ \pm\
 (Q-2q^{-u})\frac{\lambda f(q^{-(u-\gamma)})}{S(u)}\right].
 \tag{43}
$$

故目标间距处的基态差为

$$
 |g_+-g_-|=\eta^2\lambda |a_0|q^{-l/M}\ge\eta^2\lambda q^{-A-1/4}.
 \tag{44}
$$

所有块的大小、重数、观测量及空配分函数在测试开始前已经固定。

## 5　让自适应策略得到同一组读数

用式 (43) 去掉带正负号的项作为回答。这恰好对应所有 $e_n=0$ 的真实转移，给出的全谱和 $F$ 也与该转移相容。一个确定性策略据此询问至多 $B$ 次并停止。对它询问的不同周期取第 3 节的多项式。因为根使式 (43) 中的额外项同时对所有 $t$ 为零，两个最终模型按原有策略都逐步给出同样的数据，包含相同的停止时刻。对已知的策略，这两个模型可以在它开始测量前由上述推演选定。估计至少在一边错到式 (44) 的一半，故 $BW\to\infty$ 必要。

若式 (38) 中的精度条件失败，则[定理 6 第 5 节](thermal.md)的第二种构造对整个窗口已有 $|f|\le2\epsilon$ 与常数项正下界。可将那里截断前的解析函数 $f_0$ 再乘 $(1-z)^2$。在 $0\le z\le1$ 上模不增加，常数项不变。对重复根用第 3 节的二阶导数界，对式 (36) 乘入该因子后直接求导，所得二阶导数也一致有界。两种情形可直接截断四次因子与其余解析函数的乘积，保留 $|f|\le2\epsilon$ 的条件和式 (41) 型的系数界。这里仅需要近似值。也可以在多项式已选定后再确定共同重数，因为整个窗口都能用同一对模型。

在式 (43) 中 $0\le Q-2q^{-u}\le2$ 且 $S(u)\ge1$。再令 $2\eta^2\lambda\le C$，则两个分支对任意切口都能在容许误差内共同报告中间值。它们的基态差仍有固定正下界。这证明精度条件也必要。

## 6　边界与检验

式 (38) 确定误差趋零的门槛。它没有给出所有有限预算下的最佳误差常数，也没有处理随机策略的期望风险。若 $L=\lfloor M^{3/4}\rfloor$ 且无额外短周期界，精确数据要有 $B/M^{1/4}\to\infty$。若短周期比例固定，精确数据只需 $B\to\infty$。

**系数的独立检验。** 记 $\mathcal L(f)=f(v)-\sum_i A_i(v) f(u_i)$。若 $f=1$ 或 $f(z)=1/(z+u_j-2\alpha)$，第 2 节的被积函数是有理函数，延拓后左边仅可能在 $2\alpha-v$ 有极点，因为 $1/P$ 在 $2\alpha-u_j$ 有零点。全平面有限极点的留数和为零，左侧留数为 $-P(v)^2 f(2\alpha-v)$。因此

$$
 \mathcal L(1)=P(v)^2,\qquad
 \mathcal L\!\left(\frac1{z+u_j-2\alpha}\right)=\frac{P(v)^2}{u_j-v},\qquad
 \mathcal L\!\left(\frac{z+v-2\alpha}{z+u_j-2\alpha}\right)=0 .
$$

最后一式还可以用普通 Lagrange 插值得到。将待插值函数乘以 $\prod_i(z+u_i-2\alpha)/(z+v-2\alpha)$ 后，最后一个测试成为 $n$ 次多项式，插值精确。

本机的 [YM-E10 原稿](../YM-E10/proof.md) 也使用相同询问历史，但目标、谱类、采样坐标及下界构造不同。这里固定整个转移谱和插入，改变三维块内的本征方向。适用范围限于抽象转移，不包含 Wilson 轨道或质量隙证明。见[估计系数核验](verify_estimator.py)和[自适应路径核验](verify_adaptive.rb)。
