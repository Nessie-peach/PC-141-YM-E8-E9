> Historical draft written during the research. The final proof takes precedence; see the corresponding README.

# [PC-141] YM-E8　四维 Wilson 反射读数的耦合积分与直接测量方差

**本机待授权稿件。部分结果，尚未公开。**

在四维各向同性 SU(2) Wilson 周期格上取空间格点数 $V$，时间步数 $q=2m\ge8$，空间各边至少为 4，面指数为 $y\operatorname{ReTr}U_p/2$。令 $A_i$ 为一层全部时间面和两端各半片空间面的归一化迹和，$P=\sum A_i$，$p=\mathbb E P$，$K_l=\operatorname{Cov}(A_0,A_l)$，$d=\min(l,q-l)\ge2$。问题是怎样沿耦合路径控制同一周期上的反射读数，并区分积分离散误差和真实迹估计。与 #4762、#10349、#10351 及已有凸函数分段工作的关系见[资料定位](YM-E8-cumulant/README.md)。

**三阶响应。** 将两个切口安排在两次插入之间，按切口空间链作条件期望。由反射正性和时间平移，得到

$$
 |\kappa_3(A_0,A_l,P)|=|K_l'|
 \le \frac{12\sqrt2 V}{\sqrt{q(2d-3)}} p'(y).
$$

因此当 $d/q$ 有正下界时，全部非负耦合轴上的总变差至多为 $O(V^2)$。证明保留所有接触项。在 $0\le y\le1/8$ 上，绝对求和另给 $|K_l'|\le C V2^{-d/2}$。见[定理 1](YM-E8-cumulant/proof.md)和[定理 4](YM-E8-cumulant/scales.md)。

**分段与实际轨道。** 对长度为 $h$ 的区间 $[u,u+h]$，要求 $h[p(u+2h)-p(u-h)]\le1/4$。对每个 $b\ge1$，覆盖 $[1/8,b]$ 所需的此类分段数为 $\Theta(\sqrt{qV}(1+\log b))$。下界依靠单链 Haar 条件积分给出的 $\operatorname{Var}P\ge c qV/(1+y)^2$。在每段以 $2k+1$ 个耦合值和同时误差半径 $e$ 近似 $K_l$，可使整段误差至多为 $3e+48(6V)^2 2^{-k}$。由此能把角度积分的离散误差一致压至任意指定容差。见[定理 2、3](YM-E8-cumulant/mesh.md)和[推论 5](YM-E8-cumulant/scales.md)。该数量下界限于所给分段条件。

**直接测量的限制。** 对固定时间权重 $Q=\sum_{i<j}w_{ij}\bar A_i\bar A_j$，记 $W_2=\sum w_{ij}^2$，上划线表示按周期均值中心化。用不同时间层条件独立的时间链构造正交投影，得到对任意常数 $\alpha$，

$$
 \operatorname{Var}Q\ge cV^2 W_2/(1+y)^4,\qquad
 \operatorname{Var}[(Q-\alpha)\bar P]\ge c(q-4)V^3 W_2/(1+y)^6 .
$$

对 $y\le1/8$ 和 $\alpha=\mathbb E Q$，证明了匹配的体积幂次上界。见[定理 6](YM-E8-cumulant/variance.md)。这给出直接平均的限制，未限定条件积分方法的效率。

**核验与边界。** [四份程序和输出](YM-E8-cumulant/README.md)分别检验非交换有限群时间路径、SU(2) 单链矩及空间几何、窄峰插值和条件正交投影。证明与计算有 AI 辅助，尚未经过独立专家评阅。没有得到 YM-D15 指定族上理想积分趋零、完整重整化生成族的有序极限或四维质量隙证明。
