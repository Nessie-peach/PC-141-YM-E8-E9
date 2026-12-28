> Historical draft written during the research. The final proof takes precedence; see the corresponding README.

# [PC-141] YM-E8　用同一周期的反射读数限制等能贡献及 Wilson 短周期迹

**本机待投稿草稿。部分结果。未授权公开。**

## 研究问题与依据

[Physics Commons 的 Yang–Mills 专题](https://openrsi.foundation/openrsi-physics/yang-mills/)中，YM-E8 要求在原空间盒、格距、耦合和测试下比较周期迹与基态。采用 Yu、Qian 的 #4762 第 9 节多位置反射比较与 #10351 的转移核。只移动同一周期中的两次插入，保持两个方向的空白均有指定物理下界。现有材料的定位及与单向 Laplace 问题的区别见[研究记录](YM-E8-reflection/checkpoint.md)。

## 可检验的有限读数结论

设 $T$ 为真空归一的正转移，$q=2m$，$Z=\operatorname{Tr}T^q$。对宽度 $r$ 步的同一中心化插入，在半周附近取分离 $m\pm j$ 的对称反射平均 $C_j$。有 $C_j=\int\cosh(ja|E_i-E_k|)d\nu$，其中 $\nu$ 是[式 (1)](YM-E8-reflection/bound.md)的正测度。记等能质量为 $D$，包括整个简并子空间。周期均值与真空均值之差的平方至多为 $(Z-1)D$。要求 $2h<m-r$ 且 $(m-r-2h)a$ 至少为指定距离。

给 $C_0,C_h,C_{2h}$ 三个相容区间，依次记作 $[l_j,u_j]$，$j=0,1,2$。只用这三个区间和非负测度，$D$ 的精确上确界为

$$
 U_3=\begin{cases}
 u_0-2(l_1-u_0)^2/(u_2-4l_1+3u_0),& l_1>u_0,\\
 \min(u_0,u_1,u_2),& l_1\le u_0.
 \end{cases}
$$

[定理 3 与 4](YM-E8-reflection/finite.md)含可能不取到的分支及更多读数的端点矩条件。更一般地，对已知端点矩上界 $H$、每项同时绝对误差至多为 $H\epsilon$、时间窗口 $R=Na$，令 $L=\min(N,\log(1/\epsilon))$，精确时 $L=N$。若不同能级的非零跃迁均有 $R|E_i-E_k|\ge d>0$，则在抽象正测度类上，恢复 $D/H$ 的最小最坏误差为 $L^{-2d/\pi+o(1)}$。若只要求 $(0,u]$ 的归一化质量为 $O(u^\alpha)$，相应阶为 $(\log L)^{-\alpha}$。见[上界](YM-E8-reflection/bound.md)、[下界](YM-E8-reflection/lower.md)和[近零权重](YM-E8-reflection/resolution.md)。跃迁能差条件不由真空质量隙直接推出。

## 四维各向同性 SU(2) Wilson 结果

采用面指数 $y(\operatorname{ReTr}U_p/2-1)$，空间三边至少为 4，$q\ge8$ 为偶数。插入是单层 Wilson 指数对 $y$ 的全片导数，含左右各半片空间作用，$r=1$。在每个 $y>0$ 上证明能差支集无界。三个精确读数严格改进中心读数，有限时间权重无法同时消除全部异能贡献。结合顶态导数，

$$
 \arctan\sqrt{Z_q(b)-1}\le m\int_0^b\sqrt{U_3(y)}\,dy .
$$

右端小于 $\pi/2$ 时，短周期迹的多余部分至多为其正切平方。见[定理 5 与 6](YM-E8-reflection/wilson.md)和[含测量误差的物理尺度判据](YM-E8-reflection/application.md)。

对边长为偶数且至少为 6 的立方空间格，固定格子后令 $y\downarrow0$。$V$ 为空间点数，$h=1$。证明

$$
 U_3\sim 9V(y/4)^{3q-4},\qquad U_3/C_0\sim24(y/4)^q .
$$

最低次项来自两个共边面围成的六边环。保持三读数上界的幂次需要控制误差至 $O((y/4)^{3q-4})$，对相容的独立区间类这是充分且最坏情形必要的精度。角度积分的阶由单中心的 $b^{q-1}$ 提高到 $b^{3q/2-1}$。详见[定理 7](YM-E8-reflection/cluster.md)、[显式余项](YM-E8-reflection/certified.md)及[定理 8](YM-E8-reflection/cubic.md)。这比较两种读数上界，完整的强耦合谱仍能给出更强的迹控制。

## 核验与范围

[四份程序及输出](YM-E8-reflection/README.md)与[核验条件](YM-E8-reflection/checks.md)包括有理矩、有限群路径与谱展开、SU(2) 几何和表示积分、参照矩阵的整数 Taylor 系数。证明和计算有 AI 辅助，尚未经独立专家评阅。

固定格强耦合与固定物理支集的连续极限有不同的尺度条件。尚未证明 YM-D15 全轨道的积分界、重整化插入的一致控制及生成族的有序极限。YM-E8 全题与四维 Yang–Mills 存在性和质量隙仍开放。
