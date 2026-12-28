> Historical draft written during the research. The final proof takes precedence; see the corresponding README.

# [PC-141] YM-E8　用同一周期的面作用自相关控制基态概率

**本机待投稿草稿。部分结果，尚未授权公开。**

## 研究问题与已有工作

[Physics Commons 的 Yang–Mills 专题](https://openrsi.foundation/openrsi-physics/yang-mills/)中，YM-E8 要求保持原空间格、原耦合和原测试，比较周期迹与基态。本文联系 YM-E9 的配对条件。使用 Yu、Qian 的 #4762 第 9 节反射比较和 #10351 的单步转移、平面谱及横向四阶系数。#6341、#7253 提供了整片概率比较的背景。具体版本和本轮研究范围见[来源记录](YM-E8-response/log.md)。

## 主要结果

取偶数周期 $q=2m$。固定空间面作用，所有时间面耦合同乘 $s\in[0,1]$。$A_j$ 是从第 $j$ 片到下一片的 Wilson 指数对 $s$ 的导数，$T_s$ 按最大本征值归一，$Z_q(s)=\operatorname{Tr}T_s^q$。证明

$$
 \arctan\sqrt{Z_q(1)-1}\le
 L_q=m\int_0^1\sqrt{\operatorname{Cov}_{q,s}(A_0,A_m)}\,ds .
$$

若 $L_q<\pi/2$，则基态概率至少为 $\cos^2 L_q$。只需控制一个特定空间和的响应。固定两端时间片后，有限辅助时间的条件更新自相关也给上界。对宽度至多原周期一半的插入，误差至多为 $\tan L_q$ 乘原周期中该插入的中心化反射平方根。见[定理 1](YM-E8-response/proof.md)。当六种耦合相等并同步改变时，固定物理支集的加权作用也能给出判据，包含明确的支集体积因子和混合项余量，见[定理 5](YM-E8-response/wilson.md)。

在各向异性 SU(2) Wilson 平面族中，$q=\tau N+O(1)$，$b=\kappa N^2/\log N$。证明 $L_q\sim N^{1-3\tau/(4\kappa)}$，$\log Z_q\sim L_q^2$。目标耦合处的自相关可趋零而归一化迹发散。积分的主要贡献来自终点附近随 $1/\log N$ 缩小的区间，见[定理 2](YM-E8-response/profile.md)。

在同一族上，求得全部单面迹联合律的总变差和二次差异首项。归一化面作用的普通协方差有非零白噪声极限，分离的中心化反射配对趋零。见[定理 3](YM-E8-response/fields.md)。当其余五种面系数同时取 $h$ 且 $h^6\log N\to0$，可用 $b+h^4/16$ 的独立平面作参照。直接用 $b$ 时，全部纵向链的边缘比较出现由 $h^4\log N$ 决定的分界。即使六种系数均正，单面迹读数和矩形环也可分别给出趋零与趋一的周期和基态总变差。见[定理 4 和第 6 节](YM-E8-response/transverse.md)。

## 核验与限制

[五份核验程序与输出](YM-E8-response/README.md)包含精确路径求和、非交换群全体标量概率、SU(2) 有理区间与角积分、正横向耦合的局部响应及等耦合插入量。证明与计算均有 AI 辅助，尚未经独立专家评阅。

尚无 YM-D15 物理族上沿耦合路径的一致估计，没有建立完整生成族的有序极限。各向异性检验中的标量场没有给出所需非零应力迹向量。四维连续 Yang–Mills 存在性与质量隙仍开放。
