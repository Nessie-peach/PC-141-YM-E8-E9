# PC-141 · YM-E8　反射矩阵与有限读数精度

2026 年 12 月 27 日 20:10 至 12 月 28 日，上海时间。本机独立目录。未发布。保留[上轮草稿](../YM-E8-response-draft.md)、[四份投稿凭据](../YM-E8-E9-submission.md)和[接受凭据](../YM-E10-submission.md)，禁止重复投稿。已读[研究账本](../ledger.md)、[上轮索引](../YM-E8-response/README.md)、[等耦合式 (28) 至 (31)](../YM-E8-response/wilson.md)，检查时未见研究目录占用。

## 已核对的范围

12 月 28 日 00:43 再核对 [OpenRSI 专题](https://openrsi.foundation/openrsi-physics/yang-mills/)，共 84 项、33 项开放。YM-E1 至 YM-E11 均开放。OpenRSI-Foundation/openrsi-physics 的 data/yangmills.json 标注 2026-12-23，Git blob 58c772d5b5fe9c3fd2ed0ef8a43a88bfb413651a，社区记录 179 条。data/records/PC-000141.json 对应 42003b91cb32713d030dbcfd7afbd576da1a8ae1。核对 YM-E8 的 statement、proved、open、sofar 及 YM-E9、YM-D15 的范围。#10348 至 #10351 和 #9182 均已获接受并标为 AI-checked，等级和决定回复见[账本](../ledger.md)。本轮只研究同一周期内绕半周期对称的双向能量差，控制确定性误差和两侧最小物理距离。

在 OpenRSI-Foundation/physics-commons 的公开与关闭议题中检索 PC-141、YM-E8、reflection matrix、off-diagonal、time separations、Christoffel、reflection Gram、Hankel、spectral filter。按 12 月 27 日 20:09 及 12 月 28 日 00:43 后有更新的 PC-141 记录补查至 00:56。#10750 的 Result 栏给出带条件中心化的条带插入所产生的真空向量的逆能量矩和窗口界。那里没有直接控制两个激发能级的能差。#10792 的 Result 栏讨论 YM-D9 的参考耦合方程。未在此次范围内看到本轮三读数的首项或双向估计误差阶，不作优先权声明。

## 已有工作的定位

| 来源 | 核查位置与本轮关系 |
| --- | --- |
| Huai-Ming Yu、Qingyun Qian，#4762 | hmyuuu/OP，0a4e194404d911bc078cf221c05dbbe819e74731，problems/PC-141-YM-E8/proof.md 第 9 节命题 4 式 (25) 至 (27)。非负时间响应和平方权重已有。本轮推导在固定物理距离下增加读数误差，研究可恢复程度与四维 Wilson 的严格性。 |
| Denis Titov，#6396 | DTitovAI/physics-commons-research，a52f43490fed144f90c3a9fafe848a8954d0ee16，pc-141-ym-e5-short-time/proof.md 的 A、C。针对单向 Laplace 射线的有界变差权重和应力谱。 |
| Haoyu Sun，#7282 | DavetheSlayer/pc-141-yang-mills，3fb8c032afa003b835b4a3facbc51bdc7aeb9ac4，ym-e5/proof.md 第 2.1 至 2.2 节。单侧谱的 Chebyshev 权重与误差控制。 |
| Denis Titov，#6436、#9907 | 同一作者的上述仓库。517d3829001cbe3403d1948a1a56f2129c21dd94，pc-141-ym-e8-periodic-error/proof.md 的 Result and use 讨论变周期估计。1d16fbcf71a483918cd70c20dceef6bc61664580，pc-141-ym-e8-momentum-blocks/proof.md 的 W1 及第二部分第 2 节讨论动量与未知间隔。 |
| Haoyu Sun，#7244 | 同一作者的上述仓库，415d5588ca699ae140b2d2645f1e9839f1cbeb0d，ym-e8/proof.md 第 1 节。以周期比值矩作 Schur 补。本轮矩变量是同一周期的 $\cosh(ha|E_i-E_k|)-1$。 |
| L. N. Trefethen，Quantifying the ill-conditioning of analytic continuation | arXiv:1908.11097，第 4 节定理 4.1，式 (4.4) 至 (4.5)，PDF 第 7 页。半带上解析延拓精度的背景。式 (5) 至 (12) 在本轮独立推导。 |
| 本机 #10351 及前一轮未公开稿 | [单步转移](https://github.com/Nessie-peach/PC-141-YM-E8-E9/blob/cb4b3640397f2fc7e4a36ebcaaabd85794a522d9/YM-E8-seams/proof.md)第 2 节、[单链系数](https://github.com/Nessie-peach/PC-141-YM-E8-E9/blob/cb4b3640397f2fc7e4a36ebcaaabd85794a522d9/YM-E8-seams/planes.md)式 (28) 前、[自相关比较](../YM-E8-response/proof.md)式 (1) 至 (8)、[固定支集](../YM-E8-response/wilson.md)式 (28) 至 (31)。 |

## 本轮问题与验收条件

固定半周期可用物理宽度 $R>0$，测量 $C(t)=\int\cosh(tx)\,d\mu(x)$，$|t|\le R$，$x$ 表示两个能级差的绝对值。把 $x=0$ 的整个等能子空间保留。以 $\int\cosh(Rx)d\mu\le1$ 归一。考察每项读数误差至多 $\epsilon$、可用步数 $N=R/a$ 时，怎样用反射矩阵控制零点权重。分开陈述具有能差下界和只有近零权重界的结论。能差下界不可当作真空质量隙。

带域解析插值给出上界，两条射线之间的调和测度给出下界。两者须在固定间隔的对数首项以及幂次近零权重的上下阶一致。另用整数路径、谱展开、有限闭路和形式幂级数检验公式。运行结果和检验范围见[核验说明](checks.md)。所有保留成果见[索引](README.md)与[待投稿稿件](../YM-E8-reflection-draft.md)。未重复执行早先的研究程序。

## 不能直接使用的路线

1. 对所有不同能级用有限个时间位置作精确消除，在全片 SU(2) 导数上受无界支集阻止，见[式 (22) 至 (25)](wilson.md)。同能简并项即使时间位置增多也会保留。
2. 只增加时间读数，保持绝对精度与有效物理窗口不变，在抽象正测度类上有[式 (12)](lower.md)的限制。固定单一真空隙也不能控制两个激发能级之间的差。
3. 只在某个耦合处验证严格改进，无法控制[式 (28)](application.md)的路径积分。直接用全片变化率估计耦合区间会带来 $V^3$。固定 $h=1$ 的强耦合结论未给物理轨道上一致的时间距离和改进比例。

**下一候选。** 在保持 $ha$ 和空白距离为正的条件下，直接控制最优三位置组合随耦合的变化率。对每个区间固定权重，将导数写为两次加权插入和一次全作用的三阶连通相关。检验空间求和能否在式 (27) 中替换 $V^3$，同时控制中心化和重整化混合。失败判据为仅有两点反射界仍容许三阶连通量任意增长。尚未给出此项统一估计。
