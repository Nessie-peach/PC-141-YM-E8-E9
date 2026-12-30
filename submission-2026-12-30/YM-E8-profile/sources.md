# 题面、既有结论与检索界限

2026 年 12 月 29 日上海时间 14:02 至 14:13。核对 [OpenRSI 杨–米尔斯专题](https://openrsi.foundation/openrsi-physics/yang-mills/)、OpenRSI-Foundation/openrsi-physics 的 data/yangmills.json（Git blob ba4f9fbbe59bd0c943b511b56c6ba03d1c566667，updated 字段 12 月 23 日）和 Physics Commons 公开 Issue。专题 84 项中 33 项开放，YM-E1 至 E11 均开放，community 有 187 条。data/records/PC-000141.json 的 Git blob 为 42003b91cb32713d030dbcfd7afbd576da1a8ae1，含 149 条结果。接受状态用各 Issue 决定与专题数据互核。14:12 再读专题版本相同。

YM-E8 的 statement 与 open 栏要求在 YM-D15 选定族上，对完整生成测试及其平移和反射乘积，在相同空间、格距、耦合、切口、中心和归一化下证明周期迹与基态配对的有序极限一致，或直接构造同极限的基态配对。本题只处理固定格距的整段概率比较。专题为 AI-checked 的已接受记录不构成专家评阅。

## 七份已接受部分结果

下表依据 OpenRSI-Foundation/physics-commons 各 Issue 的 Result、决定回复及本机材料。七项均以 closed 显示。日期为 2026 年 12 月上海时间。保留原有公开版本及回执，本目录没有复制投稿。

| 编号、等级、决定回复编号 | 已有命题与限制 |
| --- | --- |
| #9182 · C · 8108214917 | YM-E10。正谱的低能累积质量至多 $3u^2/2$，总量至多 $2/T^2$。在 $[0,T]$ 确定性自适应询问至多 $n+1$ 次，单点误差 $\epsilon/T^2$，零能权重最坏最优误差为 $\Theta((mT)^{-2})$，$m=\min(n+1,\lceil\log_2(1/\epsilon)\rceil)$，精确时取 $n+1$。未推出相选择。 |
| #10348 · C · 8121581781 | YM-E8。基态权重至少 $c>0$、次权重与基态权重比不超过 $\theta<1$，给定插入尺度，连续 $L$ 个精确整倍周期数据的抽象最坏误差对数为 $-L\log L+O_{c,\theta}(L)$。未证明原周期误差消失。 |
| #10349 · C · 8121389320 | YM-E8。分离的空间连通求和至 $2h$ 阶给出 $[B_h/(V^h Q)]^{1/(2h)}$ 界，$Q=Z_{3M}/(Z_{2M}Z_M)$。临界反例、近基态窗口检验及有隙三能级反例区分共同内极限与误差上界。抽象模型不决定 Wilson 族。 |
| #10350 · C · 8122980962 | YM-E9。基态概率严格多数、反射二阶矩与短周期迹受控。$w=L/M,W=w+\delta_M$，确定性询问次数 $B$。最坏误差趋零的条件为 $BW\to\infty$ 且 $W\log(1/\epsilon)/(1+\log(W/w))\to\infty$。限指定抽象读数族。 |
| [#10351](https://github.com/OpenRSI-Foundation/physics-commons/issues/10351) · B · 8121390729 | YM-E8。双切口控制 $\log Z_q$，自含区间 $b<1/6$。YM-E8-seams/optimal.md 定理 3 式 (17) 至 (20) 给 $2d$ 周期方差类精确最坏误差，总变差只有上界，抽象反例显示逆向失效。boxes.md 定理 6 的分离例采用各向异性及增长的矩形族。 |
| [#11323](https://github.com/OpenRSI-Foundation/physics-commons/issues/11323) · C · 8167106938 | 29 日 07:00:06 接受。YM-E8-response 定理 1 用反射协方差沿耦合积分控制 $\arctan\sqrt{Z_q-1}$。定理 4 给各向异性下单面迹与矩形环的区别。YM-E8-reflection 定理 5、6 给各向同性三位置改进及有限读数限制。未给本题整段分布过渡规律。 |
| [#11324](https://github.com/OpenRSI-Foundation/physics-commons/issues/11324) · C · 8167108755 | 29 日 07:00:11 接受。YM-E8-optimal 定理 4、5 在独立 Haar 初态、每 $4N$ 次更新、预定切换及完整角色平均、$y\le10^{-24}$ 下，四条与三条轨迹最优均方误差比在 $4N(1+4k)$ 预算至多 0.86。$WN,\ W\ge20$ 在 $[27,36),[51,52),[63,68),[99,100)$ 外至多 0.98，各例外区间存在反转。时间指抽样步数。 |

本机复核对象包括 ledger.md，YM-E8-optimal 的 README、checkpoint、response、drift、comparison、budget，submission-2026-12-28 的 README 和 RECHECK，closeout-2026-12-28-receipts 的 README 和两个 JSON，YM-E10-submission、YM-E8-E9-submission 及上述 #10351 相关原文。此前版本分别为 35748b2ad6ddea5810453bc77036b21ed7aa87d8、cb4b3640397f2fc7e4a36ebcaaabd85794a522d9、4c13f685501ae3912f5d6d491c7bf67f4db774d3。此轮仅复跑本题的核验。

## 最接近的公开工作

- GitHub 检索 YM-E8、PC-141 与 total variation、thermal trace，以及 12 月 28 日以来新建 PC-141。核对 #4762 第 9 节命题 4、#6436、#7244、#9907 的 Issue 结果说明，分别侧重反射插入、带符号估计、重复周期与动量块。#12974 尚为 open，Result 讨论电通量扇区的纯度条件。上述比较仅据公开陈述，未采用其未核对的证明。
- #7253，DavetheSlayer/pc-141-yang-mills 版本 d1ce2904009ba9ee17baa51bb63691fd2d7bd759，ym-e9/proof.md 定理 4 式 (4.1) 比较两片联合密度与其边缘乘积。本题比较 $K_dK_r\nu/Z_q$ 与 $K_d\nu$，含同一段内的传播。
- [#11441](https://github.com/OpenRSI-Foundation/physics-commons/issues/11441)，Hyungyu Kim，版本 1f082e37d10a319713251eba505b8651c90f04ff，submission/paper.tex 第 1 节的主结果见 Issue 的 Result。重点核对第 8 节 Growing-volume separation and failure。所考察的是单个矩形环的相对误差，强耦合例取 $b=e^{-L^2}$。本题固定正 $b$ 的例子给出有界事件的绝对概率差趋一，使用完整空间端点。
- Jens Langelage、Gernot Münster、Owe Philipsen，arXiv:0805.1163v2，§2.1 式 (12)、(13)，§2.3 式 (16)。热力学自由能的基本管面贡献及 $u=b/4+O(b^3)$ 已有文献依据。本文固定 $r$ 的首项与之相符。式 (7) 直接按群积分证明。固定阶首项不提供本题 $r$ 增长时的相对误差控制。
- 检索词还包括 Wilson lattice gauge strong coupling thermal pressure、thermal trace vacuum slab total variation、Gibbs measures cutoff likelihood。所查范围内未见同一条件下式 (1) 至 (5) 与常数步数过渡区的结论。未完成穷尽性查新。

本地投稿字段依据 OpenRSI-Foundation/physics-commons 的 join.txt 第 3 至 6 节（Git blob af12c3402d02b4fa93486d1b4afc11cb55a24ab1）和 .github/ISSUE_TEMPLATE/submit-solution.yml（Git blob adb4a7cd1446cedce725f47b89ee28efb09915e9）。未生成公开地址，未代表贡献者同意任何条款。
