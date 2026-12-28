# PC-141 · YM-E8　选题、依据与未闭合条件

2026 年 12 月 27 日，上海时间。本机工作记录。标号 # 表示 OpenRSI-Foundation/physics-commons 的投稿号。

## 公开资料和项目范围

- 19:38 至 19:40　读取[本机账本](../ledger.md)和[投稿凭据](../YM-E8-E9-submission.md)。检查项目占用时未见相关写入。#10348 至 #10351 均处于 open、needs-review，读取时各仅有一条自动回复。#9182 已关闭且有 accepted 标签，官方专题标为 C、AI-checked。沿用上轮固定版本 cb4b3640397f2fc7e4a36ebcaaabd85794a522d9，本轮未执行已有的核验程序，未改变投稿材料。
- 19:39 及 19:52　[Physics Commons 专题](https://openrsi.foundation/openrsi-physics/yang-mills/) 列出 84 项，33 项开放，YM-E1 至 YM-E11 均开放。OpenRSI-Foundation/openrsi-physics 的 data/yangmills.json 标注资料日期为 2026-12-23，本次 Git blob 为 6978c423f9d25fbe9c6620a4987ad9f4f8c00970，共 169 条 community 记录。总题 data/records/PC-000141.json 的 Git blob 为 42003b91cb32713d030dbcfd7afbd576da1a8ae1。关注节点 YM-E8、YM-E9、YM-D15 的 statement、proved、open 三栏。
- 19:39 至 19:53　在 GitHub 查询 PC-141 的公开记录，合并开放与关闭两种状态。按 14:35 以后更新、YM-E8、YM-E9、autocorrelation、short period、seam、coupling derivative、thermodynamic integration、affinity、Fisher、thermodynamic length、plaquette variance、thermal response 检索。19:52 起用 19:35 之后更新及 15:00 后的 E8、E9 再查。核对结果限于可检索正文及对应材料，并未排除其他措辞或库外文献。未主张首创。
- 直接相关的已公开材料有 #4762 的反射平方和、#6341 与 #7253 的整片比较、#10351 的两层插值及独立平面谱。另核对 #9907 的 Result 栏，讨论 $L=\lfloor b^{1/28}\rfloor$ 的局部格点窗口和动量。#9962、#9844 处理代表元与共同配对。#10063 涉及四维等耦合下单空间面相关的条件。#10540 的 Result 栏规定三维及 $R^6/b\to0$ 的外部预测窗口。#9963 研究反射距离缩小时应力测试的计数。在此次核对中未找到与本轮整条均匀耦合路径的迹估计和面迹边缘极限相同的陈述。
- #4762 的直接定位为 Huai-Ming Yu、Qingyun Qian，hmyuuu/OP 版本 0a4e194404d911bc078cf221c05dbbe819e74731，problems/PC-141-YM-E8/proof.md 第 9 节命题 4 式 (25) 至 (27) 与第 10 节。该命题允许多个时间间隔，本轮只取一个反射量，将其用于最大本征值的对数导数。#6341 的定位为 Denis Titov，DTitovAI/physics-commons-research 版本 ba5938d7b70adecfe60c049269c734fa6e3a7fb9，pc-141-ym-e9-ordered-pairings/sections.md。#7253 的定位为 Haoyu Sun，DavetheSlayer/pc-141-yang-mills 版本 d1ce2904009ba9ee17baa51bb63691fd2d7bd759，ym-e9/proof.md。后两者只用于比较研究范围。

## 本轮依据

| 内容 | 已有输入 | 本轮推导 |
| --- | --- | --- |
| 短周期迹 | #4762 第 9 节，#10351 的转移、单链强耦合及插入定义 | 顶态导数、角度界、冻结两片的自相关与低频投影，见[式 (1) 至 (8)](proof.md) |
| 平面检验 | #10351 式 (28)、(34) 及其后相邻 Bessel 比的估计 | [耦合积分的首项与集中区间](profile.md)，[全部面迹联合律与白噪声](fields.md) |
| 正横向耦合 | #10351 式 (32) 的解析圆盘、式 (33) 的局域四次项、式 (36) 的条件更新比较 | [随机排列分配对数系数、多盘比较、指数矩、中心值移动和临界总变差](transverse.md) |
| 物理时间支集 | 相同空间盒与相同目标耦合的平移不变性 | [六种面同时变化的各向同性公式和混合项判据](wilson.md) |

19:47 至 19:52　五个本轮程序分别验证路径、群元事件、SU(2) 级数与角积分、局部圆柱响应和带空间作用的等耦合公式。运行参数、接受条件、结果与限制见[核验说明](checks.md)。独立计算不等同于独立专家审阅。

19:55　从 HEPB 目录运行 ruby tmp/pc-141/verify_response_references.rb。对 10 份文档检查了 173 处本机引用，覆盖本轮研究目录的 18 份材料。式 (1) 至 (31) 各出现一次。五个程序共 27 行输出，重新执行后与留存文本逐字节相同。项目内原有各研究目录未写入新文件。

## 失败路线和下一候选

- 只给端点自相关趋零，缺少随格点数增长的时间因子和耦合区间估计。[式 (12)](profile.md)给出反例。只给固定辅助时间的高频衰减也无法控制式 (7) 中的零频和低频权重。
- 直接用 $b$ 的独立模型近似有横向相互作用时的全部纵向链，在 $h^4\log N$ 不趋零时可有常数量级的误差。定理 4 只在 $h^6\log N\to0$ 下证明使用 $b_*$ 的结论。没有控制固定非零 $h$ 或增长的相等系数。
- 单面迹的白噪声矩只给接触贡献。不能从普通方差或这类测试的极限推出非零 OS 向量。对实际 YM-D15，仍缺沿物理路径的反射矩阵上界、Ward 归一化、生成族和有序极限。
- **首选 YM-E8**　沿各向同性耦合路径，考察能否用不同时间位置同一面和的线性组合，在总权重固定时消去若干非对角谱项。定量目标是以周期反射矩阵给出带误差的最小上界，同时限制系数范数与最小物理反射距离，检验能否对格距一致。须与 #4762 第 9 节的无限精度加权判据区分。
- **另一个候选**　计算横向对数六阶项中与单面线性项独立的环贡献，检验 $h^6\log N$ 达常数时仅移动 $b$ 能否描述全部纵向链。检验量可选相邻两面乘积的规范不变迹及其与单面作用的正交分量。
