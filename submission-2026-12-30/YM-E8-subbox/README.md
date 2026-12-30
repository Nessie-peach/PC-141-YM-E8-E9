# PC-141 · YM-E8　两端空间子盒的临界总变差

在四维各向同性 SU(2) Wilson 周期格上，**两端同盒时，临界参数乘以子盒的体积分数。两端不同盒时，乘以交集的体积分数。** 固定格距，立方空间 $V=L^3,\ L\ge5$，基本面半迹系数 $0<b\le10^{-50}$，观测两片相隔 $d$，补段 $r\le d$，$q=d+r\ge4$。仅两片盒内的空间链可见。$D=\log\operatorname{Tr}T^{2r}$，转移最大特征值为一，$\alpha_L=|A\cap B|/V$。

当 $r\to\infty$ 且 $D$ 有界时，周期与基态边缘律的总变差为 $2\Phi(\sqrt{\alpha_L D}/2)-1+o(1)$，$\Phi$ 是标准正态分布函数。若 $\liminf\alpha_L>0$，也覆盖 $D$ 无界。例子中同一盒占空间八分之一，$D\to1$ 时总变差约为 0.1403。若两片盒子完全分离，在同一临界尺度上极限为零。有限格上边界修正通常非零。

| 材料 | 核心内容 |
| --- | --- |
| [定理与证明](proof.md) | 式 (1) 至 (9)。似然归一化、单端消失阶数、跨界项、体积一致误差、临界函数 |
| [格点输入](inputs.md) | 式 (A1) 至 (A6)。转移表示、局部积分、完整端点估计与体积下界 |
| [交叉核验与反例](checks.md) | 式 (10)。直接计算共同基本面，等链数森林反例，参照模型的适用范围 |
| [研究记录](log.md) · [本地投稿草稿](issue.md) | 未对外提交。署名与许可等待本稿确认 |

## 复现

在本目录用 Python 3.15.3 标准库执行，开启断言。

~~~sh
python3 -I -B recheck.py
python3 -I -B recheck.py | diff -u check_output.txt -
~~~

[执行入口](recheck.py)依次调用[有理数界](verify_bounds.py)、[SU(2) 双份群积分与周期格几何](verify_wilson.py)、[边缘似然与临界函数参照](verify_marginal.py)。与[保存的 22 行输出](check_output.txt)逐字节一致。解析推导承担无限体积结论。有限程序核验不构成专家评阅。

## 与既有工作的关系

2026 年 12 月 29 日 15:32 上海时间，核对 [OpenRSI 专题](https://openrsi.foundation/openrsi-physics/yang-mills/) 和 OpenRSI-Foundation/openrsi-physics 的 data/yangmills.json，Git blob ba4f9fbbe59bd0c943b511b56c6ba03d1c566667。专题 84 项中 33 项开放，社区 187 条，YM-E8 仍开放。核读[七份已接受结果](../YM-E8-profile/sources.md)及各 Issue 的 Result 栏，#9182、#10348 至 #10351、#11323、#11324 均已接受，状态 AI-checked。GitHub 检索 YM-E8 和 12 月 29 日新建的 PC-141 议题。另以 SU(2) Wilson、subvolume、thermal、total variation 和 cluster expansion 等词检索公开资料。已查范围内未见同一子盒公式，未作穷尽性首创认定。

- 本机 [YM-E8-profile](../YM-E8-profile/proof.md) 式 (1) 至 (12) 和 [window.md](../YM-E8-profile/window.md) 式 (17) 处理完整空间片。当前主文式 (1)、(2) 的格点输入已在本目录给出。按整数临界位置解释 $D$ 时另用原窗口定理。两题均只在本机。
- [#10351](https://github.com/OpenRSI-Foundation/physics-commons/issues/10351) 的 [boxes.md](https://github.com/Nessie-peach/PC-141-YM-E8-E9/blob/cb4b3640397f2fc7e4a36ebcaaabd85794a522d9/YM-E8-seams/boxes.md) 定理 6 式 (38) 使用各向异性平面族、指定四维长方体及可收缩矩形环。本题耦合各向同性，边缘化后仅保留两片空间链。[#11323](https://github.com/OpenRSI-Foundation/physics-commons/issues/11323) 研究耦合积分和有限反射位置。#11324 研究抽样误差。#9182 及 #10348 至 #10350 的抽象谱与矩结论未用作格点输入。
- [#7253](https://github.com/OpenRSI-Foundation/physics-commons/issues/7253) 定理 4 式 (4.1) 针对联合密度与其边缘乘积。[#11441](https://github.com/OpenRSI-Foundation/physics-commons/issues/11441) 第 8 节比较单矩形相对误差。相关原文位置见上述来源记录。投稿字段依据 physics-commons 的 join.txt 版本 3380e558fa43817d3d7e201eba60499ca3787f97 与 submit-solution.yml 版本 adb4a7cd1446cedce725f47b89ee28efb09915e9。

## 停止位置

没有将结果推广到物理弱耦合连续极限、完整生成族或质量隙。下一候选为两片同盒且盒边长趋无穷、体积分数趋零的情形。在 $\alpha_L D$ 保持正有限而 $D\to\infty$ 时，检验能否将式 (9) 的误差限制在盒本身的体积和边界面积上。本轮未开展该题。
