# PC-141 · YM-E8　同一子盒的体积分数趋零

**临界公式成立。** 在四维各向同性 SU(2) Wilson 周期格，固定格距，空间边长 $L\ge5$，基本面半迹系数 $0<b\le10^{-50}$，周期 $q=d+r\ge4,\ d\ge r\ge1$。两片相隔 $d$ 步，只读取同一立方盒内的全部空间链。设盒边长为 $m$ 点，$\alpha_L=m^3/L^3$，$D=\log\operatorname{Tr}T^{2r}$，其中 $T$ 的最大特征值为一。

当 $m\to\infty,\ \alpha_L\to0,\ D\to\infty$，$u=\alpha_LD$ 保持正有限时，周期与基态边缘律的总变差为

$$
 2\Phi(\sqrt{u}/2)-1+O(m^{-1/5}).
$$

$\Phi$ 是标准正态分布函数。误差常数只需 $u$ 的共同上界。即使 $u$ 尚无极限，也可逐项使用此式。证明不限制外部空间比子盒增长得多快。若 $u\to3$，所得极限约为 0.613524。

| 材料 | 内容 |
| --- | --- |
| [主定理与证明](proof.md) | 式 (1) 至 (9)。可见链起点、盒内边界层、归一化和有限格 Fourier 误差 |
| [Wilson 格点输入](inputs.md) | 式 (A1) 至 (A7)。按原始面次数绝对求和，完整端点估计和体积下界 |
| [独立核验与边界](checks.md) | 式 (10) 至 (12)。更换外部环面，给出固定正耦合及耦合趋零的格列，区分 Wilson 解析界与二态参照 |
| [研究记录](log.md) · [本地投稿草稿](issue.md) | 未公开，署名和许可未代表用户确认 |

## 复现

在本目录执行，Python 3.15.3 标准库，开启断言。

~~~sh
python3 -I -B recheck.py
python3 -I -B recheck.py | diff -u check_output.txt -
~~~

[执行入口](recheck.py)调用[有理数检查](verify_bounds.py)、[边界层和局部链标记](verify_geometry.py)、[参数列与二态参照](verify_scales.py)。[15 行输出](check_output.txt)重复运行一致。程序核对解析常数及有限例。未生成极大格的构型，未对连续极限作数值外推。

## 查新和既有成果

2026 年 12 月 29 日上海时间 16:00，核对 [OpenRSI 专题](https://openrsi.foundation/openrsi-physics/yang-mills/) 和 OpenRSI-Foundation/openrsi-physics 的 data/yangmills.json，Git blob ba4f9fbbe59bd0c943b511b56c6ba03d1c566667。84 项中 33 项开放，187 条社区记录。YM-E8 的目标涉及 YM-D15 规定的完整生成测试族和有序极限，仍开放。检索 Physics Commons 的 YM-E8、PC-141 与 subvolume，以及当日 07:30 UTC 以来更新的 PC-141。核对[七项接受记录](../YM-E8-profile/sources.md)，#9182、#10348 至 #10351、#11323 和 #11324 均为 AI-checked。检索范围内未见同一占比趋零结论，未作首创断言。

- 最近的直接前提是本机 [YM-E8-subbox](../YM-E8-subbox/proof.md) 式 (3) 至 (9)，其误差含全格体积及全格表面积。本文把两个端点的标记都限在同一可见盒，给出与外部体积无关的误差和有限格总变差估计。另参考本机 [YM-E8-profile](../YM-E8-profile/window.md) 式 (13) 的有限范围系数论证。此前两项均未公开。主定理所需输入已在本目录给出。
- [#10351](https://github.com/OpenRSI-Foundation/physics-commons/issues/10351) 的 [boxes.md](https://github.com/Nessie-peach/PC-141-YM-E8-E9/blob/cb4b3640397f2fc7e4a36ebcaaabd85794a522d9/YM-E8-seams/boxes.md) 定理 6 式 (38) 属于各向异性长方体。[#11323](https://github.com/OpenRSI-Foundation/physics-commons/issues/11323) 的 Result 涉及反射响应，[#11441](https://github.com/OpenRSI-Foundation/physics-commons/issues/11441) 第 8 节比较单矩形相对误差。此处处理各向同性、两端同盒边缘概率。投稿表单为 physics-commons 的 submit-solution.yml 版本 adb4a7cd1446cedce725f47b89ee28efb09915e9，join.txt 版本 3380e558fa43817d3d7e201eba60499ca3787f97。

## 停止位置

固定长宽比的长方盒也满足同一极限。若形状随尺寸变化，当前的充分条件是半表面积 $S=o(n^{4/5})$，$n$ 为盒内点数。下一候选为不满足该充分条件且三边都增长的长方盒，判定边缘对数似然方差能否仍由 $u$ 确定。尚未开展。未得到弱耦合连续极限、完整 YM-E8 或质量隙证明，尚无独立专家评阅。
