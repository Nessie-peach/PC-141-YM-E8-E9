[PC-141] Solution: YM-E8 — 从连续整周期读数恢复基态观测值的阶乘误差界与匹配下界

### Problem

[PC-141 · Yang–Mills existence and mass gap](https://openrsi.foundation/openrsi-physics/#commons/p/PC-141)

### Which open part does this address?

[YM-E8](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E8/) 中由有限个整周期读数估计原观测量的基态配对，并控制其与原周期迹之差。保持空间条件、时间切口、归一化和中心化常数不变。

### Earlier submissions this builds on

沿用 #4762 第 9 节的分离反射二阶矩、#6436 的整周期配分函数比与原观测量、#7244 的有符号及非负读数条件。利用各能级概率之和为一，在基态概率有正下界时得到带插入观测量的阶乘误差界，并给出同一读数条件下的下界。

### Result

设 $p_i=\Lambda_i^M/Z_M$，$p_0\ge c>0$，$p_1/p_0\le\theta<1$，以 $M,2M,\ldots,LM$ 的精确配分函数比和同一观测量的读数为数据。对中心二阶矩至多为 1 的有符号观测量，或特征基下对角元非负且原均值至多为 1 的观测量，在 $0<c,\theta<1$ 的抽象转移算子类中，估计基态值的最优最坏绝对误差满足 $\log\mathcal E_L=-L\log L+O_{c,\theta}(L)$。证明用截断行列式的首个正根构造非负能级权重，并用同一观测矩阵与两个等谱模型证明下界。

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/Nessie-peach/PC-141-YM-E8-E9

### AI trajectory

材料中的 `log.md` 是带时间的研究与核验记录。本次未附完整会话轨迹。

### Sources used

- [YM-E8 题面](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E8/)。
- [#4762](https://github.com/OpenRSI-Foundation/physics-commons/issues/4762) 所列 Yu、Qian 的证明第 9 节式 (25) 至 (26)。
- [Titov #6436](https://github.com/OpenRSI-Foundation/physics-commons/issues/6436) 第 1 至 4 节。
- [Sun #7244](https://github.com/OpenRSI-Foundation/physics-commons/issues/7244) 第 0 节、定理 1 与 3。
- [Balka、Homa、Csordás，arXiv:2407.04478v4](https://arxiv.org/abs/2407.04478) 第 3 节式 (3.2)、第 4 节式 (4.2) 及定理 4.3。简单极值特征值的超指数估计已有文献依据。

### Tools used

OpenAI Codex 辅助检索、推导、撰写和编程。使用 Ruby 2.6.10 的有理数运算核对 14 组有限谱。

### Contributors

iceRubra | HUST IBPE | | Nessie-peach | solver

### Notes

误差界针对精确读数，常数依赖于 $c,\theta$。下界按读数个数允许不同维数。式 (16) 给出有序极限的条件判据。尚未在 YM-D15 上证明全部谱条件、插入读数收敛和原周期误差消失，也未证明 Yang–Mills 质量隙。

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
