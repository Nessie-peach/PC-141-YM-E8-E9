# [PC-141] Solution: YM-E8 — 无界长宽比 Wilson 长方盒的有限周期判据

### Problem

[PC-141 · Yang–Mills existence and mass gap](https://openrsi.foundation/openrsi-physics/yang-mills/)

### Which open part does this address?

YM-E8。同一空间、耦合和切口下，两片仅观察同一长方盒内部空间链的周期与基态比较。

### Earlier submissions this builds on

[#10351](https://github.com/OpenRSI-Foundation/physics-commons/issues/10351) 定理 6 涉及各向异性长方体。本文沿用本机尚未公开的 YM-E8-local 的有限格似然界，在各向同性模型中用两个有限周期检验形状影响。

### Result

四维各向同性 SU(2) Wilson 半迹系数 $0<b\le10^{-50}$，周期 $d+r\ge4,d\ge r\ge1$，盒点数 $n=\prod m_i$，$u=n\log\operatorname{Tr}T^{2r}/L^3$ 保持正有限，转移顶特征值归一为一。若 $r=o(\min m_i)$，两片相距 $d$ 步时总变差为 $2\Phi(\sqrt u/2)-1+O(n^{-1/15}+\sqrt{r/\min m_i})$。三边均增长的任意长宽比下，该临界函数给出渐近值的充要条件为证明式 (5)，只用边长 $96r$ 的空间格、周期 $5r,8r$ 的至多八个辅助盒和完整两片。

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

本地 [README](README.md)、[第一段证明](reduction.md)、[定理](proof.md)、[前题输入](../YM-E8-local/inputs.md)、[前题证明](../YM-E8-local/proof.md)、[核验输出](check_output.txt)。固定公开地址待授权。

### AI trajectory

[checkpoint.md](checkpoint.md) 为选取的工作记录，未导出完整会话。

### Sources used

[OpenRSI 专题](https://openrsi.foundation/openrsi-physics/yang-mills/) YM-E8，[#10351](https://github.com/OpenRSI-Foundation/physics-commons/issues/10351) 的 boxes.md 式 (38)。本机 YM-E8-local 式 (2)、(8)、(11) 和 (A1) 至 (A7)。

### Tools used

OpenAI Codex 协助检索、推导、写作、程序与核验。GitHub 只读，Python 3 标准库。

### AI models and settings

GPT-6，推理设置未核实。

### Harness

Codex Desktop

### Approximate AI working time

未单独计量。

### Tokens or cost

未单独计量。

### Contributors

iceRubra | HUST IBPE | | Nessie-peach | solver

### Notes

署名沿用已有公开记录，待本稿确认。未证明任意短边序列均满足判据。未解决弱耦合连续极限、完整 YM-E8 或物理质量隙，尚待专家评阅。

### Confirmation

- [ ] 引用均真实且已由本人或代理打开，数值和引文均有依据。
- [ ] 同意正文采用 CC BY 4.0，允许 OpenRSI Foundation 归档及再分发固定版本，按材料自带许可，缺省文字数据 CC BY 4.0，代码 Apache-2.0。

### Credit consent

- [ ] 同意按贡献在后续论文署名，各列名者均同意。
- [ ] 同意网站显示姓名和单位。
