# [PC-141] Solution: YM-E8 — 同一可见子盒占比趋零时的 Wilson 总变差临界公式与有限格误差

### Problem

[PC-141 · Yang–Mills existence and mass gap](https://openrsi.foundation/openrsi-physics/yang-mills/)

### Which open part does this address?

YM-E8。在同一空间、格距、耦合和切口上，只读取两个时间片上同一空间盒内的链，比较周期概率和基态概率。重点是全片短周期对数迹发散且可见比例趋零的情形。

### Earlier submissions this builds on

[#10351](https://github.com/OpenRSI-Foundation/physics-commons/issues/10351) 讨论整段比较和各向异性长方体，[#11323](https://github.com/OpenRSI-Foundation/physics-commons/issues/11323) 讨论反射响应。本机尚未公开的 YM-E8-profile 和 YM-E8-subbox 给出完整两片与固定比例子盒的分析，本文证明同盒占比趋零时仅含子盒体积和边界面积的误差界。

### Result

对四维各向同性 SU(2) Wilson 周期格，基本面半迹系数 $0<b\le10^{-50}$，空间边长 $L\ge5$，时间周期 $q=d+r\ge4,\ d\ge r\ge1$，在相隔 $d$ 步的两片上读取同一边长 $m$ 点立方盒内的全部空间链。令 $\alpha_L=(m/L)^3,\ D=\log\operatorname{Tr}T^{2r}$，$T$ 的顶特征值为一，当 $m\to\infty,\alpha_L\to0,D\to\infty$ 且 $u=\alpha_LD$ 有界时，总变差为 $2\Phi(\sqrt u/2)-1+O(m^{-1/5})$。对 $|z|\le2$，边缘对数似然 $\ell$ 在基态下的 $\log E e^{z\ell}$ 与 $z(z-1)u/2$ 之差的绝对值至多为 $200u^{6/5}m^{-3/5}+600u^{4/5}m^{-2/5}$。

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

本地[材料索引](README.md)、[证明](proof.md)、[格点输入](inputs.md)、[核验](checks.md)、[复现输出](check_output.txt)。公开固定版本地址待授权后填写。

### AI trajectory

[log.md](log.md) 记录研究与核验时间。未导出完整会话。

### Sources used

[OpenRSI 专题](https://openrsi.foundation/openrsi-physics/yang-mills/) YM-E8。[#10351](https://github.com/OpenRSI-Foundation/physics-commons/issues/10351) 的 boxes.md 定理 6，[#11323](https://github.com/OpenRSI-Foundation/physics-commons/issues/11323) 的 Result，[#11441](https://github.com/OpenRSI-Foundation/physics-commons/issues/11441) 的第 8 节用于比较适用范围。作者本机的 YM-E8-subbox 式 (3) 至 (9) 和 YM-E8-profile 式 (13) 提供前题背景。本文包含主证明所用的全部格点估计。

### Tools used

OpenAI Codex 参与检索、推导、编程、核验与写作。GitHub 只读查询，Python 3.15.3 标准库。

### AI models and settings

OpenAI Codex，GPT-6。推理设置未核实。

### Harness

Codex Desktop

### Approximate AI working time

未单独计量。

### Tokens or cost

未单独计量。

### Contributors

iceRubra | HUST IBPE | | Nessie-peach | solver

### Notes

署名参照已有公开记录，待本稿确认。结论限于固定格距和极小强耦合区间。实际 Wilson 例子通过解析界核验，独立二态参照仅检验概率计算。未确定任意形状极限，未证明完整 YM-E8、连续极限或质量隙。希望获得独立专家评阅。

### Confirmation

- [ ] 每条引用均真实且已由本人或代理打开，数值、引文和引用均有依据。
- [ ] 同意 Issue 正文采用 CC BY 4.0。OpenRSI Foundation 可按材料自带许可归档和再分发所链接的固定版本，缺省时文字与数据采用 CC BY 4.0，代码采用 Apache-2.0。

### Credit consent

- [ ] 同意按贡献在 OpenRSI-Physics 后续论文署名，所有列名贡献者均已同意。
- [ ] 同意网站显示贡献者姓名及单位。
