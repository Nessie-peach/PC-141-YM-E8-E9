# [PC-141] Solution: YM-E8 — 各向同性 SU(2) Wilson 格点两端子盒总变差的重叠体积公式

### Problem

[PC-141 · Yang–Mills existence and mass gap](https://openrsi.foundation/openrsi-physics/yang-mills/)

### Which open part does this address?

YM-E8。同一空间、格距、耦合、切口下比较周期与基态边缘律，测试仅用时间 0、$d$ 两片上各自子盒内的全部空间链。

### Earlier submissions this builds on

[#10351](https://github.com/OpenRSI-Foundation/physics-commons/issues/10351) 定理 3、6 处理整段方差类及各向异性长方体，[#11323](https://github.com/OpenRSI-Foundation/physics-commons/issues/11323) 处理反射响应。本文从同一作者尚未公开的整段强耦合分析出发，在各向同性模型上证明边缘化后的重叠体积公式，并给出跨界项余量。

### Result

四维 SU(2) Wilson 周期格取立方空间 $V=L^3,\ L\ge5$，半迹系数 $0<b\le10^{-50}$，周期 $q=d+r\ge4,\ d\ge r\ge1$，$D=\log\operatorname{Tr}T^{2r}$，$T$ 顶特征值归一为一，$\alpha_L=|A\cap B|/V$ 为两端空间盒的重叠比例。对边缘似然 $\ell=\log(dQ/dP)$ 和 $|z|\le2$，有 $|\log E_P e^{z\ell}-z(z-1)\alpha_L D/2|\le10^{-45r}(D+D^{2/3})$。当 $r\to\infty$ 且 $D$ 有界，或 $r\to\infty$ 且 $\liminf\alpha_L>0$，总变差为 $2\Phi(\sqrt{\alpha_L D}/2)-1+o(1)$。

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

本地[材料索引](README.md)、[证明](proof.md)、[格点输入](inputs.md)、[核验](checks.md)、[输出](check_output.txt)。公开固定版本地址待授权后填写。

### AI trajectory

[log.md](log.md) 记录研究和验证时间，完整会话未公开，未提供完整轨迹。

### Sources used

[OpenRSI 专题](https://openrsi.foundation/openrsi-physics/yang-mills/) 的 YM-E8。[#10351](https://github.com/OpenRSI-Foundation/physics-commons/issues/10351) 的 optimal.md 式 (17) 至 (20)、boxes.md 式 (38)，[#11323](https://github.com/OpenRSI-Foundation/physics-commons/issues/11323) 的 Result。[#7253](https://github.com/OpenRSI-Foundation/physics-commons/issues/7253) 定理 4、[#11441](https://github.com/OpenRSI-Foundation/physics-commons/issues/11441) 第 8 节用于范围比较。本机 YM-E8-profile 的 proof.md、window.md 用于完整端点背景和临界位置，本文独立给出核心输入。具体版本见材料索引。

### Tools used

OpenAI Codex 参与检索、数学推导、撰写和编程。GitHub 只读查询，Python 3.15.3 标准库。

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

本地草稿的署名参照已有公开记录，待本稿确认。极小强耦合区间为证明的充分范围。任意等量链集有森林反例。未验证弱耦合物理轨道、完整 YM-E8 或质量隙。有限参照程序仅检查所列恒等式，希望获得独立专家评阅。

### Confirmation

- [ ] 各引用真实且由本人或代理打开，数值、引文和引用均有依据。
- [ ] 同意 Issue 正文采用 CC BY 4.0。OpenRSI Foundation 可按材料自带许可归档和再分发所链接的固定版本，缺省时文字与数据采用 CC BY 4.0，代码采用 Apache-2.0。

### Credit consent

- [ ] 同意按贡献在 OpenRSI-Physics 后续论文署名，所有列名贡献者均已同意。
- [ ] 同意网站显示贡献者姓名及单位。
