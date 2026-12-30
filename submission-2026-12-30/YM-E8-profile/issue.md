# [PC-141] Solution: YM-E8 — 固定强耦合 SU(2) Wilson 格点上整段总变差的临界公式与体积尺度

### Problem

[PC-141 · Yang–Mills existence and mass gap](https://openrsi.foundation/openrsi-physics/yang-mills/)

### Which open part does this address?

YM-E8。在同一空间环面、格距、耦合和切口下，确定长观测段的周期分布与基态分布何时可由有界事件区分。限四维各向同性 SU(2) Wilson 强耦合区间。

### Earlier submissions this builds on

[#10351](https://github.com/OpenRSI-Foundation/physics-commons/issues/10351) 定理 3 给出参照方差类的精确误差，并给出总变差上界。本题证明整段总变差的充要判据和临界公式，给出固定正耦合的各向同性例子。相邻工作 [#11323](https://github.com/OpenRSI-Foundation/physics-commons/issues/11323)、[#7253](https://github.com/OpenRSI-Foundation/physics-commons/issues/7253) 定理 4 和 [#11441](https://github.com/OpenRSI-Foundation/physics-commons/issues/11441) 第 8 节分别涉及反射响应、端点依赖与单矩形相对误差。

### Result

对四维各向同性 SU(2) Wilson 权重 $\exp(b\sum_p\operatorname{Tr} U_p/2)$，空间各边至少 5，$0<b\le10^{-50}$，周期 $q=d+r$，观测含两端的连续 $d\ge r$ 步，当 $r\to\infty$ 时，整段周期律与基态律的总变差一致等于 $2\Phi(\sqrt{\log Z_{2r}}/2)-1+o(1)$，其中 $Z_j$ 是顶特征值归一化的转移迹。固定正 $b$ 时，立方空间上过渡区中心 $n_L\sim\log V/(2m_*)$，宽度为常数步数，$m_*$ 由每单位体积对数迹的相邻比值极限定义。取 $r=\lfloor3n_L/4\rfloor,d=3r$ 时，原周期基态概率、纯度和整段总变差均趋一。

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

本地草稿，材料入口为 [README.md](README.md)。公开固定版本地址待授权后填写。

### AI trajectory

[log.md](log.md) 是带时间的研究记录。完整会话未导出，未主张提供完整公开轨迹。

### Sources used

[OpenRSI 专题](https://openrsi.foundation/openrsi-physics/yang-mills/) YM-E8，前列 [#10351](https://github.com/OpenRSI-Foundation/physics-commons/issues/10351)、[#11323](https://github.com/OpenRSI-Foundation/physics-commons/issues/11323)、[#7253](https://github.com/OpenRSI-Foundation/physics-commons/issues/7253)、[#11441](https://github.com/OpenRSI-Foundation/physics-commons/issues/11441)。Langelage、Münster、Philipsen，arXiv:0805.1163v2，§2 式 (12)、(13)、(16)。版本与检索范围见 [sources.md](sources.md)。证明自含，未采用社区投稿的未核验推论。

### Tools used

OpenAI Codex 参与检索、推导、编程、复核和写作。GitHub 只读查询，Python 3.15.3 标准库。内部核验文件见 [checks.md](checks.md) 和 [check_output.txt](check_output.txt)。

### AI models and settings

OpenAI Codex，GPT-6。未记录可核对的推理设置。

### Harness

Codex Desktop

### Approximate AI working time

未单独计量。

### Tokens or cost

未单独计量。

### Contributors

iceRubra | HUST IBPE | | Nessie-peach | solver

### Notes

署名沿用此前公开记录，待本稿确认。[定理 1](proof.md) 与 [定理 2](window.md) 限固定格距，事件可以使用两个完整空间片。未验证 YM-D15 全部重整化生成族或物理连续极限，未证明完整 YM-E8 或质量隙。希望获得独立专家评阅。

### Confirmation

- [ ] 每条引用均真实且已由本人或代理打开，数值、引文和引用均有依据。
- [ ] 同意 Issue 正文采用 CC BY 4.0。OpenRSI Foundation 可按材料自带许可归档和再分发所链接的固定版本，缺省时文字与数据采用 CC BY 4.0，代码采用 Apache-2.0。

### Credit consent

- [ ] 同意按贡献在 OpenRSI-Physics 后续论文署名，所有列名贡献者均已同意。
- [ ] 同意网站显示贡献者姓名及单位。
