> Historical draft written during the research. The final proof takes precedence; see the corresponding README.

# PC-141 · YM-E8　镜像 Wilson 响应的初态控制与任意记录长度的风险比较

仅限本机待授权草稿。拟署名 iceRubra（HUST IBPE），推导与核验由 Codex 协助。

在四维各向同性 SU(2) 周期格上，考虑同一镜像全片协方差的耦合导数。时间周期 $q=2m\ge8$，空间每边至少为 4，共 $V$ 个空间点，$N=4qV$。固定相对切口，单层测试距切口至少一步，每半周取一次读数。独立 Haar 初态，每隔 $4N$ 次随机单链条件更新记录一次。对任意两条轨迹构成的差分乘积，使用另一条独立轨迹的时间均值作中心，完整平均所有角色。

对每个正整数 $k$，准备一个间隔，在 $4N(1+4k)$ 个单链工作单位下，当 $0\le y\le1/(600qV)$，四条轨迹各保留 $k$ 次记录的均方误差不超过三条轨迹可行最小值的 0.96 倍。起点每链及每次更新各计一个单位。时间相关由规范不变子空间上的谱界控制。共享中心的精确方差含有两次配对共用额外轨迹产生的一项。初态密度只需在首条记录处比较。

[逐链证明](YM-E8-start/local.md) · [时间二次型与共享项](YM-E8-start/risk.md) · [定理](YM-E8-start/uniform.md) · [来源与复现](YM-E8-start/README.md)。

所得区间与记录长度无关，仍依赖格点数。未给出弱耦合连续极限、全体生成测试的周期迹控制或质量隙证明。
