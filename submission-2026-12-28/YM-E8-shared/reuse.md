# 能否省去第三份切口

PC-141 · YM-E8。沿用[共享估计](identity.md)的记号。本节要求各批独立，$M\ge2$。每一批内的条件抽样可以有相关性，只需[式 (2)](identity.md)的期望成立且各批同律。这里仅比较估计同一个 $D$ 的方法。

## 1　排除自身的一项修正

将第 $i$ 批前两份切口的 $H,P$ 在 $l$ 个位置上分别平均，记为 $H_i,P_i$。令 $L_i$ 为该批两份左半周作用各自平均后再取两者均值，$Y_i=L_i-\nu$。定义

$$
 T_-=\frac1M\sum_i\left[H_i-2P_i\frac{\sum_{j\ne i}Y_j}{M-1}\right].
 \tag{15}
$$

$\nu$ 逐批消去，因此只需累计 $P_i,L_i,P_iL_i$ 和 $H_i+2\nu P_i$ 的和。用所有批次直接代替排除自身的均值会带来期望误差 $-2\operatorname{Cov}(P_i,Y_i)/M$。相邻 Markov 记录即使排除自身也可能有此类问题，不能直接套用。

令 $h=\operatorname{Var}H_i$，$p_l=\operatorname{Var}P_i$，$z_l=2\operatorname{Var}Y_i$，$d_0=\operatorname{Cov}(P_i,Y_i)$，$e_0=\operatorname{Cov}(H_i,Y_i)$，$b=2K$。取第三份时令其与单份左组同律。则

$$
 \begin{aligned}
 M\operatorname{Var}T_c &= h+4b^2 z_l+4p_l z_l/M,\\
 M\operatorname{Var}T_- &= h+2b^2 z_l-4b e_0+
 \frac{4}{M-1}\left(\tfrac12 p_l z_l+d_0^2\right).
 \end{aligned}\tag{16}
$$

**证明。** 第一行由[式 (4)](identity.md)。第二行将 $P_i=b+(P_i-b)$ 代入。一次项为 $H_i-2bY_i$ 的平均。二次项为对所有有序异指标的 $(P_i-b)Y_j$ 求平均再乘 $-2$。它均值为零，给定任一批取条件均值仍为零，故与一次项正交。二次项的平方只留下相同有序对及顺序相反的一对，分别给出 $p_l z_l/2$ 和 $d_0^2$。因此 $\mathbb ET_-=D$，且得到第二行。两行相减即可作等批次判据，$e_0$ 的符号不能由这项代数运算确定。若以半周路径计价，固定总数 $B$，应分别代入 $M_c=\lfloor B/(2r+3l)\rfloor$ 与 $M_-=\lfloor B/(2r+2l)\rfloor$。两者都至少为 2 时可直接比较。整批取整无需近似。

**全耦合下界和强耦合上界。** 独立内层时，[式 (9)](bounds.md)的第二界也适用于 $T_-$。条件于两份切口和两组左路径，右组均差的波动仍乘左组原有平均，与 $Y_i$ 无关。故一次项方差保留右组条件方差乘左组条件方差的贡献，按式 (9) 证明即可。强耦合且 $r=l=L\le2^s$ 时，$h,4b^2z_l$ 与 $4p_lz_l$ 各自由单批原方差控制，最后一项由 $G\le F$。用 Cauchy–Schwarz 控制 $d_0,e_0$，得 $T_-$ 方差同为 $\Theta(mV^3/(ML^2))$。界的阶不能决定哪个常数更小。

## 2　四维 SU(2) 的零耦合精确比较

$y=0,s\ge1$，内层独立，记 $v=9V/8$，$w=(6m-3/2)V/4$，$w_0=3V/8$，$w_l=w_0+(w-w_0)/l$。由[上轮式 (19)](../YM-E8-slab/haar.md)，给定切口时 $X$ 均值为零且方差为 $v$。$S$ 的条件期望仅含两端共 $6V$ 个半权空间面，故方差为 $w_0$。右组均差的条件均值为零，故 $b=d_0=e_0=0$。$p=4v^2/r$，$p_0=0$，$z_l=w_l$。由式 (4)、(5)、(16)，

$$
 \frac{Mrl}{v^2}
 \begin{pmatrix}
 \operatorname{Var}T\\
 \operatorname{Var}T_c\\
 \operatorname{Var}T_-
 \end{pmatrix}
 =
 \begin{pmatrix}
 24w-1\\
 8w-1+16 w_l/M\\
 8w-1+8 w_l/(M-1)
 \end{pmatrix}.
 \tag{17}
$$

在相同批数下，$M=2$ 后两者相同，$M>2$ 时省去第三份还进一步降低方差。它每批少用一份切口和 $l$ 条半周路径。两者均随批数严格下降，故固定路径总数时结论仍成立。固定格和抽样数，所有矩由紧致空间上的有限次条件积分给出，实解析依赖 $y$，归一化分母严格为正。因而任何严格比较还延续到某个依赖参数的正耦合邻域。未给该邻域的统一宽度。

已知 $y=0$ 的目标为零。此点用来核验方差和代价，不用于推断非零信号的相对精度。式 (17) 对每个固定 $l$ 和格子给 $\lim_{M\to\infty}\operatorname{Var}T_c/\operatorname{Var}T=(8w-1)/(24w-1)$。共享降低常数，但不消除同一条路径上插入与总作用相乘产生的波动。
