# PC-141 · YM-E9　从有限个矩定位权重过半的点

**本机研究材料，部分结果。** 两个概率测度的前 $L$ 次矩相同，各自有一个质量至少为 $c>1/2$ 的点。比较这两个点的位置。这是把转移迹用于基态配对时的一个标量子问题。

- 在 $[0,B]$ 上，最坏距离乘 $L/B$ 的极限是 $\arcsin((1-c)/c)$。一般位置的有限阶精确值仍未确定。见[紧支集证明](proof.md)第 1 至 3 节。
- 在 $[0,\infty)$ 上只要求 $p$ 次矩至多 $B^p$，匹配至 $L$ 次与匹配至 $\min(L,\lceil p\rceil-1)$ 次的最坏距离相同，包括 $L=\infty$。见[无界支集证明](tail.md)第 1 至 3 节。对每个特定数据集仍可能有更多信息。
- 已知有限转移谱和足够多的精确切口，可对非对易的插入提取能级子空间的压缩矩。六能级的对易例至四阶相同，基态相差 $1/8$。见[紧支集证明](proof.md)第 4、5 节。不同周期能提供额外信息，见[配对研究](../YM-E9-period/README.md)。

## 核验

在本目录用 Python 3.15.3 和 Ruby 2.6.10 的标准库执行。下列命令将结果逐行与保存的输出比较。

~~~sh
python3 -I -B verify_majority.py | diff - majority_output.txt
ruby verify_filter.rb | diff - filter_output.txt
python3 -I -B verify_tail.py | diff - tail_output.txt
~~~

| 程序与结果 | 判据 |
| --- | --- |
| [verify_majority.py](verify_majority.py) · [majority_output.txt](majority_output.txt) | 对 24 对正权重模型直接计算原始矩，位置与对称上确界之差不超过 $2^{-28}$。 |
| [verify_filter.rb](verify_filter.rb) · [filter_output.txt](filter_output.txt) | 对六能级例直接求迹，另检验非对易切口、谱简并与压缩矩。 |
| [verify_tail.py](verify_tail.py) · [tail_output.txt](tail_output.txt) | 用有理数核对三种矩限额下的保正条件、逐步消矩和加权总变差。 |

来源包括 Physics Commons #6341、#7253 与 Curto、Fialkow 的截断矩研究。准确位置和比较见两份证明及[日志](log.md)。没有利用这些有限核验断言物理模型满足条件。
