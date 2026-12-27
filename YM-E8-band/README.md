# PC-141 · YM-E8　固定体积下的格距极限

**本地研究稿，尚待独立评阅。** 一种直接用法见[合并判据](bridge.md)第 1 节。对同一测试保留原周期、原有减项和时间切口。将中心化后的插入作空间平均，取长周期均值和半周期反射方差。如果空间求和、配分函数比例和式 (34) 成立，就能对这个测试得到通常的有序极限。

| 问题 | 证明位置 |
| --- | --- |
| 近基态空间内何时给出同一个读数 | [proof.md](proof.md) 定理 1、2 和五组判别模型 |
| 所有固定周期的基态概率都趋零时怎样工作 | [powers.md](powers.md) 定理 3 至 5，式 (22) 选择有限阶数 |
| 不知道目标值时怎样给出误差半径 | [centers.md](centers.md) 定理 6 与有限格距式 (32) |
| 原周期和长周期需分别验证哪些条件 | [bridge.md](bridge.md) 式 (33) 至 (38) |
| 只有空间条件还缺什么 | [三能级模型](../YM-E8-parity/proof.md) 第 2 至 5 节 |

判据检验整个近基态空间的矩阵元一致性。单个基态读数收敛可能达不到这个更强的要求。证明中的周期读数为精确输入，未验证目标 Wilson 族在全体测试上的条件。

## 复核

在本目录执行以下命令。环境为 Ruby 2.6.10 的 Matrix 和 Rational，以及 Python 3.15.3 标准库。各程序不需要下载数据。

```sh
ruby verify_band.rb
ruby verify_powers.rb
python3 -I -B verify_orders.py
ruby verify_centers.rb
ruby verify_bridge.rb
```

| 程序 | 已保存的结果 | 比较对象 |
| --- | --- | --- |
| [verify_band.rb](verify_band.rb) | [band_output.txt](band_output.txt) | 基变换后的矩阵迹、逐能级计算与闭式表达式 |
| [verify_powers.rb](verify_powers.rb) | [powers_output.txt](powers_output.txt) | 非正规矩阵奇异值、周期乘积、两个格距 |
| [verify_orders.py](verify_orders.py) | [orders_output.txt](orders_output.txt) | 按重数求迹、按能级枚举、相对区间宽度 |
| [verify_centers.rb](verify_centers.rb) | [centers_output.txt](centers_output.txt) | 对角模型、非正规例的主子式、参考值区分能力 |
| [verify_bridge.rb](verify_bridge.rb) | [bridge_output.txt](bridge_output.txt) | 原周期与长周期矩阵、受限谱范数、动量投影 |

[研究日志](log.md) 记录命令与依据。以上为 OpenAI Codex 辅助完成的代数交叉核验，未经过外部同行评阅。
