# YM-E8　空间求和判据与临界反例

[proof.md](proof.md) 第 3 节给出固定阶数和随体积增加阶数的条件。第 4 节构造两个抽象模型。第 5 节列出版本和文献位置。原周期观测量取自同一切口。未验证 YM-D15 全族所需的空间求和界。

在此目录运行以下命令，核对输出与 [transfer_output.txt](transfer_output.txt)、[models_output.txt](models_output.txt) 的对应条目。

```sh
ruby -c verify_transfer.rb
ruby verify_transfer.rb
python3 -I -B verify_models.py
```

使用 Ruby 2.6.10 的 Matrix、Rational 和 Python 3.15.3 标准库。两个程序均进行精确有理数检查。第一项将矩阵乘法与独立的闭合路径枚举比较，第二项从各层构型计数复核联合分布，并另做八位置的完全枚举。[log.md](log.md) 记录核验过程。研究和代码由 OpenAI Codex 辅助完成，尚待独立评阅。
