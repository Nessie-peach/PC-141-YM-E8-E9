from collections import defaultdict
from fractions import Fraction as F
from itertools import product


def variance(m, volume, j, r, l, batches, mode):
    # 固定第一批第一条左路径的指标，逐项列出作用中每条路径的系数。
    coeff = defaultdict(F)
    for side in (0, 1):
        coeff[0, side, 0] += 1
    if mode == "old":
        coeff[0, 2, 0] -= 2
    if mode == "shared":
        for i, h in product(range(batches), range(l)):
            coeff[i, 2, h] -= F(2, batches*l)
    if mode == "leave":
        for i, side, h in product(range(1, batches), range(2), range(l)):
            coeff[i, side, h] -= F(1, (batches-1)*l)
    assert sum(coeff.values()) == 0
    # 相同切口上的两端空间面合并。其余按时间与面方向统计。
    groups = defaultdict(int)
    for (i, side, h), c in coeff.items():
        sign = (1-2*side) if i == h == 0 and side < 2 else 0
        for t in range(m):
            groups[int(t == j)*sign, c] += 3*volume
        for t in range(1, m):
            groups[F(sign, 2)*int(t in (j, j+1)), c] += 3*volume
    for i, side in {(i, side) for i, side, h in coeff}:
        cut = sum(c for (a, b, h), c in coeff.items() if (a, b) == (i, side))
        groups[0, cut/2] += 6*volume
    # 直接数四个面指标全相同或两两相同的有序组合。
    mixed = F(0)
    y2 = F(0)
    for (x, s), n in groups.items():
        if not x:
            continue
        y2 += F(n, 4)*x*x
        mixed += F(n, 8)*x*x*s*s
        for (y, t), count in groups.items():
            pairs = n*(count-int((x, s) == (y, t)))
            mixed += F(pairs, 16)*(x*x*t*t+2*x*s*y*t)
    return y2*mixed/(r*l*batches)


def verify(m, volume, j, r, l, budget):
    assert 1 <= j < m-1
    count = budget//(2*r+3*l)
    extra = budget//(2*r+2*l)
    v = F(9*volume, 8)
    w = F((12*m-3)*volume, 8)
    boundary = F(3*volume, 8)
    wl = boundary+(w-boundary)/l
    values = []
    for mode, n, factor in [("old", count, 24*w-1),
                            ("shared", count, 8*w-1+16*wl/count),
                            ("leave", count, 8*w-1+8*wl/(count-1)),
                            ("leave", extra, 8*w-1+8*wl/(extra-1))]:
        calc = variance(m, volume, j, r, l, n, mode)
        assert calc == v*v*factor/(n*r*l)
        values.append(calc)
    old, shared, leave, paid = values
    assert 0 < paid <= leave <= shared < old
    assert (shared == leave) == (count == 2)
    print(2*m, volume, j, r, l, budget, count, extra,
          *(f"{float(x/old):.9g}" for x in (shared, leave, paid)))


print("q V j r l budget M M_leave shared/old leave_same_M/old leave_budget/old")
for size in [(8, 4**3, 1), (14, 5*6*7, 3), (18, 8**3, 2)]:
    for counts in [(1, 1, 10), (3, 2, 48), (4, 4, 160), (2, 5, 190)]:
        verify(*size, *counts)
for n in range(2, 5):
    upper = 1+2*sum((1-F(i, n))*F(3, 8)**i for i in range(1, n))
    assert 1-upper**2/n > F(1, 32)
assert 1-F(11, 5)**2/5 > F(1, 32)
