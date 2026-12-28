from fractions import Fraction as F
from itertools import combinations, product
from math import prod


# 二值参照，转移后正值概率为 1/4 或 3/4，起点负值，先推进一次。
def probability(path):
    return prod(F(3 if u == v else 1, 4) for u, v in zip((-1,)+path, path))


def check(n, h):
    paths = list(product((-1, 1), repeat=3))
    law = [probability(row) for row in paths]
    assert sum(law) == 1
    mu = [sum(p*x[t] for p, x in zip(law, paths)) for t in range(3)]
    assert mu == [F(-1, 2), F(-1, 4), F(-1, 8)]
    roles = [(i, j, p) for i, j in combinations(range(n), 2) for p in range(n) if p not in (i, j)]
    mean = second = base = drift = cross = F(0)
    for idx in product(range(8), repeat=n):
        prob = prod(law[i] for i in idx)
        columns = list(zip(*(paths[i] for i in idx)))
        raw = F(0)
        for i, j, p in roles:
            pilot = F(sum(x[p] for x in columns[h:]), 3-h)
            for t, x in enumerate(columns):
                raw += (x[i]-x[j])**2*(x[i]+x[j]-2*(x[p] if t < h else pilot))
        raw /= 3*len(roles)
        # 独立路线，先按时刻求样本三阶中心矩，再用推迟中心所产生的增量。
        centered = shift = F(0)
        for t, x in enumerate(columns):
            avg = F(sum(x), n)
            centered += F(2*n, (n-1)*(n-2))*sum((v-avg)**3 for v in x)
            if t < h:
                continue
            d = mu[t]-sum(mu[h:])/(3-h)
            for p in range(n):
                rest = [v for i, v in enumerate(x) if i != p]
                weight = (n-1)*sum(v*v for v in rest)-sum(rest)**2
                delta = x[p]-F(sum(z[p] for z in columns[h:]), 3-h)
                centered += F(2*weight, len(roles))*(delta-d)
                shift += F(2*weight, len(roles))*d
        centered /= 3
        shift /= 3
        assert centered+shift == raw
        mean += prob*raw
        second += prob*raw**2
        base += prob*centered**2
        drift += prob*shift**2
        cross += prob*2*shift*centered
    assert second == base+drift+cross
    if h < 2:
        assert drift > 0 and cross != 0
    else:
        assert drift == cross == 0
    print(n, h, mean, second, base, drift, cross)


print("n h mean second centered2 shift2 twice_product")
for count, prefix in product((3, 4), range(3)):
    check(count, prefix)
