from fractions import Fraction as F
from itertools import product
from math import factorial


def report(lower, upper):
    scale = 10**6
    start = (lower * scale) // 1
    stop = -((-upper * scale) // 1)
    return f"[{start//scale}.{start%scale:06d},{stop//scale}.{stop%scale:06d}]"


def base(n, m, b, t, u):
    if n == 3:
        a, s, r = (10 + 2*t)/3 - u/2, 6*(1+t) - u/2, 8*t/3
    else:
        assert n == 4
        a, s, r = 2 + 2*t/3 - u/3, 8*(1+t)/3 - u/3, 2*t/3
    return (m-b)*a + b*s - F(m-b, m-b+1)*r


# 按单次完整更新计数，在两个相邻整数之间可行集不变。
exceptional = {}
special = set()
for amount in range(20, 196):
    k = (amount - 4) // 16
    limit = (amount - 3) // 12
    for m in range(1, limit+1):
        if F(m, k) > F(146, 100):
            if 2*m == 3*k:
                special.add((k, m))
            else:
                assert m == limit
                exceptional[amount] = (k, m)
assert F(4, 3) + F(17, 12*12) < F(146, 100)
assert special == {(2, 3), (4, 6), (6, 9), (8, 12)}
assert set(exceptional) == {*range(27, 36), 51, *range(63, 68), 99}
print("exceptional unit intervals", sorted(exceptional))

adjust = F(10095, 10000)
tests = []
finite = []
for t, u in product((F(0), F(16, 45)), (F(0), F(1, 360))):
    cap = F(146, 100)
    a4, a3 = 2 + 2*t/3 - u/3, (10+2*t)/3 - u/2
    d4, d3 = F(2, 3) + 2*t, 8*(1+t)/3
    tests.append(adjust * cap**2 * (a4+d4) / (cap*a3 + 4*d3/5))
    tests.extend((adjust * cap*a4/a3, adjust * cap**2/150))
    for b in (1, 2, 3):
        k = b + 1
        for x in (F(0), 3*d4/(16*F(103, 100))):
            num = a4*k + d4*b + F(16, 3)*F(104, 100)*x
            den = cap*a3*k + d3*b + 8*x
            tests.append(adjust * cap**2 * num / den)
    for k, m in sorted(special):
        for b in range(1, m+1):
            top, bottom = base(4, k, min(k, b), t, u), base(3, m, b, t, u)
            ratio = adjust * F(m, k)**2
            finite.append(ratio * top / bottom)
            if b < k:
                step = base(4, k, b+1, t, u) - top
                x = 3*step / (16*F(103, 100))
                assert x > 0
                finite.append(ratio * (top + F(16, 3)*F(104, 100)*x) / (bottom + 8*x))
                finite.append(ratio / 150)
assert max(tests + finite) < F(98, 100)
print("cap 1.46 and 1 <= M/k", len(tests), report(max(tests), max(tests)))
print("cap 1.5 finite pairs", len(finite), report(max(finite), max(finite)))

# 通过 exp(16) 的正项级数及尾和给出两个大格的 R 区间。
lower_r, upper_r = F(112535, 10**12), F(112536, 10**12)
exp16 = sum(F(16**j, factorial(j)) for j in range(101))
exp16_upper = exp16 + F(16**101, factorial(101)) / (1 - F(16, 102))
assert lower_r < (1 - F(64, 32*10**48 - 4)) / exp16_upper
assert upper_r > 1 / exp16
assert 4 * 680 * F(1, 10**38) * F(106, 100)**12 < F(1, 10**30)
assert 2 * (1 + F(1, 10**30)) * upper_r / (1-upper_r) + F(1, 10**30) < F(1, 10**6)
assert (1-F(1, 10**6))**2 > F(99999, 100000)
assert (1+F(1, 10**6))**2 < F(100001, 100000)


def grid(volume, y, k, mmax):
    v, w = F(9*volume, 8), F(45*volume, 8)
    t, u = (F(3*volume, 2))**2 / (v*w), 1/w
    amplitude = (24*volume*y)**2 / (16*w)
    assert t == F(16, 45)
    def risks(n, limit):
        table = {}
        for m in range(1, limit+1):
            for b in range(1, m+1):
                constant = base(n, m, b, t, u)
                drift = F(16, n-1) * F(m-b, m-b+1) * amplitude
                left = constant + drift * lower_r**(2*b) * F(99999, 100000)
                right = constant + drift * upper_r**(2*b) * F(100001, 100000)
                table[m, b] = F(9953, 10000)*left/m**2, F(10047, 10000)*right/m**2
        return table

    four, three = risks(4, k), risks(3, mmax)
    def best(table):
        return tuple(min(column) for column in zip(*table.values()))
    def choices(table):
        return [key for key, row in table.items() if row[0] <= best(table)[1]]
    lo4, hi4 = best(four)
    lo3, hi3 = best(three)
    low, high = lo4/hi3, hi4/lo3
    print("K M", k, mmax, "joint optimum ratio", report(low, high),
          "possible (M,b)", choices(four), choices(three))
    if volume == 10**48:
        assert choices(four) == [(6, 1)] and choices(three) == [(8, 1)]
        assert four[6, 6][0] > three[8, 1][1]
        assert high < F(86, 100)
        print("four at b=6 vs three at b=1", report(four[6, 6][0]/hi3, four[6, 6][1]/lo3))
    else:
        assert low > 1
        assert choices(four) == [(k, 2 if k == 5 else 1)]
        assert choices(three) == [(mmax, 1)]


grid(10**48, F(1, 10**24), 6, 8)
for k, m in sorted(set(exceptional.values())):
    grid(10**63, F(669, 10**28), k, m)

tau = F(10000002, 9999998)
t = F(16, 45)
limit = F(4, 3) * (2 + 2*t/3) / ((10 + 2*t)/3) / tau**7
assert limit > F(8354, 10000)
print("Haar asymptotic lower certificate", report(limit, limit))
