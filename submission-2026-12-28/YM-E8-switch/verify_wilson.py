from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import prod


def faces(shape, j):
    # 直接赋予每个周期面的三种读数权重，另算每条链的面数。
    m = shape[0]//2
    weights = []
    incidence = defaultdict(int)
    for x in product(*(range(s) for s in shape)):
        def step(d):
            return tuple((u+int(i == d)) % shape[i] for i, u in enumerate(x))
        for d, e in combinations(range(4), 2):
            for edge in ((x, d), (x, e), (step(d), e), (step(e), d)):
                incidence[edge] += 1
            def layer(k):
                if d == 0:
                    return F(x[0] == k)
                return F(int(x[0] in (k, k+1)), 2)
            weights.append((layer(2*m-1-j), layer(j), sum(layer(i) for i in range(m))))
    assert len(incidence) == 4*prod(shape) and set(incidence.values()) == {6}
    return weights


def expand(n, size, h):
    # 单项式用三个位置记录，各位置由轨迹和时间组成。
    terms = defaultdict(F)
    roles = [(i, j, p) for i, j in combinations(range(n), 2) for p in range(n) if p not in (i, j)]
    for i, j, p in roles:
        for t in range(size):
            pilots = [t] if t < h else range(h, size)
            for u, v in product((i, j), repeat=2):
                sign = F(1 if u == v else -1, len(roles))
                for l in (i, j):
                    terms[u+t*n, v+t*n, l+t*n] += sign
                for s in pilots:
                    terms[u+t*n, v+t*n, p+s*n] -= 2*sign/len(pilots)
    return terms


def check(shape, layer):
    rows = faces(shape, layer)
    v, other, w = [sum(x[i]**2 for x in rows)/4 for i in range(3)]
    c = sum(x*z for a, x, z in rows)/4
    fourth = -sum(x*x*z*z for a, x, z in rows)/16
    assert v == other and all(not a*(x+z) for a, x, z in rows)
    t, u = c*c/(v*w), 1/w
    intervals = {}
    links = 4*prod(shape)
    y = F(7, 10**8)
    assert F(1, 10**12) < y*y*prod(shape)/2 <= F(32**2, 10**12)
    tau = F(1000001, 999999)
    for n in (3, 4):
        for size, h in [(m, h) for m in range(1, 6 if n == 3 else 5) for h in range(m)]:
            # 按右层位置合并，独立时间下只有相同位置有贡献。
            groups = defaultdict(list)
            for (i, j, p), coef in expand(n, size, h).items():
                groups[i].append((j, p, coef))
            total = F(0)
            for group in groups.values():
                for (j, p, a), (k, l, b) in product(group, repeat=2):
                    value = v*w*(j == k and p == l)
                    value += c*c*((j == p and k == l)+(j == l and k == p))
                    value += fourth*(j == k == l == p)
                    total += a*b*v*value
            exact = total/(v*v*w)
            av, sv, rv = (((10+2*t)/3-u/2, 6*(1+t)-u/2, 8*t/3) if n == 3
                          else ((12+4*t)/6-u/3, 8*(1+t)/3-u/3, 2*t/3))
            assert exact == (size-h-1)*av+(h+1)*sv-F(size-h-1, size-h)*rv
            print(shape, n, size, h, exact)
            alpha = (6*y+18*y*y)*4*links*n*size
            assert 0 < alpha < 1
            lower = (1-alpha)*exact/(size**2*tau**n)
            upper = (tau**n*exact/size**2+F(8, 10000)**2)/(1-alpha)
            intervals[n, size, h] = lower, upper
    target = intervals[4, 4, 1][1]
    common = min(intervals[3, m, min(1, m-1)][0] for m in range(1, 6))
    best = min(row[0] for (n, m, h), row in intervals.items() if n == 3)
    same = intervals[4, 4, 3][0]
    assert 3*links*(1+4*5) <= 4*links*17 < 3*links*(1+4*6)
    ratios = [target/x for x in (common, best, same)]
    print("positive", links*68, *(-((-v*10**6)//1)/10**6 for v in ratios))
    assert max(ratios) < 1


print("shape n M h independent_M2risk")
for shape, j in [((8, 4, 4, 4), 1), ((10, 4, 5, 4), 2)]:
    check(shape, j)
