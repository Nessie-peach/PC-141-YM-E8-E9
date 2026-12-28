from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, lcm, prod


def paths(size):
    # 从 0 开始。每一步的两行转移概率为 (3,1)/4 和 (2,2)/4。
    out = {}
    for row in product((0, 1), repeat=size):
        weight = prod(((3, 1), (2, 2))[i][j] for i, j in zip((0,) + row, row))
        out[row] = weight
    assert sum(out.values()) == 4**size
    return out


def enumerate_roles(n, size):
    # 直接对整条路径赋权，在每条路径上分开累加三次项、漂移和目标。
    rows = paths(size)
    roles = [(i, j, h) for i, j in combinations(range(n), 2) for h in range(n) if h not in (i, j)]
    means = [sum(row[t] * w for row, w in rows.items()) for t in range(size)]
    unit = lcm(*range(1, size + 1))
    denom = unit * 4**size * size * len(roles) * 27
    totals = [[0] * 5 for _ in range(size)]
    for traj in product(rows, repeat=n):
        weight = prod(rows[row] for row in traj)
        pair = [0] * size
        sync = [0] * size
        cross = [[0] * size for _ in range(size)]
        for i, j, h in roles:
            for t in range(size):
                p = (traj[i][t] - traj[j][t])**2
                pair[t] += p
                sync[t] += p * (traj[i][t] + traj[j][t])
                for s in range(size):
                    cross[t][s] += p * traj[h][s]
        for start in range(size):
            raw = 0
            drift = 0
            for t in range(size):
                group = [t] if t < start else range(start, size)
                factor = unit // len(group)
                raw += sync[t] * unit - 2 * factor * sum(cross[t][s] for s in group)
                drift += 2 * pair[t] * (unit * means[t] - factor * sum(means[s] for s in group))
            error = raw * 4**size * 27 - 4 * (denom // 27)
            drift *= 27
            centered = error - drift
            for j, term in enumerate((error, error**2, centered**2, drift**2, 2 * centered * drift)):
                totals[start][j] += term * weight
    return [[F(value, 4**(size*n) * denom**(1 if i == 0 else 2)) for i, value in enumerate(row)]
            for row in totals]


def moment_method(n, size, b, independent):
    # 使用二值恒等式，按每条轨迹至多一个时刻构造多项式。
    poly = defaultdict(F)
    empty = (0,) * n
    poly[empty] = -F(4, 27)
    for i, j in combinations(range(n), 2):
        for t in range(1, size + 1):
            group = [t] if t < b else range(b, size + 1)
            for subset, scale in (((i,), 1), ((j,), 1), ((i, j), -2)):
                v = tuple(t if r in subset else 0 for r in range(n))
                coef = F(scale, size * comb(n, 2))
                poly[v] += coef
                for r in set(range(n)) - {i, j}:
                    for s in group:
                        w = v[:r] + (s,) + v[r+1:]
                        poly[w] -= 2 * coef / ((n-2)*len(group))
    # 时间标签 0 用于常量。其余位置由转移矩阵两个特征值直接给出。
    p = F(1, 3)
    def joint(i, j):
        a, c = sorted((i, j))
        if not c:
            return F(1)
        if independent:
            return p if not a or a == c else p**2
        if not a:
            return p * (1 - F(1, 4**c))
        return p * (1 - F(1, 4**a)) * (p + (1-p) / 4**(c-a))
    second = {(i, j): joint(i, j) for i, j in product(range(size+1), repeat=2)}
    mean = sum(coef * prod(second[i, 0] for i in term) for term, coef in poly.items())
    risk = sum(c * d * prod(second[i, j] for i, j in zip(t, s))
               for t, c in poly.items() for s, d in poly.items())
    return mean, risk


def independent_coefficients(n):
    p = F(1, 3)
    var = p * (1-p)
    roles = [(i, j, l) for i, j in combinations(range(n), 2) for l in range(n) if l not in (i, j)]
    first = synchronous = F(0)
    for state in product((0, 1), repeat=n):
        weight = p**sum(state) * (1-p)**(n-sum(state))
        a = s = F(0)
        for i, j, l in roles:
            pair = (state[i] - state[j])**2
            a += pair * (state[i] + state[j] - 2*p) - 4 * var * (state[l] - p)
            s += pair * (state[i] + state[j] - 2*state[l])
        first += weight * (a / len(roles) - F(4, 27))**2
        synchronous += weight * (F(s, len(roles)) - F(4, 27))**2
    return first, synchronous, 32 * var**3 / len(roles)


print("n M b mean_error risk cross")
all_risks = {}
for n in (3, 4):
    first, sync, correction = independent_coefficients(n)
    for size in range(1, (52 // n - 1) // 4 + 1):
        for b, (mean, risk, center, drift, cross) in enumerate(enumerate_roles(n, size), 1):
            assert center + drift + cross == risk
            assert (mean, risk) == moment_method(n, size, b, False)
            assert moment_method(n, size, b, True) == (0, (
                (size-b) * first + b * sync - F(size-b, size-b+1) * correction) / size**2)
            if size == b:
                assert drift == cross == 0
            print(n, size, b, mean, risk, cross)
            all_risks[n, size, b] = risk
assert cross == 0
for n in (3, 4):
    best = min((risk, m, b) for (count, m, b), risk in all_risks.items() if count == n)
    print("reference optimum", n, "M", best[1], "b", best[2], "risk", best[0])
