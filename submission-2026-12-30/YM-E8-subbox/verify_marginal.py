from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import erf, prod, sqrt

assert __debug__
states = tuple(product((0, 1), repeat=2))
weight = {x: 2**(sum(x) + (x[0] == x[1])) for x in states}
pi = {x: F(weight[x], sum(weight.values())) for x in states}


def conditional(x, y, i):
    return (x[i] == y[i]) * pi[y] / sum(pi[z] for z in states if x[i] == z[i])


# 两个相互作用自旋，保留一个坐标作条件更新，或从平稳律重新抽样
step = {(x, y): (pi[y] + sum(conditional(x, y, i) for i in range(2))) / 3
        for x, y in product(states, repeat=2)}
for x in states:
    assert sum(step[x, y] for y in states) == 1
    for y in states:
        assert pi[x] * step[x, y] == pi[y] * step[y, x] > 0


def power(n):
    matrix = step
    for _ in range(n-1):
        matrix = {(x, y): sum(matrix[x, z] * step[z, y] for z in states)
                  for x, y in product(states, repeat=2)}
    return matrix


def distance(p, q):
    assert p.keys() == q.keys() and sum(p.values()) == sum(q.values()) == 1
    return sum(abs(q[k]-p[k]) for k in p) / 2


def reduce_law(law, mask):
    marginal = defaultdict(F)
    for (x, y), mass in law.items():
        marginal[tuple(bit for bit, keep in zip(x+y, mask) if keep)] += mass
    return marginal


def check(d, r):
    opened, closed = defaultdict(F), defaultdict(F)
    for path in product(states, repeat=d+1):
        opened[path[0], path[-1]] += pi[path[0]] * prod(step[x, y] for x, y in zip(path, path[1:]))
    for ring in product(states, repeat=d+r):
        closed[ring[0], ring[d]] += prod(step[x, y] for x, y in zip(ring, ring[1:]+ring[:1]))
    norm = sum(closed.values())
    closed = {k: v/norm for k, v in closed.items()}
    p, q = power(d), power(r)
    assert norm == sum(p[x, y]*q[y, x] for x, y in product(states, repeat=2))
    full = distance(opened, closed)
    scores = {}
    for mask in product((0, 1), repeat=4):
        ref = reduce_law(opened, mask)
        alt = reduce_law(closed, mask)
        scores[mask] = distance(ref, alt)
        assert scores[mask] <= full
        g0 = {(x, y): 3*pi[x]*p[x, y] for x, y in product(states, repeat=2)}
        g1 = {(x, y): 7*p[x, y]*q[y, x] for x, y in product(states, repeat=2)}
        first, second = reduce_law(g0, mask), reduce_law(g1, mask)
        for key in ref:
            assert alt[key]/ref[key] == (second[key]/first[key])*(sum(first.values())/sum(second.values()))
        for z in (-1, 0, 1, 2):
            target = sum(v*(alt[k]/v)**z for k, v in ref.items())
            raw = sum(v*(second[k]/v)**z for k, v in first.items())
            assert raw/(sum(first.values())**(1-z)*sum(second.values())**z) == target
    assert scores[0, 0, 0, 0] == 0
    assert 0 < scores[1, 0, 0, 0] < full
    assert 0 < scores[1, 0, 0, 1] < full
    print(f"d={d}, r={r}，完整总变差 {full}，只读首端第一位 {scores[1, 0, 0, 0]}，错开 {scores[1, 0, 0, 1]}。")


for d, r in ((2, 2), (3, 1), (3, 2), (4, 2), (3, 3)):
    check(d, r)
print("相互作用二自旋参照的 80 组边缘律及 320 个归一化矩通过。")


def binomial_tv(n, p, q):
    # 按共同可见的端点相等次数对两种概率逐项求和
    left, right = (1-p)**n, (1-q)**n
    delta = abs(left-right)
    for i in range(1, n+1):
        left *= F(n-i+1, i)*p/(1-p)
        right *= F(n-i+1, i)*q/(1-q)
        delta += abs(left-right)
    return delta/2


for alpha in (F(0), F(1, 8), F(1, 4), F(1, 2), F(1)):
    r = 5
    n = int(alpha * 4**r)
    x = F(1, 2**r)
    p, q = (1+x)/2, (1+x)**2/(2*(1+x*x))
    actual = binomial_tv(n, p, q)
    error = abs(float(actual)-erf(sqrt(alpha/8)))
    assert error < 0.002
    print(f"独立二态参照，共同可见比例 {alpha}，总变差 {float(actual):.8f}，与极限差 {error:.8f}。")
