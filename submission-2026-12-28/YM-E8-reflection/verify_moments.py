from fractions import Fraction as F
from itertools import product
from math import prod


def solve(rows, rhs):
    # 正定矩阵的有理数消元，同时核对正主元。
    n = len(rows)
    a = [list(row)+[v] for row, v in zip(rows, rhs)]
    for j in range(n):
        divisor = a[j][j]
        assert divisor > 0, (j, divisor)
        a[j] = [x/divisor for x in a[j]]
        for i in range(n):
            if i != j:
                a[i] = [x-a[i][j]*y for x, y in zip(a[i], a[j])]
    return [r[-1] for r in a]


def cheb(j, t):
    a, b = F(1), t
    for _ in range(j):
        a, b = b, 2*t*b-a
    return a


def add(a, b):
    n = max(len(a), len(b))
    return [x+y for x, y in zip(a+[0]*(n-len(a)), b+[0]*(n-len(b)))]


def times_x(c):
    # X=cosh(t)−1，在 Chebyshev 基上相乘。
    out = [F(0)]*(len(c)+1)
    for j, v in enumerate(c):
        out[j+1] += v/2
        out[abs(j-1)] += v/2
        out[j] -= v
    return out


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def check_corner(p):
    # 由共用有限转移谱的正测度产生相容端点，预先给出零点质量。
    nodes = [(F(i)+F(1, i))/2 - 1 for i in range(2, p+2)]
    zero = F(2, 7)
    masses = [F(1, 5+i) for i in range(p)]
    c = [zero+sum(w*cheb(j, 1+x) for w, x in zip(masses, nodes)) for j in range(2*p+1)]
    powers = [[F(1)]]
    for j in range(2*p):
        powers.append(times_x(powers[-1]))
    moments = [dot(row, c) for row in powers]
    for shift in (0, 1, 2):
        size = p+int(shift == 0)
        gram = [[moments[i+j+shift] for i in range(size)] for j in range(size)]
        inv = solve(gram, moments[1:size+1])
    assert moments[0]-dot(moments[1:], inv) == zero
    response = [F(1)]
    for i, value in enumerate(inv, 1):
        response = add(response, [-value*y for y in powers[i]])
    assert sum(response) == 1
    for x in nodes:
        assert sum(v*cheb(j, 1+x) for j, v in enumerate(response)) == 0
    coeff = [F(0)]*len(c)
    for i, j in product(range(p+1), repeat=2):
        value = response[i]*response[j]/2
        coeff[i+j] += value
        coeff[abs(i-j)] += value
    assert all(v*(-1)**j > 0 for j, v in enumerate(coeff))
    assert dot(coeff, c) == zero
    radii = [F(i+1, 10**7) for i in range(len(c))]
    mid = [v-(-1)**j*radii[j] for j, v in enumerate(c)]
    worst = max(dot(coeff, [x+s*r for x, s, r in zip(mid, signs, radii)])
                for signs in product((-1, 1), repeat=len(c)))
    assert worst == zero and dot(mid, coeff)+dot(radii, list(map(abs, coeff))) == zero
    print(f"次数 {p}，区间顶点 {2**len(c)} 个，最优上界 {worst}，误差放大系数 {float(sum(map(abs, coeff))):.7g}。")


def ambiguity(n):
    # 在零点对任意不超过 n 次的多项式作精确外推。
    t = [(F(i)+F(1, i))/2 for i in range(2, n+3)]
    weights = [prod((1-u)/(v-u) for u in t if u != v) for v in t]
    positive = [(v, w) for v, w in zip(t, weights) if w > 0]
    negative = [(v, -w) for v, w in zip(t, weights) if w < 0]+[(F(1), F(1))]
    def read(law, j):
        return sum(w*cheb(j, v) for v, w in law)
    norm = read(positive, n)
    assert all(read(positive, j) == read(negative, j) <= norm for j in range(n+1))
    assert read(positive, n+1) != read(negative, n+1)
    assert norm > 1
    print(f"N={n}，{n+1} 项相同，下一项不同，归一化零点差 {1/norm}。")


for degree in range(1, 6):
    check_corner(degree)
for size in (1, 2, 4, 6, 8):
    ambiguity(size)

# 上确界未取到的分支。C₀ 固定 1，C₁ 在 [1,2]，C₂ 固定 4。
for j in (4, 16, 256, 65536):
    delta = F(1, j)
    second = (3-4*delta)/2
    node = second/delta
    mass = delta**2/second
    assert mass > 0 and 1-mass > 1-2*delta**2
    assert 1-mass+mass*(1+node) == 1+delta
    assert 1-mass+mass*cheb(2, 1+node) == 4
print("非取到分支的四个正测度均符合区间，零点质量趋向 1。")
