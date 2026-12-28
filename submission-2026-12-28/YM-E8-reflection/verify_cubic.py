from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, factorial


def boundary_count(side):
    # 从原点出发，枚举简单六步闭路，用对顶点间的一条链识别共边。
    origin = (0, 0, 0)
    counts = Counter()
    def adjacent(a, b):
        diff = [abs(i-j) for i, j in zip(a, b)]
        return sum(min(x, side-x) for x in diff) == 1
    def visit(path):
        if len(path) == 6:
            if adjacent(path[-1], origin):
                chords = sum(adjacent(path[j], path[j+3]) for j in range(3))
                assert chords <= 1
                axes = sum(len({x[j] for x in path}) > 1 for j in range(3))
                counts[chords, axes] += 1
            return
        for axis, sign in product(range(3), (-1, 1)):
            v = list(path[-1])
            v[axis] = (v[axis]+sign) % side
            if tuple(v) not in path:
                visit(path+[tuple(v)])
    visit([origin])
    assert counts[1, 1] == 0
    flat, bent = [F(counts[1, j]*side**3, 12) for j in (2, 3)]
    assert flat+ bent == 18*side**3
    print(f"边长 {side}，共面 {flat}，折角 {bent}，共 {flat+bent} 条六边界。")
    return int(flat+bent)


def check_series(side, q, number):
    # 在三维参照问题上直接算迹的 Taylor 系数。用指数型母函数，卷积系数为二项式。
    e = 3*side**3
    assert number % e == 0
    s = q//2-1
    n = 6*s+2
    ids = range(3)
    indexes = [(3*i, j) for i, j in product(ids, repeat=2)]
    def mm(a, b):
        return [a[i]*b[j]+a[i+1]*b[j+3]+a[i+2]*b[j+6] for i, j in indexes]
    def mul(a, b, limit=n):
        c = []
        for k in range(limit+1):
            value = [0]*9
            for j in range(k+1):
                w = comb(k, j)
                part = mm(a[j], b[k-j])
                value = [x+w*y for x, y in zip(value, part)]
            c.append(value)
        return c
    def tr(a):
        return [x[0]+x[4]+x[8] for x in a]
    def conv(a, b, k):
        return sum(comb(k, j)*a[j]*b[k-j] for j in range(max(0, k+1-len(b)), min(k+1, len(a))))

    # 1、面迹和、共边六边界迹和的 Gram 矩阵为 diag(1,E,number)。
    f = [0, e, 0, 1, 0, number//e, 0, 1, 0]
    v = [[1,0,0,0,1,0,0,0,1]]
    for j in range(n+1):
        v.append(mm(v[-1], f))
    kin = [[0]*9 for _ in range(n+2)]
    for idx, degree in enumerate((0, 4, 6)):
        kin[degree][4*idx] = factorial(degree)
    raw = mul(mul(v, kin, n+1), v, n+1)
    a, deriv = raw[:-1], raw[1:]
    powers = [a]
    for j in range(1, q):
        powers.append(mul(powers[-1], a))
    z = tr(powers[q-1])
    first = tr(mul(powers[q-2], deriv))
    mark = [mul(powers[k-1], deriv) for k in range(s-2, s+3)]
    readings = []
    for j in range(3):
        second = tr(mul(mark[2-j], mark[2+j]))
        readings.append([conv(second, z, i)-conv(first, first, i) for i in range(n+1)])
    x, y, z2 = readings
    b = [v-u for u, v in zip(x, y)]
    c = [(w-4*v+3*u)//2 for u, v, w in zip(x, y, z2)]
    assert all(2*r == w-4*v+3*u for r, u, v, w in zip(c, x, y, z2))
    def first_nonzero(values):
        return next(i for i, r in enumerate(values) if r != 0)
    assert z[0] == 1 and first_nonzero(x) == 4*s and first_nonzero(c) == 4*s-8
    assert first_nonzero(b) == 4*s-4
    # 分子最高所需次数减去 c 的最低次数等于 n，未使用未知高阶系数。
    end = n+4*s-8
    det = [conv(x, c, k)-conv(b, b, k) for k in range(end+1)]
    assert first_nonzero(det) == end
    c0 = F(x[4*s], 16*factorial(4*s))
    leading = F(det[end]*factorial(4*s-8), 16*factorial(end)*c[4*s-8])
    assert c0 == F(e, 8) and leading == 3*e and leading/c0 == 24
    print(f"边长 {side}，q={q}，行列式首项次数 {end}，U₃ 首项 {leading} t^{n}，比值首项 {leading/c0} t^{n-4*s}。")


for length in (6, 8):
    number = boundary_count(length)
    for period in (8, 10, 12, 14):
        check_series(length, period, number)
