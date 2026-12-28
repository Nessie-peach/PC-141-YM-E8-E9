from fractions import Fraction as F
from itertools import permutations, product

# S3 的实二维标准表示，配置按同时共轭取轨道。
group = list(permutations(range(3)))
mul = [[group.index(tuple(x[j] for j in y)) for y in group] for x in group]
inv = [row.index(0) for row in mul]
chi = [sum(i == v for i, v in enumerate(x))-1 for x in group]
conj = [[mul[mul[g][i]][inv[g]] for i in range(6)] for g in range(6)]


def orbit(x):
    return sorted({tuple(row[i] for i in x) for row in conj})


def spatial(x):
    return sum(chi[mul[conj[x[i]][x[j]]][inv[x[j]]]] for i in range(3) for j in range(i))


states = [x for x in product(range(6), repeat=3) if x == orbit(x)[0]]
n = len(states)
assert n == 49 and sum(len(orbit(x)) for x in states) == 216


def kernel(k):
    # 以 L=4A 计量每步作用，未除以 Haar 的常数因子。
    data = [[[0]*n for _ in range(n)] for _ in range(3)]
    for i, x in enumerate(states):
        for j, z in enumerate(states):
            for y in orbit(z):
                score = spatial(x)+spatial(y)+2*sum(chi[mul[a][inv[b]]] for a, b in zip(x, y))
                assert -12 <= score <= 24
                for d in range(3):
                    data[d][i][j] += k**(score+12)*score**d
    return data


def mm(a, b):
    cols = list(zip(*b))
    return [[sum(v*w for v, w in zip(row, col)) for col in cols] for row in a]


def plus(a, b):
    return [[v+w for v, w in zip(x, y)] for x, y in zip(a, b)]


def close(a, b):
    return sum(x*y for row, col in zip(a, zip(*b)) for x, y in zip(row, col))


def run(k, periods):
    t, mark, twice = kernel(k)
    unit = [[int(i == j) for j in range(n)] for i in range(n)]
    zero = [[0]*n for _ in range(n)]
    # 第一条计算按完整周期的两处插入求导。d[j] 是第 j 次幂的导数。
    p, d = [unit], [zero]
    for _ in range(max(periods)):
        d.append(plus(mm(d[-1], t), mm(p[-1], mark)))
        p.append(mm(p[-1], t))
    left = [mm(x, mark) for x in p[:-1]]
    diff = [plus(mm(x, mark), mm(y, twice)) for x, y in zip(d[:-1], p[:-1])]
    for q in periods:
        m = q//2
        z = close(p[q], unit)
        mean = F(close(p[q-1], mark), z)
        assert q*mean == F(close(d[q], unit), z)
        var = F(close(diff[q-1], unit), z)-q*mean**2
        cov = [F(close(p[q-1], twice), z)-mean**2]
        cov += [F(close(left[i-1], left[q-i-1]), z)-mean**2 for i in range(1, q)]
        assert sum(cov) == var and var > 0
        assert all(cov[j] >= cov[j+1] >= 0 for j in range(m))
        # 第二条计算按两个半周期的固定边界矩阵分别求和，包含同一步两次插入。
        half = p[m]
        b = [mm(left[i], p[m-1-i]) for i in range(m)]
        total = zero
        for matrix in b:
            total = plus(total, matrix)
        cross = []
        for i in range(m):
            joint = zero
            for j in range(m):
                if j == i:
                    term = mm(mm(p[i], twice), p[m-i-1])
                else:
                    lo, hi = sorted((i, j))
                    term = mm(mm(left[lo], left[hi-lo-1]), p[m-hi-1])
                joint = plus(joint, term)
            cross.append(joint)
            assert F(close(b[i], b[m-1-i]), z)-mean**2 == cov[2*i+1]
        for l in range(2, m+1):
            r, s = l-1, q-l-1
            raw = F(close(left[r], left[s]), z)
            derivative = F(close(diff[r], left[s])+close(left[r], diff[s]), z)-q*mean*raw-2*mean*var
            cut = (l+1)//2
            i, j = m-cut, l-cut
            assert raw == F(close(b[i], b[j]), z)
            triple = F(close(cross[i], b[j])+close(b[i], cross[j]), z)
            pairs = F(close(total, b[j])+close(b[i], total)+close(cross[i], half)+close(half, cross[j]), z)
            centered = triple-q*mean*raw-mean*pairs+2*q*mean**3
            assert centered == derivative and centered != 0
            assert derivative**2*q*(2*l-3) <= 8*24**2*(q*var)**2
        print(f"k={k}，q={q}，{m-1} 组三阶恒等式、{m} 组镜像配对与总作用方差均通过。")


for k in (2, 3):
    run(k, (8, 10))
