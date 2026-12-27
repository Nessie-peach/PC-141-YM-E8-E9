from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import prod


def require(condition, *location):
    if not condition:
        raise ArithmeticError(location)


def closed_paths(matrix, length):
    # 直接枚举周期上的每条路径，保留末片回到首片的因子。
    states = range(len(matrix))
    records = {}
    for path in product(states, repeat=length):
        records[path] = prod(matrix[path[i - 1]][j] for i, j in enumerate(path))
    return records


def marginal(records, d):
    mass = sum(records.values())
    out = defaultdict(F)
    for path, weight in records.items():
        out[path[:d + 1]] += weight
    return {x: w / mass for x, w in out.items()}


def vacuum(matrix, vector, d):
    values = {}
    norm = sum(x * x for x in vector)
    for x in product(range(len(matrix)), repeat=d + 1):
        factor = F(vector[x[0]] * vector[x[-1]], norm)
        values[x] = factor * prod(matrix[i][j] for i, j in zip(x, x[1:]))
    require(sum(values.values()) == 1, "基态归一化", d)
    return values


def sample(x):
    return (1 + x[0] + 2 * x[-1]) * (-1) ** x[0] + sum(x[1:-1])


def expectation(p, f):
    return sum(w * f(x) for x, w in p.items())


def check_short(records, p, base, q, d):
    z = sum(records.values())
    mean = expectation(p, sample)
    error = mean - expectation(base, sample)
    var = expectation(p, lambda x: (sample(x) - mean) ** 2)
    for gap in range(q - 2 * d + 1):
        cov = F(0)
        for x, w in records.items():
            y = x + x
            left = y[:d + 1]
            right = y[d + gap:2 * d + gap + 1][::-1]
            cov += w * (sample(left) - mean) * (sample(right) - mean)
        cov /= z
        require(0 <= cov <= var, "反射量", q, d, gap)
        require(error ** 2 <= (z - 1) * cov, "插入误差", q, d, gap)
    return q - 2 * d + 1


def check_model(name, matrix, vector, spectrum, q):
    n = len(matrix)
    require(all(x > 0 for row in matrix for x in row), name, "正核")
    require(all(sum(a * b for a, b in zip(row, vector)) == v
                for row, v in zip(matrix, vector)), name, "顶向量")
    z = lambda m: sum(x ** m for x in spectrum)
    records = closed_paths(matrix, q)
    require(sum(records.values()) == z(q), name, "闭路迹")
    count = 0
    checks = 0
    for d in range(q):
        r = q - d
        p = marginal(records, d)
        base = vacuum(matrix, vector, d)
        if 2 * d <= q:
            count += check_short(records, p, base, q, d)
        if d == 0:
            continue
        ref_records = closed_paths(matrix, 2 * d)
        require(sum(ref_records.values()) == z(2 * d), name, "参照迹", d)
        ref = marginal(ref_records, d)
        ratio = {x: (p[x] - base[x]) / ref[x] for x in p}
        by_ends = defaultdict(set)
        for x, value in ratio.items():
            by_ends[x[0], x[-1]].add(value)
        require(all(len(v) == 1 for v in by_ends.values()), name, "两端", d)
        require(expectation(ref, ratio.get) == 0, name, "中心化", d)
        k2 = expectation(ref, lambda x: ratio[x] ** 2)
        require(k2 == z(2 * d) * (z(2 * r) - 1 + (z(q) - 1) ** 2) / z(q) ** 2,
                name, "式 (17)", d)
        gap = expectation(p, ratio.get) - expectation(base, ratio.get)
        require(gap ** 2 == k2 ** 2, name, "达到上界", d)
        tv = sum(abs(p[x] - base[x]) for x in p) / 2
        require(4 * tv ** 2 <= k2, name, "总变差", d)
        if d >= r:
            require(k2 <= z(2 * r) - 1, name, "短周期", d)
        if d == r:
            require(k2 == z(q) - 1, name, "半周期", d)
        if n == 2:
            a = spectrum[1]
            require(tv == a ** r * (1 - a ** (2 * d)) / (2 * (1 + a ** q)),
                    name, "两状态总变差", d)
        if d == q - 1:
            print(f"{name}  q={q} d={d}  K²={k2}  TV={tv}")
        checks += 1
    print(f"{name}  原周期路径 {len(records)} 条，最优常数 {checks} 组，反射比较 {count} 组")


def corner_sum(matrix, w, q, cuts):
    return sum(prod(w[x[i - 1]] * w[j] if i in cuts else matrix[x[i - 1]][j]
                    for i, j in enumerate(x))
               for x in product(range(len(w)), repeat=q))


def check_cuts(matrix, w, q, expected):
    # 另一条路线用开边界路径递推，端点各乘一次 w。
    v = list(w)
    open_values = [None]
    for _ in range(q):
        open_values.append(sum(x * y for x, y in zip(v, w)))
        v = [sum(x * y for x, y in zip(row, v)) for row in matrix]
    raw = corner_sum(matrix, w, q, set())
    for length in range(1, q):
        a = corner_sum(matrix, w, q, {0})
        b = corner_sum(matrix, w, q, {length})
        c = corner_sum(matrix, w, q, {0, length})
        require(a == b == open_values[q], "单切口", length)
        require(c == open_values[length] * open_values[q - length], "双切口", length)
        if expected == "严格":
            require(c > a * b, "严格上界", length)
        elif expected == "相等":
            require(c == a * b, "相等上界", length)
        elif expected == "负谱" and length == 2:
            require(c < a * b and raw > 1, "负谱对照")
        if length == 2:
            print(f"切口检查 {expected}  q={q} l=2  exp(I)/Z={c / (a * b)}")


def check_many_states():
    # 按首末是否相同分组，直接累加两个事件的概率。
    for r in (1, 2, 4, 8, 16, 32):
        n = 1 + 4 ** r
        d = 2 * r
        a = F(1, 2)
        diagonal = lambda j: (1 + (n - 1) * a ** j) / n
        s = diagonal(d)
        p = diagonal(d) * diagonal(r) / diagonal(d + r)
        u = diagonal(d) ** 2 / diagonal(2 * d)
        tv = abs(p - s)
        k2 = tv ** 2 * (1 / u + 1 / (1 - u))
        require(k2 == (1 + a ** (2 * r)) ** 2 / (1 + a ** r) ** 2, "增长维数", r)
        require(tv == s * (n - 1) * a ** r * (1 - a ** d) / (1 + a ** r),
                "式 (20)", r)
        require(tv <= 2 * a ** r, "总变差趋零", r)
        print(f"增长维数  r={r}  K²={float(k2):.10g}  TV={float(tv):.10g}")


def main():
    basis = ((1, 2, 2), (2, 1, -2), (2, -2, 1))
    eigen = (F(1), F(1, 3), F(1, 5))
    three = [[sum(c * v[i] * v[j] / 9 for c, v in zip(eigen, basis))
              for j in range(3)] for i in range(3)]
    two = [[F(3, 4), F(1, 4)], [F(1, 4), F(3, 4)]]
    half = [[F(1, 2)] * 2 for _ in range(2)]
    check_model("非均匀基态", three, basis[0], eigen, 6)
    check_model("两状态", two, (1, 1), (F(1), F(1, 2)), 7)
    check_model("秩一", half, (1, 1), (F(1), F(0)), 4)
    check_cuts(three, (F(2), F(3), F(1)), 6, "严格")
    check_cuts(three, tuple(map(F, basis[0])), 6, "相等")
    check_cuts([[F(1, 8), F(7, 8)], [F(7, 8), F(1, 8)]], (F(2), F(1)), 6, "负谱")
    check_many_states()
    print("全部有理数检查通过。")


if __name__ == "__main__":
    main()
