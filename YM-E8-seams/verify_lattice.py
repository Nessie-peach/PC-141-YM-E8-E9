from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import prod


def require(ok, *where):
    if not ok:
        raise ArithmeticError(where)


def shift(x, a, lengths):
    y = list(x)
    y[a] = (x[a] + 1) % lengths[a]
    return tuple(y)


def lattice(lengths):
    incidence = defaultdict(list)
    faces = {}
    for x in product(*(range(n) for n in lengths)):
        for a, b in combinations(range(4), 2):
            face = (x, a, b)
            boundary = ((x, a), (shift(x, a, lengths), b),
                        (shift(x, b, lengths), a), (x, b))
            faces[face] = boundary
            for edge in boundary:
                incidence[edge].append(face)
    return incidence, faces


def check_geometry(lengths):
    incidence, faces = lattice(lengths)
    q = lengths[0]
    volume = prod(lengths[1:])
    require(len(faces) == 6 * volume * q, lengths, "面数")
    require(len(incidence) == 4 * volume * q, lengths, "链数")
    time = lambda e: 2 * e[0][0] + int(e[1] == 0)
    dist = lambda x, y: min(abs(x - y), 2 * q - abs(x - y))
    # 中点时间以半步为单位，逐项累加共用面的距离。
    for e, flist in incidence.items():
        require(len(flist) == 6, lengths, e)
        counts = Counter(dist(time(e), time(f)) for p in flist for f in faces[p] if f != e)
        expected = {0: 6, 1: 12} if e[1] == 0 else {0: 12, 1: 4, 2: 2}
        require(counts == expected, "梯度传播", e, counts)
    cuts = []
    for t in range(q):
        links = Counter(e for (x, a, b), edges in faces.items()
                        if a == 0 and x[0] == t for e in edges)
        require(Counter(links.values()) == {1: 6 * volume, 6: volume}, t)
        require(sum(v * v for v in links.values()) == 42 * volume, t)
        cuts.append(set(map(time, links)))
    for j in range(1, q):
        nearest = min(dist(s, t) for s in cuts[0] for t in cuts[j])
        require(nearest == 2 * (min(j, q - j) - 1), lengths, j)
    print(f"周期 {lengths}  链 {len(incidence)} 条，面 {len(faces)} 个，检查切口 {q} 层。")
    if min(lengths) >= 5:
        check_supports(incidence, faces)


def check_supports(incidence, faces):
    # 未成对的横向链必须再有一面，选择其中任意一条并列举全部可能。
    def extend(selected, seen, solutions):
        if selected in seen:
            return
        seen.add(selected)
        counts = Counter(e for p in selected for e in faces[p] if e[1] >= 2)
        singletons = [e for e, count in counts.items() if count == 1]
        if not singletons:
            solutions.add(selected)
            return
        if len(selected) == 4:
            return
        for face in incidence[min(singletons)]:
            if face not in selected:
                extend(selected | {face}, seen, solutions)

    origin = (0,) * 4
    sizes = []
    for a, b in combinations(range(4), 2):
        if b < 2:
            continue
        solutions = set()
        extend(frozenset({(origin, a, b)}), set(), solutions)
        for group in solutions:
            require(len(group) == 4, "小于四面", group)
            require(Counter((i, j) for _, i, j in group) == {(0, b): 2, (1, b): 2}, group)
            degree = Counter(e for p in group for e in faces[p] if e[1] >= 2)
            require(len(degree) == 4 and set(degree.values()) == {2}, degree)
        sizes.append(len(solutions))
    require(sizes == [2, 2, 2, 2, 0], "四面支集", sizes)
    maximum = max(sum(len(incidence[e]) - 1 for e in edges if e[1] >= 2)
                  for edges in faces.values())
    require(maximum == 20, "相邻面数", maximum)
    print(f"固定五种起始面的合格支集数 {sizes}，最大相邻面数 {maximum}。")


def multiply(p, q):
    a, b, c, d = p
    x, y, z, w = q
    return (a * x - b * y - c * z - d * w,
            a * y + b * x + c * w - d * z,
            a * z - b * w + c * x + d * y,
            a * w + b * z - c * y + d * x)


def inverse(p):
    return (p[0], -p[1], -p[2], -p[3])


def holonomy(path):
    value = (1, 0, 0, 0)
    for link in path:
        value = multiply(value, link)
    return value


def check_four_faces():
    # 每个横向四元数在被积式中恰为二次，四个坐标轴再平均可精确积分。
    basis = [tuple(int(i == j) for j in range(4)) for i in range(4)]
    one, i, j, k = basis
    a = (F(3, 5), F(4, 5), 0, 0)
    b = (F(5, 13), 0, F(12, 13), 0)
    c = (F(1, 2),) * 4
    rings = [(one,) * 4, (i, j, k, one), (a, b, c, i),
             (b, c, a, j), (one, a, i, j)]
    integral = []
    for x, y in product(rings, repeat=2):
        require(holonomy(x + tuple(map(inverse, x[::-1]))) == one, x)
        total = F(0)
        for links in product(basis, repeat=4):
            factor = 1
            for s in range(4):
                face = (x[s], links[(s + 1) % 4], inverse(y[s]), inverse(links[s]))
                factor *= holonomy(face)[0]
            total += factor
        value = total / (4 ** 4)
        expected = F(holonomy(x)[0] * holonomy(y)[0], 64)
        require(value == expected, "四面 Haar 积分", x, y, value, expected)
        integral.append(value)
    require(min(integral) == -F(1, 64) and max(integral) == F(1, 64), "积分端点")
    require(any(0 < z < F(1, 64) for z in integral), "非平凡环")
    print(f"四面 Haar 积分 {len(integral)} 组，每组 256 项，范围 [{min(integral)}, {max(integral)}]。")


def check_constants():
    # 在 x=cos(theta) 坐标直接求导。乘以 1-x² 后，差对 x 至多四次，对 r 至多二次。
    count = 0
    for eta, x, r in product((0, 1), (F(k, 4) for k in range(-3, 4)), (0, 1, 8, 91)):
        c = F(1 + eta, 5)
        m = 1 - x * x
        first = -x / m - c * r
        second = -1 / m ** 2 + 2 * c * r * x / m + (c * r) ** 2
        value = -m * second - (r * m - 3 * x) * first + 2 / m + eta * r * x
        require(value == 3 + c * (1 - c) * r ** 2 * m, "单链方程", eta, x, r)
        count += 1
    b = F(1, 8)
    gamma = F(3, 2) - 9 * b
    cost = b * ((4 + F(1, 4)) / 2 + 2 + F(1, 2) - 3)
    require(gamma == F(3, 8) and cost == F(13, 64), "传播代价")
    require(21 * b ** 2 * 4 / (gamma - cost) == F(84, 11), "式 (12)")
    volume = 256 ** 3
    direct2 = F(9, 4) * b ** 2 * 21 * volume * gamma / (gamma - cost) ** 2 / 4 ** 30
    require(direct2 == F(9 * 126, 121) * volume / 4 ** 30, "式 (16)")
    require(direct2 < F("1.17e-5") ** 2, "Hellinger 上界")
    log_z = F(84 * volume, 11 * 2 ** 64)
    # 对 0 < x < 1，exp(x)-1 <= x/(1-x)。
    require(log_z / (1 - log_z) < 4 * F("1.32e-6") ** 2, "总变差上界")
    radius = F(1, 2 ** 34)
    term = 2 * radius * 2 ** 21
    require(term * 400 < 1 and term / (1 - 400 * term) == F(1, 3696), "解析半径")
    print(f"单链恒等式 {count} 点通过。式 (12)、(16)、(21) 的常数和解析半径通过。")


if __name__ == "__main__":
    check_constants()
    for box in ((4, 4, 4, 4), (5, 4, 6, 5), (6, 6, 6, 6)):
        check_geometry(box)
    check_four_faces()
    print("全部格点几何与群积分检查通过。")
