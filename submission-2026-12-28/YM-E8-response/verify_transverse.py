from collections import Counter
from itertools import combinations, product
from math import cos, exp, fsum, pi, prod, sin


def geometry(lengths):
    def sign(p, i):
        if i < 2:
            return 1
        return (-1)**sum(p[:i])

    def shift(p, i):
        return tuple((a+int(i == j)) % lengths[j] for j, a in enumerate(p))

    count = 0
    ends = Counter()
    for p in product(*(range(n) for n in lengths)):
        for i, j in combinations(range(4), 2):
            value = sign(p, i)*sign(shift(p, i), j)*sign(shift(p, j), i)*sign(p, j)
            assert value == (1 if j == 1 else -1)
            count += 1
        for j in (2, 3):
            ends.update([p, shift(p, j)])
    assert len(ends) == prod(lengths) and set(ends.values()) == {4}
    print(f"周期格 {lengths}，{count} 个面变号规则通过，每个纵向面与四个相邻面配对。")


def local_response(b, nodes, modes):
    # 中央面由四个 Wilson 圆柱连到四个独立邻面。按圆柱卷积直接积分中心值。
    angles = [pi*(j+0.5)/nodes for j in range(nodes)]
    x = [cos(t) for t in angles]
    haar = [sin(t)**2 for t in angles]
    chars = [[sin(k*t)/sin(t) for t in angles] for k in range(2, modes+1)]

    def weights(beta):
        w = [v*exp(beta*(t-1)) for v, t in zip(haar, x)]
        norm = fsum(w)
        return [v/norm for v in w]

    wb = weights(b)
    mean = fsum(t*w for t, w in zip(x, wb))
    variance = fsum((t-mean)**2*w for t, w in zip(x, wb))
    reference = mean*variance/16
    moments = [fsum(y*w for y, w in zip(ch, wb)) for ch in chars]

    def coefficient(h):
        wh = weights(h)
        terms = []
        for k, (ch, moment) in enumerate(zip(chars, moments), 2):
            r = fsum(y*w for y, w in zip(ch, wh))/k
            terms.append(r**4 * moment)
        correction = [fsum(y*a for y, a in zip(col, terms)) for col in zip(*chars)]
        delta = [v*(4+v*(6+v*(4+v))) for v in correction]
        norm = 1+fsum(w*d for w, d in zip(wb, delta))
        return fsum(w*(t-mean)*d for w, t, d in zip(wb, x, delta))/(norm*h**4)

    c = [coefficient(h) for h in (0.2, 0.1, 0.05, 0.025)]
    assert all(3.9 < (x-reference)/(y-reference) < 4.1 for x, y in zip(c, c[1:]))
    for factor in (4, 16):
        c = [(factor*y-x)/(factor-1) for x, y in zip(c, c[1:])]
    assert abs(c[-1]/reference-1) < 1e-8
    return c[-1], reference


geometry((4, 6, 8, 4))
geometry((6, 6, 6, 6))
for b in [2, 8, 25, 100]:
    first, target = local_response(b, 96, 8)
    second, reference = local_response(b, 192, 12)
    assert abs(first/second-1) < 1e-9 and abs(target/reference-1) < 1e-9
    print(f"b={b}，中央面均值的四阶系数 {second:.11g}，与 r(b)r'(b)/16 的相对差 {abs(second/reference-1):.3g}。")
