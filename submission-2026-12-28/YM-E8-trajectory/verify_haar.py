from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import prod


def geometry(shape, j):
    m = shape[0]//2
    assert 1 <= j < m-1
    links = defaultdict(list)
    faces = []
    right = set()
    for site in product(*(range(n) for n in shape)):
        t = site[0]
        for d, e in combinations(range(4), 2):
            def move(k):
                return tuple((v+(a == k)) % shape[a] for a, v in enumerate(site))
            edges = {(site, d), (site, e), (move(d), e), (move(e), d)}
            if (d == 0 and t == 2*m-1-j) or (d and t in (2*m-1-j, 2*m-j)):
                right.update(edges)
            if t > m or (d == 0 and t == m):
                continue
            x = 2*int(t == j) if d == 0 else int(t in (j, j+1))
            z = 2 if d == 0 or t not in (0, m) else 1
            for link in edges:
                links[link].append(len(faces))
            faces.append((x, z))
    assert not right.intersection(links)
    xx = sum(x*x for x, z in faces)
    zz = sum(z*z for x, z in faces)
    xz = sum(x*z for x, z in faces)
    diag = sum(x*x*z*z for x, z in faces)
    seen = set()
    near = 0
    for group in links.values():
        for i, k in combinations(group, 2):
            assert (i, k) not in seen
            seen.add((i, k))
            x, z = faces[i]
            a, b = faces[k]
            near += (x*b+z*a)**2
    far = xx*zz+xz*xz-2*diag-near
    assert min(near, far) > 0
    # 低两位分别表示 x 和 z，每项为支集大小与谱权重。
    table = {(0, 0): [(0, F(1))], (0, 3): [(0, F(xz, 16))],
             (1, 1): [(4, F(xx, 16))], (1, 2): [(4, F(xz, 16))],
             (2, 2): [(4, F(zz, 16))],
             (3, 3): [(0, F(xz*xz, 256)), (4, F(diag, 256)),
                      (6, F(near, 1024)), (7, F(3*near, 1024)), (8, F(far, 256))]}
    return table, F(xx, 16), F(zz, 16), near, far


def verify(shape, j, length, stride, model):
    table, v, w, near, far = model
    n = 4*prod(shape)
    gap = stride if stride else 4*n
    scale = n**(gap*(length-1)) if stride else 2**96
    unit = 16384*scale

    @cache
    def factor(support, lag):
        if not support or not lag:
            return scale, scale
        exponent = gap*lag
        q, rem = divmod(scale*(n-support)**exponent, n**exponent)
        if stride:
            assert not rem
        return q, q+int(rem != 0)

    @cache
    def moment(left, right, lag):
        if (left & 4) != (right & 4):
            return (0, 0)
        k = left & 4
        terms = table.get(tuple(sorted((left & 3, right & 3))), ())
        lo = hi = 0
        for size, weight in terms:
            mass = weight*16384*(v if k else 1)
            assert mass.denominator == 1
            a, b = factor(size+k, lag)
            lo += mass.numerator*a
            hi += mass.numerator*b
        return lo, hi

    def expand(i, j, k):
        for a, x, z in product((i, j), (i, j), (i, j, k)):
            coeff = (1 if a == x else -1)*(-2 if z == k else 1)
            mask = tuple(4*(a == h)+int(x == h)+2*(z == h) for h in range(4))
            yield coeff, mask

    @cache
    def cross(first, second, pilot):
        # R 的两个副本各自有主记录和中心记录两个时间下标。
        coeff = defaultdict(int)
        for c, x in expand(0, 1, 2):
            for d, y in expand(first, second, pilot):
                for t, u, s, w0 in product(range(length), repeat=4):
                    key = tuple(sorted((x[h], y[h], abs((u if h == 2 else t)-(w0 if h == pilot else s)))
                                       for h in range(4)))
                    coeff[key] += c*d
        lo = hi = 0
        for key, c in coeff.items():
            rows = [moment(*a) for a in key]
            lower = prod(a for a, b in rows)
            upper = prod(b for a, b in rows)
            lo += c*(lower if c >= 0 else upper)
            hi += c*(upper if c >= 0 else lower)
        return F(lo, length**4*unit**4), F(hi, length**4*unit**4)

    def average(roles):
        terms = [cross(*r) for r in roles]
        return tuple(sum(row)/len(terms) for row in zip(*terms))

    def all_roles(size):
        return [(a, b, k) for a, b in combinations(range(size), 2)
                for k in range(size) if k not in (a, b)]

    base = cross(0, 1, 2)
    fixed = average([(0, 1, 2), (0, 1, 3), (2, 3, 0), (2, 3, 1)])
    u3, u4 = average(all_roles(3)), average(all_roles(4))
    assert u4[1] < fixed[0] and 2*fixed[1] < base[0] and u3[1] < base[0]
    # 用 P 和 Z 各自的时间协方差独立核对式 (9)。
    p = z = F(0)
    for d in range(length):
        freq = F((length-d)*(1 if d == 0 else 2), length**2)
        a = F(factor(4, d)[0], scale)
        b = F(factor(8, d)[0], scale)
        p += freq*2*v*v*(a*a+b)
        z += freq*w*a
    assert abs(base[0]-2*fixed[0]-2*p*z) < F(1, 10**14)
    if stride:
        assert base[0]-2*fixed[0] == 2*p*z
    ratios = []
    for low, high in (fixed, u3, u4):
        assert 0 < low <= high and high-low < F(1, 10**14)
        ratios.append(f"{float(low/base[1]):.9f}")
    print(shape[0], prod(shape[1:]), j, length, gap, near, far, *ratios)
    return u3, u4


def compare(shape, model, results, prep, length):
    n = 4*prod(shape)
    cap = 4*n*(1+4*(prep+length-1))
    other = 1+(cap-3*n*(1+4*prep))//(12*n)
    y = F(1, 10**8)
    arg = 9*n*y
    assert 0 < arg < 1
    v, w = model[1:3]
    signal = (arg/(1-arg))**2*v*v*(24*w-1)

    def risk(count, size):
        intervals = []
        for i in range(1, size+1):
            lo, hi = results[i][count-3]
            a = 12*y*count*4*n*(prep+i-1)
            assert a < 1
            intervals.append((lo*(1-a), (hi+signal)/(1-a)))
        return tuple(min(col) for col in zip(*intervals))

    lower, upper = risk(4, length)
    low3, high3 = risk(3, other)
    lo, hi = lower/high3, upper/low3
    assert 0 < lo <= hi
    assert (hi < 1 if prep == 1 else lo > 1)
    print("U4/U3", prep, cap, other, length, int(10000*lo)/10000, -((-10000*hi)//1)/10000)


print("q V j M steps near far F/B U3/B U4/B")
for shape, j in [((8, 4, 4, 4), 1), ((10, 4, 4, 5), 2), ((12, 5, 4, 6), 2)]:
    model = geometry(shape, j)
    for length, step in [(2, 1), (3, 64)]:
        verify(shape, j, length, step, model)
    results = {i: verify(shape, j, i, 0, model) for i in range(1, 5)}
    compare(shape, model, results, 1, 3)
    compare(shape, model, results, 3, 1)
    compare(shape, model, results, 9, 1)
