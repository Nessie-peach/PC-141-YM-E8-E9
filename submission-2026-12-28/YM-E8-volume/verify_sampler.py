from collections import defaultdict
from itertools import combinations, product
from math import exp, fsum, hypot
from random import Random


def haar(rng):
    w, x, y, z = (rng.gauss(0, 1) for _ in range(4))
    length = hypot(w, x, y, z)
    return complex(w, x)/length, complex(y, z)/length


def mul(q, p):
    a, b = q
    c, d = p
    return a*c-b*d.conjugate(), a*d+b*c.conjugate()


def dagger(q):
    return q[0].conjugate(), -q[1]


def graph(shape):
    sites = list(product(*(range(n) for n in shape)))
    edges = [(x, d) for x in sites for d in range(4)]
    index = {e: i for i, e in enumerate(edges)}
    plaquettes = []
    around = defaultdict(list)

    def shift(x, d):
        return tuple((a+int(j == d)) % shape[j] for j, a in enumerate(x))

    for x in sites:
        for i, j in combinations(range(4), 2):
            row = (index[x, i], index[shift(x, i), j], index[shift(x, j), i], index[x, j])
            plaquettes.append(row)
            for e in row:
                around[e].append(row)
    adjacent = [sorted(set().union(*around[e])-{e}) for e in range(len(edges))]
    assert all(len(a) == 18 for a in adjacent)
    return plaquettes, around, adjacent, [(x, shift(x, d)) for x, d in edges]


def trace(field, row):
    i, j, k, h = row
    return mul(mul(field[i], field[j]), dagger(mul(field[h], field[k])))[0].real


def local(field, rows, e, q):
    # 循环平移到目标链，沿正向或反向读其余三条链。
    total = 0.0
    for row in rows:
        pos = row.index(e)
        value = q if pos < 2 else dagger(q)
        for step in range(1, 4):
            i = (pos+step) % 4
            u = field[row[i]]
            value = mul(value, u if i < 2 else dagger(u))
        total += value[0].real
    return total


def generate(graph_data, y, rng):
    _, around, adjacent, _ = graph_data
    n = len(adjacent)
    active = list(range(n))
    pending = set(active)
    history = []
    c = exp(-12*y)
    while active:
        i = rng.randrange(len(active))
        edge = active[i]
        active[i] = active[-1]
        active.pop()
        pending.remove(edge)
        q, u = haar(rng), rng.random()
        history.append((edge, q, u))
        if u > c:
            for a in adjacent[edge]:
                if a not in pending:
                    pending.add(a)
                    active.append(a)
    field = [None]*n
    choices = []
    probes = 0
    for e, q, u in reversed(history):
        trials = [(q, u)]
        if u > c:
            probes += 1
            assert all(field[h] is not None for h in adjacent[e])
            while u > exp(y*(local(field, around[e], e, q)-6)):
                q, u = haar(rng), rng.random()
                trials.append((q, u))
        choices.append((e, trials))
        field[e] = q
    assert all(q is not None for q in field)
    # 保留同一组候选，用完整面迹直接重放，从两个不同的过去开始。
    for initial in [[(1+0j, 0j)]*n, [haar(rng) for _ in range(n)]]:
        for e, trials in choices:
            accepted = []
            for q, u in trials:
                initial[e] = q
                score = fsum(trace(initial, row) for row in around[e])
                assert abs(score-local(initial, around[e], e, q)) < 1e-12
                accepted.append(u <= exp(y*(score-6)))
            assert accepted == [False]*(len(trials)-1)+[True]
        assert initial == field
    return field, len(history), probes, sum(len(row) for e, row in choices)


def verify(shape, y, repeat):
    rng = Random(20261228)
    data = graph(shape)
    rows, _, _, endpoints = data
    n = len(endpoints)
    events = probes = draws = 0
    for _ in range(repeat):
        sample, count, hits, cost = generate(data, y, rng)
        events += count
        probes += hits
        draws += cost
        g = {x: haar(rng) for x, z in endpoints}
        transformed = [mul(mul(g[x], u), dagger(g[z])) for u, (x, z) in zip(sample, endpoints)]
        assert max(abs(trace(sample, r)-trace(transformed, r)) for r in rows) < 1e-12
    assert repeat*n <= events <= draws
    if y == 0:
        assert events == repeat*n and probes == 0
    print(shape, y, repeat, events, probes, draws)
    return probes


print("shape y repeats events dependent proposals")
verify((8, 4, 4, 4), 0, 1)
assert sum(verify(shape, 0.00002, 4) for shape in
           [(8, 4, 4, 4), (10, 4, 4, 5), (12, 5, 4, 6)]) > 0
