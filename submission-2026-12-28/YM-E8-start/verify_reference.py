from fractions import Fraction as F
from itertools import combinations, product
from math import prod, lcm, comb

states = list(product((-1, 1), repeat=2))
x = [a for a, b in states]
z = [a*b+a+b for a, b in states]


def mean(weights, values):
    return sum(a*b for a, b in zip(weights, values))


def variance(weights, values):
    return mean(weights, [v*v for v in values])-mean(weights, values)**2


def check(k):
    weights = [k**s for s in z]
    pi = [w/sum(weights) for w in weights]
    nu = mean(pi, z)
    mu = mean(pi, x)
    cov = mean(pi, [a*b for a, b in zip(x, z)])-mu*nu
    target = -4*mu*cov
    assert target and cov
    trans = []
    for i in range(4):
        row = [F(0)]*4
        for site in range(2):
            pair = [j for j in range(4) if states[j][site] == states[i][site]]
            for j in pair:
                row[j] += pi[j]/(2*sum(pi[p] for p in pair))
        trans.append(row)
    assert all(pi[i]*trans[i][j] == pi[j]*trans[j][i] for i, j in product(range(4), repeat=2))
    # 对 Haar 起点逐步检查两个坐标的密度振幅。
    factor = k**4
    c = k-1
    alpha = 1/factor**3-c*factor**3
    assert alpha > 0
    law = [F(1, 4)]*4
    for step in range(8):
        law = [mean(law, col) for col in zip(*trans)]
        density = [w/v for w, v in zip(law, pi)]
        # 不经浮点对数，使用 exp(a) <= 1/(1-a)。
        a = 4*c*(1-alpha/2)**(step+1)
        for i, j in product(range(4), repeat=2):
            if sum(u != v for u, v in zip(states[i], states[j])) == 1:
                assert density[i]/density[j] <= 1/(1-a)
    kernel = trans
    for _ in range(3):
        kernel = [[mean(row, col) for col in zip(*kernel)] for row in kernel]
    paths = list(product(range(4), repeat=2))
    laws = [[pi[i]*pi[j] for i, j in paths],
            [pi[i]*kernel[i][j] for i, j in paths],
            [law[i]*kernel[i][j] for i, j in paths]]
    den = lcm(*(w.denominator for dist in laws for w in dist))
    mass = [[int(w*den) for w in dist] for dist in laws]
    # 两时刻所有读数直接按原定义求和，第二条路径是独立轨迹的完整中心来源。
    for n in [3, 4]:
        roles = [(i, j, h) for i, j in combinations(range(n), 2) for h in range(n) if h not in (i, j)]
        count = len(roles)
        single = list(product(range(4), repeat=n))
        probs = [prod(pi[i] for i in row) for row in single]
        values, influence = [], []
        for row in single:
            def score(i, j, h):
                p = (x[row[i]]-x[row[j]])**2
                return p*(z[row[i]]+z[row[j]]-2*z[row[h]])
            values.append(F(sum(score(*r) for r in roles), count))
            influence.append(sum((x[row[i]]-x[row[j]])**2*(z[row[i]]+z[row[j]]-2*nu)
                                 -4*(1-mu**2)*z[row[h]] for i, j, h in roles)/count)
        r = 8*(2*cov)**2*(1-mu**2)/count
        pred = (variance(probs, values)+variance(probs, influence))/4-r/8
        assert mean(probs, values) == target and r > 0
        first = [0]*3
        second = [0]*3
        for ids in product(range(16), repeat=n):
            a, b = zip(*(paths[i] for i in ids))
            v = sum(((x[a[i]]-x[a[j]])**2*(z[a[i]]+z[a[j]]-z[a[h]]-z[b[h]])+
                     (x[b[i]]-x[b[j]])**2*(z[b[i]]+z[b[j]]-z[a[h]]-z[b[h]])) for i, j, h in roles)
            for j, dist in enumerate(mass):
                w = prod(dist[i] for i in ids)
                first[j] += w*v
                second[j] += w*v*v
        av = [F(s, den**n*2*count) for s in first]
        risks = [F(s, den**n*(2*count)**2)-2*target*m+target**2 for s, m in zip(second, av)]
        assert av[0] == av[1] == target and av[2] != target
        assert risks[0] == pred
        rho = (1-1/(2*factor))**8
        tau = (1+rho)/(1-rho)
        assert pred/tau**n <= risks[1] <= pred*tau**n
        assert risks[1]*min(density)**n <= risks[2] <= risks[1]*max(density)**n
        print(k, n, *(f"{float(s):.10g}" for s in [target, r, *risks, av[2]-target]))


print("k n D R independent stationary start mean_error")
for k in (F(101, 100), F(51, 50)):
    check(k)
