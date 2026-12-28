from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import lcm

spin = (-1, 1)


def action(b, x):
    return b + (2 + b) * x


def mean(law, f):
    return sum(p * f(*state) for state, p in law.items())


def integer_law(law):
    assert sum(law.values()) == 1
    den = lcm(*(p.denominator for p in law.values()))
    return {s: int(p * den) for s, p in law.items()}


def trajectories(k, outer, inner):
    weight = {(b, x): k**action(b, x) for b, x in product(spin, repeat=2)}
    z = {b: sum(weight[b, x] for x in spin) for b in spin}
    norm = sum(t*t for t in z.values())
    law = {(b, x, u): weight[b, x]*weight[b, u]/norm for b, x, u in product(spin, repeat=3)}
    mu = mean(law, lambda b, x, u: x)
    nu = mean(law, lambda b, x, u: action(b, x))
    # 在整个系统中对两个矩直接求导。
    def score(b, x, u):
        return action(b, x) + action(b, u) - 2*nu
    target = mean(law, lambda b, x, u: (x*u-2*mu*x)*score(b, x, u))
    cov = mean(law, lambda b, x, u: x*u) - mu**2
    assert target and cov > 0
    rows, center = defaultdict(F), defaultdict(F)
    for a, d in product(law, repeat=2):
        mass = law[a]*(outer*(a == d)+(1-outer)*law[d])
        for y, w in product(spin, repeat=2):
            p = mass
            xs, ss, us = [], [], []
            for (b, x, u), v in [(a, y), (d, w)]:
                p *= inner*(v == x)+(1-inner)*weight[b, v]/z[b]
                xs.extend([x, v])
                ss.extend([action(b, x), action(b, v)])
                us.extend([u, u])
            rows[tuple(xs), tuple(ss), tuple(us)] += p
            center[tuple(ss)] += p
    return integer_law(rows), integer_law(center), target, cov, nu


def covariance(law):
    total = sum(law.values())
    avg = [F(sum(p*x[i] for x, p in law.items()), total) for i in range(4)]
    return [[F(sum(p*x[i]*x[j] for x, p in law.items()), total)-avg[i]*avg[j]
             for j in range(4)] for i in range(4)]


def verify(k, outer, inner):
    rows, center, target, cov, nu = trajectories(k, outer, inner)
    active, coeff = defaultdict(int), defaultdict(int)
    for (x, s, u), a in rows.items():
        for (y, t, v), d in rows.items():
            p = tuple((i-j)*(g-h) for i, j, g, h in zip(x, y, u, v))
            r = sum(c*(i+j) for c, i, j in zip(p, s, t))
            active[p, r] += a*d
            coeff[p] += a*d
    # 直接按三条轨迹枚举，保留分母 16。
    total = sum(active.values()) * sum(center.values())
    first, second = [0]*4, [0]*4
    oracle = 0
    for (p, r), a in active.items():
        oracle += a*(F(r, 4)-nu*sum(p)/2)**2
        for z, d in center.items():
            old = 4*(r-2*sum(i*j for i, j in zip(p, z)))
            local = 4*(r-sum(sum(p[i:i+2])*sum(z[i:i+2]) for i in (0, 2)))
            shared = 4*r - 2*sum(p)*sum(z)
            aligned = 4*(r-sum(sum(p[i::2])*sum(z[i::2]) for i in (0, 1)))
            for j, val in enumerate((old, local, shared, aligned)):
                first[j] += a*d*val
                second[j] += a*d*val*val
    assert all(F(x, 16*total) == target for x in first)
    v, local, vc, va = [F(x, 256*total)-target**2 for x in second]
    ap, az = covariance(coeff), covariance(center)
    vp, vz = [sum(map(sum, c))/16 for c in (ap, az)]
    common = oracle/sum(active.values())-target**2+16*cov**2*vz
    assert common > oracle/sum(active.values())-target**2
    assert v == common+sum(ap[i][j]*az[i][j] for i in range(4) for j in range(4))/4
    assert vc == common+4*vp*vz
    assert v > vc > 0
    f = sum(ap[i][j]*az[i][j] for i in range(2) for j in range(2))/4
    assert v-vc >= 2*f*(1-(1+outer)**2/2)
    if outer == inner == 0:
        g = (ap[0][0]+ap[0][1])*(az[0][0]+az[0][1])/4
        assert v-local == 2*(f-g) and local-vc == g
    loss = sum((ap[i][j]-ap[i][j+2])*(az[i][j]-az[i][j+2])
               for i in range(2) for j in range(2))/4
    assert v-va == loss and loss >= f*(1-outer)**2 > 0
    print(k, outer, inner, *(f"{float(x):.9g}" for x in (target, v, local, vc, va, 16*cov**2*vz)))


print("k outer inner D VarT VarLocal VarShared VarAligned common_center")
for ratio in (F(3, 2), F(2)):
    for rates in [(F(0), F(0)), (F(1, 3), F(1, 4)), (F(1, 5), F(1, 3)), (F(19, 20), F(5, 6))]:
        verify(ratio, *rates)
