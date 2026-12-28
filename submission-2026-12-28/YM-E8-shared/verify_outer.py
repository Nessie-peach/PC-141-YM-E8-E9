from fractions import Fraction as F
from itertools import product
from collections import defaultdict
from math import lcm, prod

spin = (-1, 1)


def layer(x, z):
    return x*z+x+z


def verify(m, j, k, count):
    # 整周逐构型求导，并单独按两端自旋分组。
    q = 2*m
    groups = defaultdict(lambda: [0]*4)
    partition = one = pair = total = mixed = triple = 0
    dist = [0]*m
    for path in product(spin, repeat=q):
        a = [layer(x, z) for x, z in zip(path, path[1:]+path[:1])]
        p = sum(a)
        weight = k**p
        x, u, s = a[j], a[-1-j], sum(a[:m])
        partition += weight
        one += weight*x
        pair += weight*x*u
        total += weight*p
        mixed += weight*x*p
        triple += weight*x*u*p
        for d in range(m):
            dist[d] += weight*a[0]*a[d+1]
        row = groups[path[0], path[m]]
        for i, val in enumerate((1, x, s, x*s)):
            row[i] += weight*val
    mu = one/partition
    nu = total/(2*partition)
    target = (triple-pair*total/partition-2*mu*(mixed-one*total/partition))/partition
    corr = [x/partition-mu**2 for x in dist]
    states = [(w/partition, x/w-mu, s/w-nu, h/w-nu*x/w-mu*s/w+mu*nu)
              for w, x, s, h in groups.values()]
    var_t = sum(w*t*t for w, g, t, h in states)
    assert var_t == sum(d*c*(1 if d == m else 2) for d, c in enumerate(corr, 1))
    K = corr[2*j]
    assert var_t >= min((2*j+1)*(2*j+2), m*m)*K > 0
    assert K == sum(w*g*g for w, g, t, h in states)
    # 用整数权重枚举所有有序批次。
    batches = defaultdict(F)
    for (w, g, t, h), (v, x, y, z) in product(states, repeat=2):
        batches[(g-x)*(h-z+g*y-x*t), (g-x)**2, (t+y)/2] += w*v
    den = lcm(*(x.denominator for row in batches for x in row))
    prob = lcm(*(w.denominator for w in batches.values()))
    entries = [(int(prob*w), int(h*den), int(p*den), int(t*den))
               for (h, p, t), w in batches.items()]
    b = 2*K
    h2 = sum(w*(h-target)**2 for (h, p, t), w in batches.items())
    p2 = sum(w*(p-b)**2 for (h, p, t), w in batches.items())
    d0 = sum(w*p*t for (h, p, t), w in batches.items())
    e0 = sum(w*h*t for (h, p, t), w in batches.items())
    pred = (h2+2*b*b*var_t-4*b*e0+4*(p2*var_t/2+d0*d0)/(count-1))/count
    old = (h2+4*(p2+b*b)*var_t)/count
    shared = (h2+4*(p2/count+b*b)*var_t)/count
    fourth = sum(w*g**4 for w, g, t, h in states)
    assert old-shared == 8*(count-1)*(fourth+K**2)*var_t/count**2
    assert d0 and e0
    mass = first = second = naive = 0
    for sample in product(entries, repeat=count):
        weights, hv, pv, tv = zip(*sample)
        w = prod(weights)
        val = sum(hv)*den*(count-1)-2*sum(pv[i]*tv[z] for i in range(count) for z in range(count) if i != z)
        mass += w
        first += w*val
        second += w*val**2
        naive += w*(sum(hv)*den*count-2*sum(pv)*sum(tv))
    scale = count*(count-1)*den**2
    assert mass == prob**count
    assert F(first, scale*mass) == target
    assert F(second, scale**2*mass)-target**2 == pred
    assert F(naive, (count*den)**2*mass)-target == -2*d0/count
    print(q, j, k, count, *(f"{float(x):.9g}" for x in (K, var_t, target, old, shared, pred, -2*d0/count)))


print("q j k M K Var_t D VarT VarShared VarLeave mean_error_naive")
for m, j, ratio in [(5, 2, F(4, 3)), (6, 1, F(5, 4)), (6, 2, F(3, 2))]:
    for size in (2, 3, 4):
        verify(m, j, ratio, size)
