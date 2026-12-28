from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import prod

spins = (-1, 1)


def scores(path):
    return [a*b+a+b for a, b in zip(path, path[1:])]


def full(m, j, k):
    # 整周直接求和，对配分函数和两个矩分别求导。
    a = [0]*6
    for path in product(spins, repeat=2*m):
        seq = scores(path+path[:1])
        p, x, y = sum(seq), seq[j], seq[-1-j]
        weight = k**(p+2*m)
        for i, val in enumerate((1,x,x*y,p,p*x,p*x*y)):
            a[i] += weight*val
    _, ex, pair, ep, m1, m2 = [F(x, a[0]) for x in a]
    return a[0], pair-ex**2, m2-pair*ep-2*ex*(m1-ex*ep)


def halves(m, j, k):
    data = []
    for left, right in product(spins, repeat=2):
        law = Counter()
        for path in product(spins, repeat=m-1):
            seq = scores((left,)+path+(right,))
            law[seq[j],sum(seq)] += k**(sum(seq)+m)
        data.append(law)
    return data


def bank(laws, fn):
    out = Counter()
    for points in product(*laws):
        out[fn(*points)] += prod(law[x] for law,x in zip(laws,points))
    return out


def moments(law):
    z = sum(law.values())
    avg = F(sum(a*w for a,w in law.items()),z)
    return avg, F(sum(a*a*w for a,w in law.items()),z)-avg**2


def repeated(law, n):
    # 整数卷积，直接枚举均值的分布。
    total = Counter({0:1})
    for _ in range(n):
        total = bank((total,law), lambda x,y:x+y)
    a,v = moments(total)
    return a/n, v/n**2


def run(m,j,k):
    z, target, derivative = full(m,j,k)
    laws = halves(m,j,k)
    assert sum(sum(law.values())**2 for law in laws) == z
    means = [F(0),F(0)]
    coeff = [[F(0)]*4 for _ in means]
    counts = [(1,1),(2,3),(3,2)]
    check = [[F(0)]*len(counts) for _ in means]
    miss = F(0)
    for x,y,t in product(laws,repeat=3):
        weight = F(prod(sum(law.values())**2 for law in (x,y,t)),z**3)
        u = bank((x,y), lambda a,b:a[0]-b[0])
        w = bank((x,y,t), lambda a,b,c:(a[0]-b[0])*(a[1]+b[1]-2*c[1]))
        a,v = moments(u)
        for i,law in enumerate((u,w)):
            factor = F(1,2) if i == 0 else F(1)
            b,h = moments(law)
            means[i] += weight*a*b*factor
            for idx,val in enumerate((a*a*b*b,v*b*b,a*a*h,v*h)):
                coeff[i][idx] += weight*val*factor**2
            for idx,(r,l) in enumerate(counts):
                a1,v1 = repeated(u,r)
                b1,h1 = repeated(law,l)
                check[i][idx] += weight*(a1*a1+v1)*(b1*b1+h1)*factor**2
    assert means == [target, derivative] and target > 0 and derivative != 0
    raw = [moments(bank((law,),lambda a:a[0]))[0] for law in laws]
    prob = [F(sum(law.values())**2,z) for law in laws]
    mean = sum(x*p for x,p in zip(raw,prob))
    for law,p,x in zip(laws,prob,raw):
        s = moments(bank((law,),lambda a:a[1]))[0]
        xs = moments(bank((law,),lambda a:a[0]*a[1]))[0]
        miss += 2*p*(x-mean)*(xs-x*s)
    assert miss != derivative
    for i in range(2):
        a,b,c,h = coeff[i]
        a -= means[i]**2
        assert min(a,b,c,h) > 0
        for idx,(r,l) in enumerate(counts):
            assert check[i][idx]-means[i]**2 == a+b/r+c/l+h/(r*l)
        if i == 0:
            fourth = sum(p*(x-mean)**4 for p,x in zip(prob,raw))
            assert a == (fourth+target**2)/2
    print(f"q={2*m}，j={j}，k={k}，K={float(target):.8g}，导数={float(derivative):.8g}，切口分布项={float(derivative-miss):.8g}，6 组方差相等。")


for setup in [(4,1,2),(5,2,2),(5,1,3)]:
    run(*setup)
