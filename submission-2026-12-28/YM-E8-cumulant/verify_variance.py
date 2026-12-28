from fractions import Fraction as F
from itertools import product, combinations
from math import prod

# 两个条件环境，给定环境时各层独立，方差随层变化。
q = 8
edges = list(combinations(range(q), 2))
triples = list(combinations(range(q), 3))
for kind in ("单对", "平移", "三位置", "行和为零"):
    w = {}
    for i, j in edges:
        d = min(j-i, q-j+i)
        value = {"单对": int((i,j) == (0,4)), "平移": F(int(d == 4), 4),
                 "三位置": {2:F(1,16),3:F(-1,2),4:F(9,8)}.get(d,0),
                 "行和为零": int(d == 2)-int(d == 3)}[kind]
        w[i,j] = F(value)
    assert sum(w.values()) == int(kind != "行和为零")
    triple = {(i,j,k):w[i,j]+w[i,k]+w[j,k] for i,j,k in triples}
    norm = sum(x*x for x in w.values())
    rest = sum(sum(w[p] for p in edges if i in p)**2 for i in range(q))
    assert sum(x*x for x in triple.values()) == (q-4)*norm+rest
    assert (rest == 0) == (kind == "行和为零")
    for env in (-1, 1):
        means = [env*F(i+1, 12) for i in range(q)]
        var = [1-x*x for x in means]
        p2 = sum(v*v*prod(var[i] for i in pair) for pair,v in w.items())
        p3 = sum(v*v*prod(var[i] for i in group) for group,v in triple.items())
        assert p2 > 0 and p3 > 0
        mass = F(0)
        totals = [F(0)]*8
        for x in product((-1,1), repeat=q):
            prob = prod((1+a*b)/2 for a,b in zip(x,means))
            mass += prob
            z = [a-b for a,b in zip(x,means)]
            pair = sum(v*x[i]*x[j] for (i,j),v in w.items())
            third = (pair-F(2,7))*sum(x)
            a = sum(v*z[i]*z[j] for (i,j),v in w.items())
            b = sum(v*z[i]*z[j]*z[k] for (i,j,k),v in triple.items())
            for i,t in enumerate([pair,third,pair**2,third**2,pair*a,third*b,a*a,b*b]):
                totals[i] += prob*t
        assert mass == 1
        assert totals[4] == totals[6] == p2 <= totals[2]-totals[0]**2
        assert totals[5] == totals[7] == p3 <= totals[3]-totals[1]**2
    print(f"{kind}，权重平方和 {norm}，式 (25) 附加项 {rest}，两个环境的 512 个构型通过。")
