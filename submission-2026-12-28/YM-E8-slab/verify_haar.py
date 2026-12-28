from fractions import Fraction as F
from itertools import product, combinations
from math import comb, prod


def face(x, i, j, size):
    def step(k):
        return tuple((v+int(a == k)) % size[a] for a,v in enumerate(x))
    return frozenset(((x,i),(x,j),(step(i),j),(step(j),i)))


def slab(size, j):
    m = size[0]//2
    coeff = {}
    edges = set()
    for x in product(*(range(s) for s in size)):
        if x[0] > m:
            continue
        for i,k in combinations(range(4),2):
            if i == 0 and x[0] == m:
                continue
            sites = face(x,i,k,size)
            assert len(sites) == 4 and sites not in coeff
            edges.update(sites)
            left = (x[0],) if i == 0 else (x[0]-1,x[0])
            # 使用基本迹，记录 4X 和 4S 的系数。
            coeff[sites] = tuple(sum((2 if i == 0 else 1) for r in left if r in scope)
                                 for scope in ([j],range(m)))
    pairs = set()
    for sites,(x,_) in coeff.items():
        for edge_pair in combinations(sites,2):
            assert frozenset(edge_pair) not in pairs
            pairs.add(frozenset(edge_pair))
        if x:
            assert all(axis == 0 or start[0] not in (0,m) for start,axis in sites)
    assert len([e for e in edges if e[1] == 0 or e[0][0] not in (0,m)]) == (4*m-3)*prod(size[1:])
    return list(coeff.values())


def integrate(coeff):
    # SU(2) 基本迹至四阶 Haar 矩。由二元多项式逐面更新混合矩。
    moments = [1,0,1,0,2]
    a = [[int(i+j == 0) for j in range(3)] for i in range(3)]
    for x,s in coeff:
        for i in range(2,-1,-1):
            for j in range(2,-1,-1):
                a[i][j] += sum(comb(i,u)*comb(j,v)*x**u*s**v*moments[u+v]*a[i-u][j-v]
                               for u in range(i+1) for v in range(j+1) if u+v in (2,4))
    return a


def mean_power(x, n):
    return sum(x**i for i in range(n))/n


def correction(x, n):
    return F(1)+sum(2*(n-i)*x**i/n for i in range(1,n))


def markov(q,v):
    # 精确有理数核对每隔一次单链更新的公式。多个间隔用相同恒等式。
    nh, nf = (2*q-3)*v, 4*q*v
    x, z = 1-F(4,nh), 1-F(8,nf)
    other = (1-F(4,nf))**2
    for r,l,m in [(1,1,3),(2,3,2),(3,4,5)]:
        for step in [1,4]:
            xx,zz,oo = x**step,z**step,other**step
            # 两个批次相同则按内层间隔计数，否则按各自返回初始状态的总步数计数。
            by_lag = [F(0)]*m
            for i,j,k,h in product(range(r),range(l),range(r),range(l)):
                by_lag[0] += xx**(abs(i-k)+abs(j-h))
                for gap in range(1,m):
                    by_lag[gap] += xx**(i+j+k+h)*(zz**gap+oo**gap)/2
            direct = sum(by_lag[abs(i-j)] for i,j in product(range(m),repeat=2))/(m*r*l)**2
            exact = (correction(xx,r)*correction(xx,l)/(r*l) +
                     (mean_power(xx,r)*mean_power(xx,l))**2*
                     ((correction(zz,m)+correction(oo,m))/2-1))/m
            assert isinstance(exact,F) and direct == exact and exact >= F(1,m*r*l), (q,v,r,l,m,step)


for shape,j in [((8,4,4,4),1),((10,4,5,4),2),((12,5,4,6),3)]:
    points = prod(shape[1:])
    single = slab(shape,j)
    read = integrate([(a*x,b*t) for a,b in [(1,1),(-1,1),(0,-2)] for x,t in single])
    vx = F(9*points,8)
    vs = F((6*shape[0]-3)*points,8)
    assert read[1][1] == 0
    assert F(read[2][0],16) == 2*vx and F(read[0][2],16) == 6*vs
    h0 = F(read[2][0]**2,1024)
    h1 = F(read[2][0]*read[2][2],4096)
    assert h0 == vx**2 and h1 == vx**2*(24*vs-1)
    markov(shape[0],points)
    print(f"格子 {shape}，半周 {len(single)} 个面，H₀={h0}，H₁={h1}，6 组批次方差相等。")
