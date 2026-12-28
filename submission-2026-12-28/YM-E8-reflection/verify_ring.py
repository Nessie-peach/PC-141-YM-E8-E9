from fractions import Fraction as F
from itertools import product

# q×3×1×1 的 Z₂ Wilson 格。直接按空间链配置收缩。
rows = list(product((-1, 1), repeat=3))


def multiply(a, b):
    cols = list(zip(*b))
    return [[sum(x*y for x, y in zip(row, col)) for col in cols] for row in a]


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def readings(t, d, q):
    size = len(t)
    powers = [[[int(i == j) for i in range(size)] for j in range(size)]]
    for _ in range(q):
        powers.append(multiply(powers[-1], t))
    total = trace(powers[q])
    mean = F(trace(multiply(powers[q-1], d)), total)
    m = q//2
    values = []
    for j in range(m-1):
        left = multiply(powers[m-1-j], d)
        right = multiply(powers[m-1+j], d)
        values.append(F(trace(multiply(left, right)), total)-mean**2)
    return values


def direct(k, q):
    def walls(x):
        return sum(x[i] != x[i-1] for i in range(3))
    def exponent(x, y):
        return (walls(x)+walls(y))//2 + sum(i != j for i, j in zip(x, y))
    ex = [[exponent(x, y) for y in rows] for x in rows]
    t = [[k**(5-n) for n in row] for row in ex]
    d = [[-2*n*k**(5-n) for n in row] for row in ex]
    ring = readings(t, d, q)
    # 轴向三个时间面的乘积固定为相邻空间环符号的乘积。
    ax = [[0, 0], [0, 0]]
    mark = [[0, 0], [0, 0]]
    for i, j in product(range(2), repeat=2):
        for x in rows:
            if x[0]*x[1]*x[2] == (-1)**(i+j):
                n = x.count(-1)
                ax[i][j] += k**(3-n)
                mark[i][j] += -2*n*k**(3-n)
    return [x+2*y for x, y in zip(readings(ax, mark, q), ring)]


def polynomial(u, coeff):
    value = sum(c*u**j for j, c in enumerate(coeff))
    derivative = sum(-2*j*c*u**j for j, c in enumerate(coeff))
    return value, derivative


def modes(k, q):
    # 独立的自旋反演与置换分解。幂和递推消去二次根式。
    u = F(1, k)
    total = first = second = F(0)
    sector = []
    axial = []
    for sign in (1, -1):
        a, da = polynomial(u, [1, 0, 0, sign])
        b, db = polynomial(u, [0, 0, 1, sign])
        c, dc = polynomial(u, [0, 0, 1, 2*sign, 2, sign])
        r, dr = polynomial(u, [0, 0, 1, -sign, -1, sign])
        s, ds = a+c, da+dc
        p, dp = a*c-3*b*b, da*c+a*dc-6*b*db
        gap2 = s*s-4*p
        assert min(p, gap2, r) > 0
        trace0, trace1 = 2, s
        diff0, diff1 = 0, 1
        for _ in range(2, q+1):
            trace0, trace1 = trace1, s*trace1-p*trace0
            diff0, diff1 = diff1, s*diff1-p*diff0
        h, w = dp/p, 2*ds-s*dp/p
        total += trace1+2*r**q
        first += (h*trace1+w*diff1)/2+2*dr*r**(q-1)
        second += ((h*h+w*w/gap2)*trace1+2*h*w*diff1)/4+2*dr**2*r**(q-2)
        off = 3*((a-c)*db-b*(da-dc))**2/gap2
        sector.append((gap2/(2*p), 4*p**(q//2-1)*off))
        axial.append(((1+sign*u)**(3*q), -6*sign*u/(1+sign*u)))
    az = sum(p for p, _ in axial)
    constant = 2*(second/total-(first/total)**2)
    constant += sum(p*x*x for p, x in axial)/az-(sum(p*x for p, x in axial)/az)**2
    return constant, [(x, v/total) for x, v in sector]


def chebyshev(j, x):
    a, b = F(1), x
    for _ in range(j):
        a, b = b, 2*x*b-a
    return a


def check(k, q):
    c = direct(k, q)
    d, spectral = modes(k, q)
    assert d > 0 and all(x > 0 and v > 0 for x, v in spectral)
    for j, value in enumerate(c):
        assert value == d+sum(v*chebyshev(j, 1+x) for x, v in spectral), (k, q, j)
    t = c[1]-c[0]
    s = (c[2]-4*c[1]+3*c[0])/2
    u3 = c[0]-t*t/s
    assert d < u3 < c[0]
    # 用两根的乘积构造五读数证书，直接按反射矩阵二次型验算。
    x, y = [node for node, weight in spectral]
    w = [1+1/x+1/y+F(3, 2)/(x*y), -(2+x+y)/(x*y), 1/(2*x*y)]
    assert sum(w) == 1
    u5 = sum(w[i]*w[j]*(c[i+j]+c[abs(i-j)])/2 for i, j in product(range(3), repeat=2))
    assert u5 == d
    for radius in (F(0), t/100, t/4, t/2, t):
        top = c[0]+radius
        robust = top-max(F(0), t-2*radius)**2/(s+4*radius)
        assert d <= u3 <= robust <= top and ((robust < top) == (2*radius < t))
    print(f"exp(2y)={k}，q={q}，(C₀−U₃)/C₀={float(1-u3/c[0]):.8g}，(U₃−D)/C₀={float((u3-d)/c[0]):.8g}，U₅=D。")
    return len(c)


count = sum(check(k, q) for k, q in product([2, 3, 5], [12, 16, 24, 32]))
print(f"直接求和与谱分解的 {count} 个读数完全相等，60 组半径判据通过。")
