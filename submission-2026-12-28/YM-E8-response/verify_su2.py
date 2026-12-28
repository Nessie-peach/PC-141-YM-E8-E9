from fractions import Fraction as F
from math import atan, cos, exp, factorial, fsum, log, pi, sin, sqrt

N, q = 24, 8
A, B = N*q, N*N
K = 12
scale = 10**65


class Interval:
    def __init__(self, lo, hi=None):
        if hi is None:
            hi = lo
        assert lo <= hi
        self.lo = F((lo * scale) // 1, scale)
        self.hi = F(-((-hi * scale) // 1), scale)

    def __add__(self, other):
        return Interval(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other):
        return Interval(self.lo - other.hi, self.hi - other.lo)

    def __mul__(self, other):
        choices = [x*y for x in (self.lo, self.hi) for y in (other.lo, other.hi)]
        return Interval(min(choices), max(choices))

    def __truediv__(self, other):
        assert other.lo > 0
        return self * Interval(1/other.hi, 1/other.lo)

    def __pow__(self, n):
        assert n >= 0
        if n == 0:
            return Interval(1)
        h = self**(n//2)
        square = h*h
        return square if n % 2 == 0 else square*self

    def value(self):
        assert 0 < self.lo <= self.hi <= self.lo * (1+F(1, 10**19))
        return float((self.lo + self.hi)/2)


def bessel(x, k):
    # 正项级数及几何余项。单独对分母取倒数前先用整数比归一。
    term = F(x, 2)**k / factorial(k)
    total = term
    for j in range(1, 226):
        term *= F(x*x, 4*j*(j+k))
        total += term
    ratio = F(x*x, 4*226*(226+k))
    assert ratio < 1
    return total, total+term*ratio/(1-ratio)


def enclosure(b):
    values = [bessel(b, k) for k in range(2*K)]
    r = [Interval(lo/values[1][1], hi/values[1][0]) for lo, hi in values]
    one = Interval(1)
    z = Interval(0)
    mean = Interval(0)
    second = Interval(0)
    gram = Interval(0)
    for k in range(1, K+1):
        z += r[k]**A
        marked = (r[k+1]*Interval(k+1) + r[k-1]*Interval(k-1)) / Interval(2*k)
        a = marked - r[2]*r[k]
        mean += r[k]**(A-1)*a
        second += r[k]**(A-2)*(a**2)
        for l in range(1, K+1):
            h = Interval(0)
            for d in range(abs(k-l)+1, k+l, 2):
                h += Interval(d)*r[d]
            gram += (h/Interval(k*l))**A
    # 式 (16) 的均值随 k 递减。远尾改用积分比较。
    hmax = sum((r[d]*Interval(d) for d in range(1, 2*K, 2)), Interval(0))/Interval(K*K)
    cutoff = 1024
    bound = (one+r[2]**2) / ((one-r[2]**2)**2)
    tail = Interval(cutoff)*hmax**(A//2)
    tail += Interval(F(cutoff, A-1))*(bound/Interval(cutoff**2))**(A//2)
    assert tail.hi < F(1, 10**38)
    gram += Interval(0, 2*K*tail.hi + tail.hi**2)
    root = r[2]**(A-2)
    # 对 k>K 保留首 K 阶的精确乘积，只对后续相邻比用 r[2]。
    extra = (r[K]**(A-2))*root/(one-root)
    z += Interval(0, extra.hi)
    mean += Interval(-2*extra.hi, 2*extra.hi)
    second += Interval(0, 4*extra.hi)
    g = Interval(B*N*N*b*b)*(second/z - (mean/z)**2)
    chi = (gram/(z**2))**B-one
    return (r[2]**(A//2)).value(), g.value(), chi.value(), (z**B).value()


def quadrature(b, nodes, steps, modes):
    # 直接在 SU(2) 类角上积分两个带标记的面。第二次计算改变三个截断参数。
    angles = [pi*(j+0.5)/nodes for j in range(nodes)]
    x = [cos(t) for t in angles]
    haar = [sin(t)**2 for t in angles]
    basis = [[sin(k*t)/(k*sin(t)) for t in angles] for k in range(1, modes+1)]

    def speed(s):
        if s == 0:
            return 0.0
        w = [v*exp(b*s*(z-1)) for v, z in zip(haar, x)]
        norm = fsum(w)
        m = fsum(v*z for v, z in zip(w, x))/norm
        zsum = 1.0
        first = second = 0.0
        for fk in basis[1:]:
            f = [v*y for v, y in zip(w, fk)]
            r = fsum(f)/norm
            mark = fsum(v*(z-m) for v, z in zip(f, x))/norm
            zsum += r**A
            first += mark*r**(A-1)
            second += mark*mark*r**(A-2)
        g = B*N**2*b**2 * (second/zsum - (first/zsum)**2)
        return (q/2)*sqrt(g)

    end = speed(1.0)
    length = (end+fsum((2+2*(j % 2))*speed(j/steps) for j in range(1, steps)))/(3*steps)
    w = [v*exp(b*(z-1)) for v, z in zip(haar, x)]
    norm = fsum(w)
    r = [fsum(v*y for v, y in zip(w, f))/norm for f in basis]
    z = fsum(t**A for t in r)
    gram = fsum((fsum(v*u*y for v, u, y in zip(w, f, h))/norm)**A for f in basis for h in basis)
    return (2*end/q)**2, (gram/z**2)**B-1, length


for b in [23, 45, 92]:
    u, g, chi, z = enclosure(b)
    ga, ca, la = quadrature(b, 80, 256, 8)
    gb, cb, lb = quadrature(b, 160, 512, 12)
    assert max(abs(ga/g-1), abs(gb/g-1)) < 1e-9
    assert max(abs(ca-chi), abs(cb-chi)) < 1e-10
    assert abs(la/lb-1) < 1e-6
    assert N*atan(u) < lb < N*u/(1-u)
    print(f"N={N}，q={q}，b={b}，κ={b*log(N)/B:.6f}。")
    print(f"区间中点 g(1)={g:.11g}，χ²={chi:.11g}，Z={z:.11g}。")
    print(f"长度数值 {lb:.11g}，两级相对差 {abs(la/lb-1):.3g}，g 相对差 {abs(gb/g-1):.3g}，χ² 绝对差 {abs(cb-chi):.3g}。")
