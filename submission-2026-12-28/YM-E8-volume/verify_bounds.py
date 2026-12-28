from fractions import Fraction as F
from itertools import product
from math import comb, factorial


def exp_lower(x):
    return sum(x**j/factorial(j) for j in range(55))


def partitions(n):
    row = [1]
    for i in range(1, n+1):
        row = [0]+[row[j-1]+j*row[j] for j in range(1, i)]+[1]
    return sum(row[j]*factorial(j-1) for j in range(1, n+1))


def bound(h):
    if h % 2:
        return 0
    if h == 4:
        return partitions(4)
    if h == 6:
        return 150+4*factorial(5)
    assert h in (8, 10)
    total = 0
    for s in (0, 6, 8, 10):
        if s > h:
            continue
        p = (h-s)//2
        b = p+int(s != 0)
        ways = comb(h, s)*factorial(2*p)//(factorial(p)*2**p)
        shapes = 1 if not s else (4 if s == 6 else 5**(s-1))*factorial(s-1)
        tree = 1 if b == 1 else 21**(b-1)*max(1, s)*(s+p)**(b-2)
        total += ways*shapes*partitions(b)*tree
    return total


y = F(1, 50000)
eps = {2:F(4, 10**8), 3:F(4, 10**4), 4:F(2, 10**8), 5:F(15, 10**5), 6:F(25, 10**5)}
print("B4 B6 B8 B10", *(bound(i) for i in range(4, 11, 2)))
print("order upper limit")
for r, cap in eps.items():
    small = sum(bound(h)*y**(h-r)/factorial(h-r) for h in range(r+1, 12))
    assert 42*y*3*13/(13-r) < F(1, 200)
    tail = 42**11*12**10*y**(12-r)/factorial(12-r)*F(200, 199)
    upper = F(6, 8**(r-2))*(small+tail)
    assert upper < cap
    print(r, f"{float(upper):.10g}", float(cap))
d = eps[2]
root_t = F(3, 5)
assert root_t**2 >= F(16, 45)
assert d*(root_t+2*d)**2+4*d*root_t+4*d**2 < F(111, 10**9)
e6 = eps[6]+11*eps[3]**2+15*((1+d)**3-1)+15*(eps[4]*(1+d)+d)
assert e6 < F(26, 100000)
assert F(8, 3)*(1+d)*F(11, 10) <= 3
assert F(8, 3)*(1+d)*11*(2*d)**2 < F(1, 100)
assert exp_lower(4*(2-2016*y)) > 2000
assert 1-36*y-18*y/(1-36*y) > F(99, 100)
assert (1-12*y)*(1-18*12*y)*F(101, 100) > 1
assert 4/(3*(1-12*y)) < F(7, 5)
# 反例所需的指数下界。由 exp(x) <= (1-x/n)^(-n)。
assert (1-F(16*2048, 2044*1000))**1000 > F(1, 10**8)
assert F(1, 8*10**8) > F(612, 10**12)
# 固定准备期反例和两种中心的直接比较。
eta = F(2*4*2*7*64*3, 10**12)
assert 48**2*eta < F(1, 9)
amplitude = 6*64
assert amplitude*(F(1, 8*10**8)-F(612, 10**12)) > F(24, 10**8)
assert (12**2+8*24**2)*512 < 1560**2
assert 2*eps[3]*72*10 < 1
assert 16*amplitude**2*1560+1 < 4*10**9
assert F(24, 10**8)*36*10**15 > 8*10**9
tau = F(2001, 1999)
assert tau*F(4, 3)*F(103, 97)*F(4, 9) < F(64, 100)
assert tau**4*(1+F(103, 97)*F(3, 4))/2 < F(91, 100)
factor = F(2001, 1999)**7*F(1000, 993)
print("t u ratio_4_3 ratio_7_5")
for t, u in product([F(0), F(16, 45)], [F(0), F(1, 360)]):
    a3 = (10+2*t)/3-u/2
    a4 = (12+4*t)/6-u/3
    s3 = 6*(1+t)-u/2
    s4 = 8*(1+t)/3-u/3
    assert s4/s3 <= F(4, 9)
    assert max(a3/s3, a4/s4) <= F(3, 4)
    assert 256*e6 < F(3, 100)*min(s3, s4)
    assert max(a3, a4)+64*e6 < 4
    assert 64*e6+4*(5*d)+(5*d)**2 < F(3, 100)*min(a3, a4)
    ratios = []
    for length, goal in [(F(4, 3), F(92, 100)), (F(7, 5), F(97, 100))]:
        c1 = length*103*a4/(97*a3)
        c2 = length**2*103*(s4-a4)/(97*(s3-a3)-300*t-1)
        assert min(c1, c2) > 0 and max(c1, c2)*factor < goal
        ratios.append(-((-max(c1, c2)*factor*10**7)//1)/10**7)
    print(t, u, *ratios)
