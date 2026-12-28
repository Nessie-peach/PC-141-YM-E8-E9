from fractions import Fraction as F
from itertools import product
from math import factorial


def lower_exp(x):
    assert x >= 0
    return sum(x**i/factorial(i) for i in range(26))


def upper_exp(x):
    assert 0 <= x < 1
    return 1/(1-x)


volume = 512
y = F(1, 600*volume)
b = F(1, 100)
delta = F(10001, 10**6)
chi = F(1, 790)
assert b+72*volume*y*y <= delta
assert upper_exp(288*volume*y*y)-1 <= chi**2
assert 1-36*y-18*y*upper_exp(36*y) >= F(98, 100)
assert lower_exp(4*F(98, 100)) > 40
assert 8*b/40 <= F(1, 500)
assert lower_exp(16*(1-2*b)) > 10**6
d = 8*chi/F(7, 5)
assert (1-3*delta)*(1-d)**2 > F(95, 100)
assert upper_exp(4*delta)*(1+d)**2 < F(106, 100)
assert F(8, 3)*upper_exp(delta)*F(11, 10) < 3
assert F(8, 3)*upper_exp(delta)*11*(4*chi)**2 < F(1, 100)
penalty = upper_exp(F(7, 500))*F(1000001, 999999)**7
print("t u ratio_linear ratio_quadratic")
for t, u in product([F(0), F(16, 45)], [F(0), F(1, 360)]):
    a3 = (10+2*t)/3-u/2
    a4 = (12+4*t)/6-u/3
    s3 = 6*(1+t)-u/2
    s4 = 8*(1+t)/3-u/3
    assert min(a3, a4) > F(7, 5)**2
    lhs = F(4, 3)*F(106, 95)*a4/a3
    rhs = F(16, 9)*106*(s4-a4)/(95*(s3-a3)-300*t-1)
    assert 0 < lhs*penalty < F(96, 100)
    assert 0 < rhs*penalty < F(96, 100)
    assert lhs*penalty*F(21, 20) < F(994, 1000)
    assert rhs*penalty*F(21, 20)**2 < F(994, 1000)
    print(t, u, *(float(-((-x*penalty*10**7)//1)/10**7) for x in (lhs, rhs)))

print("J budget_per_link M4 M3max")
for k in (1, 3, 8, 9, 10, 11, 12):
    budget = 4*(4*k+9)
    size = max(m for m in range(1, budget) if 3*(4*m+9) <= budget)
    assert size == (16*k+9)//12
    if k >= 3:
        assert 5*size <= 7*k
    print(3, budget, k, size)
