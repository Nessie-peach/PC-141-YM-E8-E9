from fractions import Fraction as F
from itertools import product
from math import factorial


def exp_lower(x):
    return sum(x**i/factorial(i) for i in range(60))


y = F(1, 10**24)
b = 12*y
a = F(99, 100)
assert 1-324*b >= a
assert 4*4*6 <= 10**2 and 4*16*96 <= 80**2
assert 4*6*86**2 <= 422**2
# 用 exp(x) >= 1+x 和 exp(x) <= 1/(1-x) 控制正向和反向几何和。
assert (1/a+F(1, 2048))/(1-a/2048) < F(102, 100)
assert 1/(2*a)+F(1, 2048) < 1
assert 84*F(102, 100) <= 86
assert (12800+67520)*12*F(102, 100) < 1000**2
assert 2*3**25*4**48*factorial(48) < 140**48
assert exp_lower(2*a*F(21, 23)) > 6
assert 1000**46*y**11 < 1
err = F(23, 10**10)
assert 200**46*y**21 < err**46
assert (48*140**2+16*140)*err < F(23, 10000)
tau = F(2001, 1999)
assert (tau**-2-F(23, 10000))**2 > F(99, 100)
assert (tau**2+F(23, 10000))**2 < F(101, 100)
assert exp_lower(4*(1-18*y)) > 32
margin = F(1, 10**6)
assert 4*36**2*(144*margin/31)**2 < margin
assert 4/(3*(1-b))+F(1, 24) < F(7, 5)
assert 4*(1+4/(1-b)) < 3*9
d = F(4, 10**8)
assert (1-d)**2-F(2, 10**8)+F(1, 3)*(1-d)**2 > 1
assert (1-F(16*2048, 2044*1000))**1000 > F(2, 10**8)
assert F(1, 8)-612*y > F(1, 10)
assert 384**2 > 30**2*96
assert F(99, 100)*2*(3*10**6)**2 > 10**12
factor = F(101, 99)
print("t u common candidate long same")
for t, u in product([F(0), F(16, 45)], [F(0), F(1, 360)]):
    a3, a4 = (10+2*t)/3-u/2, (12+4*t)/6-u/3
    s3, s4 = 6*(1+t)-u/2, 8*(1+t)/3-u/3
    assert max(a3/s3, a4/s4) <= F(3, 4)
    assert F(101, 100)*F(103, 100)*max(s3, s4) < 9
    for av, sv in ((a3, s3), (a4, s4)):
        assert F(97, 100)*av > 1
        assert F(97, 100)*(sv-av) > 3*t+F(1, 100)
    den = F(97, 100)*(s3-a3)-3*t-F(1, 100)
    vals = []
    for scale, goal in ((F(4, 3), F(92, 100)), (F(7, 5), F(97, 100))):
        first = scale*103*a4/(97*a3)
        second = scale**2*(F(103, 100)*(s4-a4)+margin)/den
        ratio = factor*max(first, second)
        assert ratio < goal
        vals.append(ratio)
    long = factor*F(4, 3)*(103*(a4+(s4-a4)/12)+100*margin)/(97*a3)
    same = factor*((1+F(103, 97)*F(3, 4))/2+margin)
    assert long < F(96, 100) and same < F(92, 100)
    print(t, u, *(f"{float(v):.8f}" for v in vals+[long, same]))

# 式 (11) 的不同切换时刻。
assert 32**4*margin < 2 <= 32**5*margin
assert exp_lower(F(16)) > 5*10**6
assert F(2, 4*10**7)+306*y < F(1, 10**7)
assert 4*36**2*8*F(12, 10**7)**2 < margin
assert 3*(1+4*8) <= 4*(1+4*6) < 3*(1+4*9)
t = F(16, 45)
u = F(4, (24-F(3, 2))*10**48)
low4 = F(99*97, 10000)*(8*(1+t)/3-u/3)/6
high3 = F(101, 6400)*(F(103, 100)*(7*((10+2*t)/3-u/2)+6*(1+t)-u/2)+margin)
assert low4 > F(57, 100) and high3 < F(54, 100)
print("different_switch lower4 upper3", float(low4), float(high3))
