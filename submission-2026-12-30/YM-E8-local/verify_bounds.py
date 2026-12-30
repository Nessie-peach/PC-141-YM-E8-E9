from fractions import Fraction as F
from math import factorial

assert __debug__
b = F(1, 10**50)
radius = F(1, 10**8)
w = b / radius
a = b**4 / 2048
gamma = F(3, 10**11)
source = F(1, 10**6)
low = F(1, 10**13)


def exponential_upper(x):
    return (sum(F(x**k, factorial(k)) for k in range(49))
            + F(x**49, factorial(49)) / (1 - F(x, 50)))


# 三次积分、每点权重与源项的导数
assert 6 * exponential_upper(12) * radius < F(1, 100)
assert F(18, 100) + 8 * exponential_upper(8) * source < F(21, 100)
assert 6 * F(21, 100) < 2
assert 5 * F(6, 100) < F(1, 2)
assert 6 * 10 * F(6, 100) < 4
assert 36 / (1-w) < 100 and 8 / (1-w) < 16
assert 4 / source / (1-w) < 8 * 10**6
assert 8 * 10**6 * w**5 <= b**4 / 512
assert 2 / source**2 / (1-low/source) < 4 * 10**12
assert 4*low - 4*10**12*low**2 >= low
print("局部范数、圆周界与单面下界通过。")

# 以整数次幂去掉 4/5、6/5 和 3/2 次幂
assert 16 * (8 / (1-w) + w / (1-w)**2) < 160
assert w**40 < gamma**5 * a**8
assert 2*gamma < 1
assert 100**10 * 10**156 * gamma**15 < 200**10
assert 160**5 * 10**52 * gamma**5 < 200**5
for r in (1, 2, 3, 8, 16, 32, 64):
    density = low * a**(2*r)
    assert (100*w**(12*r))**5 <= 200**5*density**6
    assert (160*r*w**(8*r))**5 <= 200**5*density**4
print("边界级数、两项五次幂比较和公比通过，另核对七个 r。")

# Fourier 积分的有限截断；用圆周率大于 3
assert 6 * (F(6, 100) + F(12, 100)) < 2
assert F(1, 4)**2 + w**8 / 4 < F(1, 4) and 4**3 < 100
assert F(32, 100) + 4 + 2 < 3 * 10
assert 4 * 2 < 100
print("大圆盘范数、Fourier 截断范围与两尾误差通过。")
