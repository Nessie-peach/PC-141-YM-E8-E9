from fractions import Fraction as F
from math import factorial

assert __debug__
b = F(1, 10**50)
radius = F(1, 10**8)
w = b / radius
a = b**4 / 2048
source = F(1, 10**6)
lower = F(1, 10**13)
eps = F(1, 10**45)


def exponential_upper(x):
    return (sum(F(x**k, factorial(k)) for k in range(49))
            + F(x**49, factorial(49)) / (1 - F(x, 50)))


# 圆柱内、隐藏链、可见链三次积分
delta = F(1, 100)
assert 6 * exponential_upper(12) * radius < delta
assert 6 * delta < F(1, 2) and 5 * 6 * delta < F(1, 2)
assert 6 * (5 * 6 * delta + (3 + 2) * 6 * delta) < 4
assert 18 * delta + 8 * exponential_upper(8) * source < F(21, 100)
assert 6 * F(21, 100) < 2
assert 36 / (1 - w) <= 100 and 4 / (1 - w) <= 8
assert 4 / source / (1 - w) <= 8 * 10**6
assert 8 * 10**6 * w**5 <= b**4 / 512
assert lower <= source / 2
assert 2 / source**2 / (1 - lower / source) <= 4 * 10**12
assert 4 * lower - 4 * 10**12 * lower**2 >= lower
print("三次积分、可见链逐点界、完整端点矩和单面下界均通过。")

# 用 8r+1 ≤ 9r，第二项的 r 次方根无需浮点运算
assert 192 * (9 / (1 - w) + w / (1 - w)**2) < 5000
bulk = w**12 / a**2
surface_cubed = w**24 / a**4
assert 108 * bulk / lower < eps and bulk < eps
assert 5000**3 * surface_cubed / lower**2 < eps**3
assert 8 * surface_cubed < eps**3
print("跨界项级数前因子小于 5000r。两项归一化上界的首值及相邻比值均小于 10^(-45)。")

# 在最不利的耦合处直接比较首个长度及若干长区间
for r in (1, 2, 3, 7, 16, 32, 64):
    floor = lower * a**(2*r)
    assert 108 * w**(12*r) < eps**r * floor
    assert (5000*r*w**(8*r))**3 < eps**(3*r) * floor**2
print("另用有理数在七个空白长度上核对式 (9)，最大 r=64。")
