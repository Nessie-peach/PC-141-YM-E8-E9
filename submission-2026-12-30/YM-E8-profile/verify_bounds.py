from fractions import Fraction as F
from math import factorial

assert __debug__
radius = F(1, 10**7)
coupling = F(1, 10**50)
w = coupling / radius
a = coupling**4 / 2048
source = F(1, 10**6)
lower = F(1, 10**13)
eps = F(1, 10**12)

# 正项级数与余项上界
exp8 = sum(F(8**k, factorial(k)) for k in range(33))
exp8 += F(8**33, factorial(33)) / (1 - F(8, 34))
first = 6 * exp8 * radius
assert first < F(2, 1000)
second = F(36, 1000) + 8 * exp8 * source
assert second < F(7, 100) < F(1, 2)
assert 6 * F(7, 100) < 1
assert (4 + F(1, 16)) / (1 - w) < 10
assert (6 + 3 * 4) / (1 - w) < 100
assert 2 / source / (1 - w) < 4 * 10**6
assert (coupling / 4)**4 - 4 * 10**6 * w**5 >= coupling**4 / 512
assert lower < source / 2
assert 4 * lower - 2 * lower**2 / source**2 >= lower
assert 2 * lower < source / 2
assert 8 * lower - 8 * lower**2 / source**2 >= lower
print("两次积分、Cauchy 界、单面协方差及熵下界均通过。")

# 除以下界及目标相对误差后，首项与公比在耦合上端最大
for label, factor, degree, shift, start in (
    ("似然", 100, 12, 0, 1),
    ("对角", 10, 12, 0, 1),
    ("异长", 10, 12, -4, 2),
    ("倍长", 10, 16, 0, 1),
):
    assert degree > 8 and (degree - 8) * start + shift > 0
    initial = factor * w**(degree * start + shift) / (lower * (a*a*eps)**start)
    ratio = w**degree / (a*a*eps)
    assert initial < 1 and ratio < 1
    power = 0
    while initial * 10**(power + 1) < 1:
        power += 1
    print(f"{label}的相对误差除以 10^(-12r)，在 r={start} 小于 10^(-{power})，公比小于 1。")

assert 2 * eps / (1 - eps**2) + 1 + eps**2 < 6
assert a*a < w**8 < 1
print("相邻比值的对数误差可以求和。")
