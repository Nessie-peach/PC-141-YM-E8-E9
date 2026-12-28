from fractions import Fraction as F
from itertools import product
from math import comb, factorial


def exponential_lower(x):
    return sum(F(x**i, factorial(i)) for i in range(64))


def exponential_upper(x):
    assert 0 <= x < 1
    return 1 / (1 - x)


def upper_decimal(x, places=9):
    scale = 10**places
    units = -(-x.numerator * scale // x.denominator)
    return f"{units // scale}.{units % scale:0{places}d}"


eta = F(1, 10**5)
y = F(1, 10**24)
r_min = F(2044, 2048)
low = F(2, 10**8)
high = F(2, 10**7)
extra = F(1001, 1000)
# 在整个圆盘上以几何和控制 (3)，各项上界除以半径后递增。
density = exponential_upper(162 * eta) - 1
assert 2 * density / (1 - density) <= 330 * eta
assert 330 / (1 - 330 * eta) <= 340
assert exponential_upper(16 * 330 * eta / r_min) < F(106, 100)
assert exponential_upper(16 * 330 * y / r_min) < 1 + F(1, 10**19)
assert exponential_lower(F(16)) > 1 / high
assert (1 - 16 / (1000 * r_min))**1000 > low
assert F(106, 100) * high < 1
assert 680 * (y / eta)**2 * F(106, 100)**12 < F(1, 10**6)
assert 6 * F(1, 10**19) <= F(250001, 10**6) * (extra - 1)
tail = F(250001, 10**6) * high * extra / (1 - high * extra)
assert 16 * (F(250001, 10**6) + 2 * tail)**2 < F(101, 100)
assert 16 * (F(249999, 10**6) - 2 * extra**12 * tail)**2 > F(99, 100)
print("response and projection: passed")

rho = F(1, 10**12)
perturb = F(2, 10**14)
assert 330 * y / low < perturb
assert 1 / (rho - perturb) <= 2 / rho
assert 1 / (F(1, 32) - 1 / exponential_lower(F(4)) - perturb) < 128
assert (2 * (1 + rho) / (1 - 2 * rho))**8 * 2 * rho < F(1, 10)**8
assert F(2**5, 32**4) < F(1, 10)**4
assert F(2, 10**4) + 2 * 128 * perturb / 31 < F(1, 1000)
assert F(249999, 10**6) - 6 * (F(1, 1000) + high * (1 + perturb) * extra) > F(1, 8)
assert F(101, 100) * 8 < 3**2
for residue in range(8):
    b = residue if residue >= 4 else residue + 8
    gap = b // 4 - b // 8
    assert 11 * gap >= b
    next_gap = (b + 8) // 4 - (b + 8) // 8
    assert 11 * next_gap - (b + 8) >= 11 * gap - b
    assert b + b // 8 <= 5 * b // 4
assert (3 * high)**4 * (2 * extra)**35 < F(1, 10)**4
assert (2 * extra)**55 * high**4 < F(3, 5)**44
assert 3 * F(3, 5)**8 < F(1, 10)
for b in range(4, 129):
    coefficients = [0] * (b // 8 + 1)
    for j in range(b // 8 + 1):
        for i in range(j + 1):
            coefficients[i] += (-1)**i * comb(b + j - 1, j) * comb(j, i)
    assert sum(abs(x) for x in coefficients)**4 <= 2**(5*b)
    for j in range(b // 8 + 1):
        assert sum(c * comb(b + i, j) for i, c in enumerate(coefficients)) == int(j == 0)
print("two contours, 8 residue classes, 125 polynomial identities: passed")

coupling_scale = y * 50000
assert coupling_scale * F(4, 10**4) < F(1, 10**21)
err = F(1, 10**21)
moment = err + 11 * err**2 + 15 * ((1 + err)**3 - 1) + 15 * (err * (1 + err) + err)
assert moment < F(1, 10**18)
assert 256 * moment < F(1, 10**12)
assert 64 * moment + 2 * 3 * 5 * err + (5 * err)**2 < F(1, 10**12)
assert 3 * (err * (1 + 2 * err)**2 + 4 * err + 4 * err**2) < F(1, 10**12)
assert 2 * ((1 + err)**2 - 1 + err**2 + err) < F(1, 10**12)
assert high * F(106, 100) < F(3, 10**7)
tau = F(10000003, 9999997)
assert (tau**-2 - F(23, 10000))**2 * (1 - F(1, 10**10)) > F(9953, 10000)
assert (tau**2 + F(23, 10000))**2 * (1 + F(1, 10**10)) < F(10047, 10000)
factor = F(10095, 10000)
cap = F(1334, 1000)
assert F(10047, 9953) < factor
assert F(4 * 249, 3) * (exponential_upper(12*y) - 1) + F(1, 12) < F(1, 3)
assert F(4, 3) * exponential_upper(12*y) + F(1, 3000) < cap
assert F(101, 99) * extra**14 < F(104, 100)
assert F(208, 100) * (extra * high)**2 < F(1, 100)
print("moments, time spectrum, integer budgets, first seven records: passed")

values = {"short": [], "long": [], "M>=k": [], "M<k": []}
for theta, inv in product([F(0), F(16, 45)], [F(0), F(1, 360)]):
    a3, a4 = (10 + 2 * theta) / 3 - inv / 2, (12 + 4 * theta) / 6 - inv / 3
    s3, s4 = 6 * (1 + theta) - inv / 2, 8 * (1 + theta) / 3 - inv / 3
    d3, d4 = s3 - a3 - 8 * theta / 3, s4 - a4
    assert d3 == 8 * (1 + theta) / 3 and d4 == F(2, 3) + 2 * theta
    assert min(a3, a4, s3 - 8 * theta / 3, s4 - 2 * theta / 3) > 1
    short = factor * cap**2 * s4 / (cap * a3 + F(4, 5) * d3)
    values["short"].append(short)
    values["long"].extend([short, factor * cap * a4 / a3, factor * cap**2 / 150])
    for key, limit, p in (("M>=k", cap, F(104, 100)), ("M<k", F(1), F(208, 100))):
        values[key].extend([factor * limit * a4 / a3, factor * limit**2 / 150])
        for b in (1, 2, 3):
            k = b + 1
            for drift in (F(0), 3 * d4 / (16 * (p - F(1, 100)))):
                first = 16 * p * drift / 3
                second = d4 + 16 * drift / 300
                assert drift == 0 or first == second
                numerator = a4 * k + d4 * b + min(first, second)
                denominator = limit * a3 * k + d3 * b + 8 * drift
                values[key].append(factor * limit**2 * numerator / denominator)
for label, bounds in values.items():
    worst = max(bounds)
    assert worst < F(86, 100), (label, worst)
    print(label, len(bounds), worst, upper_decimal(worst))
general = max(max(group) for group in values.values())
assert general < F(86, 100)
