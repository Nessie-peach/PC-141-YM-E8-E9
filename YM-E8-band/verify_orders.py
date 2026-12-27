from fractions import Fraction
from itertools import product


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def readings(states, n):
    # 每项依次为重数、一个周期的传播比、插入对角元。
    partition = sum(count * weight ** (2 * n) for count, weight, _ in states)
    marked = sum(count * (weight * signal) ** (2 * n) for count, weight, signal in states)
    return Fraction(partition), Fraction(marked)


def certificate(states, n):
    z, f = readings(states, n)
    z2, f2 = readings(states, 2 * n)
    if f == 0:
        check(f2 == 0, "零反射量")
        return Fraction(0), Fraction(0), Fraction(1)
    w, w2, purity = f / z, f2 / z2, z2 / z**2
    lower, upper = purity * w2 / w, w / purity
    width = (z**2 / z2) * (f**2 / f2)
    check(upper / lower == width, "区间的精确比值")
    return lower, upper, width


def smallest_order(ok):
    # 精确比较整数次幂，倍增后用二分法求最小正整数。
    left, right = 0, 1
    while not ok(right):
        left, right = right, 2 * right
    while right > left + 1:
        middle = (left + right) // 2
        if ok(middle):
            right = middle
        else:
            left = middle
    return right


def check_order(states, expected, factor):
    width_one = certificate(states, 1)[2]
    order = smallest_order(lambda n: factor ** (2 * n) >= width_one)
    first = smallest_order(lambda n: factor ** (2 * n) >= certificate(states, n)[2])
    check(first <= order, "选阶须覆盖实际需要的次数")
    if order > 1:
        check(factor ** (2 * order - 2) < width_one, "先验阶数应最小")
    if first > 1:
        check(factor ** (2 * first - 2) < certificate(states, first - 1)[2], "区间首次达标")
    for n in {1, first, order}:
        lo, hi, width = certificate(states, n)
        check(lo <= expected ** (2 * n) <= hi, "精确范数须在区间内")
        check(width <= width_one, "幂和比单调性")
        if n >= first:
            check(hi <= lo * factor ** (2 * n), "相对容差")
    return order, first


def hidden_states(size, j, sign):
    return [(1, Fraction(1), sign), (1, Fraction(1, 2**j), -sign),
            (size - 1, Fraction(1, 2**j), 0)]


def difference_states(left, right):
    return [(k * l, x * y, a - b) for (k, x, a), (l, y, b) in product(left, right)]


def verify():
    ratio = Fraction(5, 4)
    for bits in (4, 8, 16, 64, 256, 512):
        size = 2**bits
        for j in (1, 3):
            states = hidden_states(size, j, 1)
            other = hidden_states(size + 1, j, -1)
            paired = difference_states(states, other)
            order, first = check_order(states, 1, ratio)
            paired_order, paired_first = check_order(paired, 2, ratio)
            for n in {1, 2, 3, first, order}:
                z, f = readings(states, n)
                u = Fraction(1, 4 ** (j * n))
                check(f / z == (1 + u) / (1 + size * u), "式 (26) 归一化读数")
                dy = (1 + u)**2 / (1 + u**2)
                ds = (1 + size * u)**2 / (1 + size * u**2)
                check(dy * ds == certificate(states, n)[2], "式 (26) 两个幂和比")
                if bits <= 8:
                    expanded = [(1, x, a) for k, x, a in states for _ in range(k)]
                    check(readings(expanded, n) == (z, f), "逐个能级求和")
            print(f"N=2^{bits}，j={j}，单个系统 {order}/{first}，两个系统 {paired_order}/{paired_first}。")
    check(check_order([(1, Fraction(1), 0)], 0, ratio) == (1, 1), "零算子")
    print("每对次数依次为式 (22) 保证的阶数、区间首次达到容差的阶数。")
    print("单个系统的范数为 1，两个系统的差的范数为 2。两界的比值均按不超过 5/4 检验通过。")


if __name__ == "__main__":
    verify()
