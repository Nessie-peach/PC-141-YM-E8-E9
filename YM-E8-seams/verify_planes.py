from fractions import Fraction as F


def require(condition, *location):
    if not condition:
        raise ArithmeticError(location)


def ratio_cf(b, depth):
    # 相邻 Bessel 函数之比。每一层的映射递减。
    lo, hi = F(0), F(1)
    for n in range(depth - 1, 0, -1):
        lo, hi = b / (2 * (n + 1) + b * hi), b / (2 * (n + 1) + b * lo)
    return lo, hi


def ratio_haar(b, depth):
    # 独立积分 exp(b x) 和 x exp(b x)，利用 SU(2) Haar 偶矩。
    value, deriv, term = F(1), F(0), F(1)
    for j in range(1, depth + 1):
        term *= b ** 2 / (4 * j * (j + 1))
        value += term
        deriv += 2 * j * term / b
    j = depth + 1
    next_term = term * b ** 2 / (4 * j * (j + 1))
    value_ratio = b ** 2 / (4 * (j + 1) * (j + 2))
    deriv_ratio = b ** 2 / (4 * j * (j + 2))
    require(0 < value_ratio < deriv_ratio < 1, "级数尾项", b, depth)
    vmax = value + next_term / (1 - value_ratio)
    dmax = deriv + 2 * j * next_term / b / (1 - deriv_ratio)
    return deriv / vmax, dmax / value


def down(x, digits):
    scale = 10 ** digits
    return F((x.numerator * scale) // x.denominator, scale)


def up(x, digits):
    return -down(-x, digits)


def display(x, digits):
    y = x * 10 ** digits
    require(y.denominator == 1 and y >= 0, "显示精度", digits)
    whole, frac = divmod(int(y), 10 ** digits)
    return f"{whole}.{frac:0{digits}d}"


def check(size, coupling, p_min, tv_min):
    require(size % 12 == 0, "时间长度", size)
    b = F(coupling)
    depth = 160 + int(b)
    lo1, hi1 = ratio_cf(b, depth)
    lo2, hi2 = ratio_haar(b, depth)
    require(max(hi1 - lo1, hi2 - lo2) < F(1, 10 ** 36), "区间宽度", b)
    lo, hi = max(lo1, lo2), min(hi1, hi2)
    require(0 < lo <= hi < 1, "两种方法必须相交", b)
    # 乘方前后均向外取整，避免过长的分母。
    low, high = down(lo, 24), up(hi, 24)
    planes = size ** 2
    power = size * (size // 4)
    u = down(low ** power, 15)
    v = up(high ** power, 15)
    require(0 < u <= v < F(1, 2), "首个非平凡模式", b)
    p0 = 1 - planes * v ** 4
    delta = u - v ** 5 - v ** 7
    require(delta > 0, "单平面均值差", b)
    variance_sum = 2 + v ** 6 + (4 * v ** 4 + v ** 2 + v ** 6) / (1 - v ** 4)
    gap2 = planes * delta ** 2
    tv = gap2 / (gap2 + 2 * variance_sum)
    require(p0 > F(p_min) and tv > F(tv_min), "有限尺寸下界", size, p0, tv)
    print(f"N={size}  b={b}  截断位置={depth}  "
          f"u 属于 [{display(down(u, 10), 10)}, {display(up(v, 10), 10)}]")
    print(f"原周期基态概率 ≥ {display(down(p0, 7), 7)}  "
          f"整段总变差 ≥ {display(down(tv, 7), 7)}")


def main():
    check(12, 30, "0.85", "0.25")
    check(24, 84, "0.95", "0.40")
    check(48, 300, "0.97", "0.60")
    check(96, 1060, "0.97", "0.75")
    print("四组连分式与 Haar 积分区间均相交，两种方法的区间宽度各小于 10^(-36)。")


if __name__ == "__main__":
    main()
