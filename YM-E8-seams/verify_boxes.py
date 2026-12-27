from fractions import Fraction as F
from itertools import product


def require(ok, *where):
    if not ok:
        raise ArithmeticError(where)


def q8_product(a, b):
    # 编号 0 至 3 表示 1、i、j、k，编号加 4 表示取负元。
    x, y = a % 4, b % 4
    neg = (x == y and x != 0) or (x, y) in ((2, 1), (3, 2), (1, 3))
    return (x ^ y) + 4 * ((a // 4) ^ (b // 4) ^ int(neg))


def enumerate_group():
    states = range(8)
    table = [[q8_product(a, b) for b in states] for a in states]
    inv = [row.index(0) for row in table]
    for x, y, z in product(states, repeat=3):
        require(table[table[x][y]][z] == table[x][table[y][z]], "结合律", x, y, z)
    # 2×2 环面。四个顶点编号为 2x+y，沿两个方向移动分别翻转一位。
    counts = [[0] * 9 for _ in states]
    for a, b, c, d, e in product(states, repeat=5):
        horizontal = (0, 0, a, b)
        vertical = (0, c, d, e)
        faces = []
        for s in range(4):
            p = table[horizontal[s]][vertical[s ^ 2]]
            p = table[p][inv[horizontal[s ^ 1]]]
            faces.append(table[p][inv[vertical[s]]])
        power = 4 + faces.count(0) - faces.count(4)
        counts[faces[0]][power] += 1
    require(sum(map(sum, counts)) == 8 ** 5, "路径数")
    for a in (2, 3, 5):
        weights = [sum(count * a ** i for i, count in enumerate(row)) for row in counts]
        total = sum(weights)
        norm = a ** 2 + 6 * a + 1
        r1, r2 = F((a - 1) ** 2, norm), F(a ** 2 - 1, norm)
        z = 1 + 3 * r1 ** 4 + r2 ** 4
        require(F(total, 8 ** 5) == F(norm, 8) ** 4 * z, "配分函数", a)
        for g in states:
            phi = int(g == 0) - int(g == 4)
            sign_sum = 3 if g in (0, 4) else -1
            base = F(a ** (phi + 1), norm)
            ratio = (1 + sign_sum * r1 ** 3 + phi * r2 ** 3) / z
            require(F(weights[g], total) == base * ratio, "环积分", a, g)
        print(f"Q8  exp(b)={a}  Z={z}  八种单面群元的边缘概率逐项相符。")


def su2_bound():
    # 使用 planes_output.txt 最后一行参数对应的向外包围区间。
    low, high = F("0.0383149302"), F("0.0383149303")
    size, area, planes = 96, 90 ** 2, 48 ** 2
    full, quarter = size ** 2, size ** 2 // 4
    v_min, v_max, m_max = F("0.20"), F("0.21"), F(1, 90000)
    require(low ** (full - area) >= v_min ** quarter, "外部面积下界")
    require(high ** (full - area) <= v_max ** quarter, "外部面积上界")
    require(high ** area <= m_max ** quarter, "矩形均值")
    inv_z = 1 - high ** 4
    require(1 - size ** 2 * high ** 4 >= F("0.9801383"), "基态概率")
    delta = v_min * inv_z / 4 - m_max
    require(delta > 0, "环均值差")
    var_sum = (1 + 3 * m_max ** 2) * (1 + 1 / (1 - v_max)) / 4
    tv = planes * delta ** 2 / (planes * delta ** 2 + 2 * var_sum)
    require(tv > F("0.83"), "矩形环总变差", tv)
    digits = (tv.numerator * 10 ** 7) // tv.denominator
    print(f"SU(2)  N={size}  矩形面积={area}  平面数={planes}  总变差下界为 0.{digits:07d}。")
    fraction = F(3, 4) ** 2
    threshold = F(3, 2) * (1 - fraction)
    require(threshold == F(21, 32) < F(11, 16) < F(3, 4), "分界值")
    print("面积占比 9/16 的分界为 21/32，11/16 严格位于两分界之间。")


if __name__ == "__main__":
    enumerate_group()
    su2_bound()
    print("全部可收缩环检查通过。")
