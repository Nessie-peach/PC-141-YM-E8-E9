from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb


def cycles(side):
    # 递归枚举周期空间格上至多四步的不重复顶点闭路，按无向边集合识别。
    counts = Counter()
    def visit(start, path):
        current = path[-1]
        for axis, sign in product(range(3), (-1, 1)):
            x = list(current)
            x[axis] = (x[axis]+sign) % side
            new = tuple(x)
            if new == start and len(path) > 2:
                assert len(path) == 4
                edges = frozenset(tuple(sorted(edge)) for edge in zip(path, path[1:]+[new]))
                assert len(edges) == 4
                counts[edges] += 1
            elif new not in path and len(path) < 4:
                visit(start, path+[new])
    for a in product(range(side), repeat=3):
        visit(a, [a])
    assert set(counts.values()) == {8}
    assert len(counts) == 3*side**3
    return len(counts)


def haar_check():
    # 四链基本表示与共轭表示逐链积分。
    loops = list(product(range(2), repeat=4))
    norm = F(0)
    for a, b in product(loops, repeat=2):
        value = F(1)
        for i in range(4):
            value *= F(int(a[i-1] == b[i-1] and a[i] == b[i]), 2)
        norm += value
    assert norm == 1
    # 用基本迹 x 的 Haar 矩积分高表示，偶次为 Catalan 数。
    def inner(a, b, shift):
        return sum(r*s*comb(i+j+shift, (i+j+shift)//2)//((i+j+shift)//2+1)
                   for i, r in enumerate(a) for j, s in enumerate(b) if (i+j+shift) % 2 == 0)
    prev, curr = [1], [0, 1]
    for k in range(2, 33):
        assert inner(prev, curr, 0) == 0 and inner(curr, curr, 0) == 1, k
        assert F(inner(prev, curr, 1), 2) == F(1, 2), k
        prev, curr = curr, [x-y for x, y in zip([0]+curr, prev+[0, 0])]
    return norm


def upper_decimal(value):
    # 向上取整至三位有效数字，打印的界仍为有理上界。
    assert value > 0
    power = len(str(value.numerator))-len(str(value.denominator))
    if value < F(10)**power:
        power -= 1
    unit = F(10)**(power-2)
    digits = -((-value)//unit)
    assert (digits-1)*unit < value <= digits*unit
    return f"{digits//100}.{digits%100:02d} × 10^({power})"


def enclosure(e, norm, m, b):
    delta = F(1, 64*e)
    s, q = m-1, 2*m
    assert 0 < b < delta and m >= 4
    u = 8*(delta/4)**4
    ww, pp, ll = F(64, 63), F(15, 13), F(14, 15)
    assert 1-F(2, 13)-pp/63 >= F(3, 4)
    assert ww**2*F(32, 31)*F(101, 100)**4 <= 2
    assert 2*(1+ww*pp/F(3, 4))*pp/ll < 8
    assert F(16, 15)/ll <= F(8, 7) and F(64, 15)/ll <= 5
    zmin = 1-9*u**(q-2)
    assert u < F(1, 100) and zmin > F(1, 2)
    assert (pp+3*u**(q-2))*5/zmin <= 15 and 5+15*F(8, 7) <= 32
    assert (96**2+(2*pp+1)*32**2)/zmin <= 32768
    assert (1+u/4)**2+u**2/32+(1+u/4)/2+F(1, 32) <= 2
    c = e*norm*F(1, 4)**2
    assert 2*c == F(e, 8) and 2*c-4*c+2*c == 0
    k = 32768*e*e*8**s
    x = b/delta
    low, high = 2*c-k*x*x, 2*c+k*x*x
    assert low > 79 and high < 83
    print(f"空间面 {e} 个，每面 8 种起点及方向。特征标范数平方 {norm}，31 对相邻表示积分通过。")
    print(f"q={q}，0<y≤{b}，δ={delta}，79<C₀/(y/4)^{4*s}<83。")
    for radius in (0, k):
        j = 2*k+2*radius*(1+4*(b/4)**4)**2
        ratio = j*x**4/low
        angle2 = m*m*j*b**(4*s+6)/((2*s+3)**2*4**(4*s)*delta**4)
        assert angle2 < F(1, 4) and ratio < F(1, 10**12)
        print(f"L_e={radius}，式 (3) 上界与 C₀ 之比 ≤ {upper_decimal(ratio)}。")
        print(f"θ(b)² ≤ {upper_decimal(angle2)}，Z_q(b)−1 ≤ {upper_decimal(4*angle2)}。")
    # 对有限格直接用非顶态算子范数与 Hilbert–Schmidt 范数估计迹。
    print(f"直接谱上界 9u(b)^(q−2) ≤ {upper_decimal(9*(8*(b/4)**4)**(q-2))}。")


enclosure(cycles(6), haar_check(), 4, F(1, 10**11))
