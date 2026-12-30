from fractions import Fraction as F
from math import erf, sqrt

assert __debug__


def wilson_sequence(r, j):
    # 有限格 Taylor 界与定理 2，格子只用整数表示
    m = 10**(8*r*j)
    n = m**3
    b = F(4, 10**(3*j))
    w = b * 10**8
    assert 0 < b <= F(1, 10**50)
    assert n * (b/4)**(8*r) == 1
    remainder = 16*n*w**(8*r+1)
    assert remainder == F(16 * (4*10**8)**(8*r+1), 10**(3*j))
    assert remainder < F(1, 10**40)
    volume = 100*n*w**(12*r)
    boundary = 480*r*m**2*w**(8*r)
    delta = volume + boundary
    # 三项各自小于 10^(-20)，含用 3 替换局部参数的误差
    limit = F(1, 10**20)
    assert 10**3 * volume < limit**3
    assert delta < 12 * limit**2
    assert remainder < 6 * limit**2
    for length in (m**2, m**3):
        fraction = F(n, length**3)
        assert (3-remainder)/fraction > 2*n
        # 核对前一题使用的全格误差上界在该尺度不能给出小量
        assert (3-remainder)/fraction > 10**(45*r)
    print(f"Wilson：r={r}，j={j}，m=10^{8*r*j}，两个外部尺寸均有 |u-3|<10^(-40)，总变差误差小于 3×10^(-20)。")


def distance(n, p, q):
    # 从两个二项分布首项直接递推整数权重
    left = (p.denominator - p.numerator)**n
    right = (q.denominator - q.numerator)**n
    dp, dq = p.denominator**n, q.denominator**n
    total_left, total_right, error = 0, 0, 0
    for k in range(n+1):
        total_left += left
        total_right += right
        error += abs(left*dq - right*dp)
        left, rem = divmod(left * (n-k) * p.numerator, (k+1)*(p.denominator-p.numerator))
        assert rem == 0
        right, rem = divmod(right * (n-k) * q.numerator, (k+1)*(q.denominator-q.numerator))
        assert rem == 0
    assert (total_left, total_right) == (dp, dq)
    return F(error, 2*dp*dq)


for pair in ((2, 64), (2, 80), (3, 96)):
    wilson_sequence(*pair)
print(f"Wilson 的极限 G(3) 约为 {erf(sqrt(3/8)):.10f}。")

# 独立二态参照，空间体积为子盒点数的平方
for r in (3, 6):
    m = 2**(2*r//3)
    n = m**3
    length = m**2
    x = F(1, 2**r)
    assert n == 4**r and n*x*x == 1 and length**3 == n*n
    for d in (r, 2*r):
        y = F(1, 2**d)
        p = (1+y)/2
        q = (1+y)*(1+x)/(2*(1+x*y))
        actual = distance(n, p, q)
        error = abs(float(actual) - erf(sqrt(1/8)))
        assert error < (0.01 if r == 3 else 0.001)
        print(f"二态参照：r={r}，d={d}，可见比例 1/{n}，总变差 {float(actual):.9f}，与 G(1) 相差 {error:.9f}。")
