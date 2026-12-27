from fractions import Fraction as F
from math import comb, prod


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def polynomial(d, x):
    # 用三角公式的二项展开求 P_d，避免计算反三角函数。
    return sum((-1)**i * comb(d, 2*i + 1) * x**(2*i + 1)
               * (1 - x*x)**((d - 1)//2 - i) for i in range((d + 1)//2))


def derivative_sign(d, x):
    # 用 Chebyshev 递推求导数的符号，乘去正的分母。
    p, q = x.numerator, x.denominator
    low, high = 1, 2*p
    if d == 1:
        return 1
    for _ in range(2, d):
        low, high = high, 2*p*high - q*q*low
    return (-1)**((d-1)//2) * high


def extrema(d):
    grid = 4*d*d
    roots = []
    left, fl = F(0), 1
    for i in range(1, grid+1):
        right = F(i, grid)
        fr = derivative_sign(d, right)
        if fr == 0:
            roots.append((right, right))
        elif fr*fl < 0:
            lo, hi = left, right
            for _ in range(48):
                middle = (lo + hi)/2
                mid = derivative_sign(d, middle)
                if mid == 0:
                    lo, hi = middle, middle
                    break
                if fl*mid > 0:
                    lo = middle
                else:
                    hi = middle
            roots.append((lo, hi))
        left, fl = right, fr
    check(len(roots) == (d-1)//2, "正极值点数不符")
    roots.append((F(1), F(1)))
    for j, (lo, hi) in enumerate(roots):
        check(0 < lo <= hi <= 1 and hi - lo < F(1, 2**45), "极值点区间")
        if j:
            check(roots[j-1][1] < lo, "极值点区间相交")
        check((-1)**j * polynomial(d, (lo + hi)/2) > 1-F(1, 2**60), "交替极值")
    return roots


def moment(law, order):
    # 直接在 [0,1] 上计算原始幂矩，不用奇偶矩公式。
    return sum(p * ((x + 1)/2)**order for x, p in law.items())


def verify_pair(law, d, c, a):
    other = {-x: p for x, p in law.items()}
    check(len(law) == d+3 and law.keys() == other.keys(), "共同观测量")
    check(sorted(law.values()) == sorted(other.values()), "等谱")
    check(sum(law.values()) == 1 and min(law.values()) > 0, "正概率")
    check(law[a] == c == other[-a] and c > F(1, 2), "唯一最大权重")
    for j in range(d+2):
        check(moment(law, j) == moment(other, j), f"d={d} 的第 {j} 次矩不同")
    difference = moment(law, d+2) - moment(other, d+2)
    check(difference != 0, "下一奇数阶应有差异")
    return difference


def construct(d, c, brackets):
    level = (1-c)/c
    lo, hi = F(0), brackets[0][0]
    check(polynomial(d, hi) > level, "首个单调区间没有覆盖目标值")
    for _ in range(28):
        mid = (lo + hi)/2
        if polynomial(d, mid) < level:
            lo = mid
        else:
            hi = mid
    a = lo
    check(0 < a and hi - a <= F(1, 2**28), "多数点距离的区间宽度")
    check(polynomial(d, a) < level <= polynomial(d, hi), "阈值两侧")
    nodes = [(u+v)/2 for u, v in brackets]
    weights = [a/t * prod((a*a-u*u)/(t*t-u*u) for u in nodes if u != t)
               for t in nodes]
    check(all((-1)**j * w > 0 for j, w in enumerate(weights)), "插值符号")
    b = sum(map(abs, weights))
    check(polynomial(d, a) <= b < level, "有理数节点所需的总权重")
    delta = (1-c-c*b) / (2*(1-b))
    blank = (1-c-delta-(c-delta)*b)/(2*len(nodes))
    law = {a: c, -a: delta}
    for t, w in zip(nodes, weights):
        law[t] = blank + (c-delta)*max(-w, 0)
        law[-t] = blank + (c-delta)*max(w, 0)
    verify_pair(law, d, c, a)
    return a


def example():
    points = [F(1, 8), F(-1, 8), F(1, 2), F(-1, 2), F(1), F(-1)]
    counts = [8192, 512, 191, 2711, 491, 191]
    law = {t: F(n, 12288) for t, n in zip(points, counts)}
    diff = verify_pair(law, 3, F(2, 3), F(1, 8))
    values = ", ".join(str(moment(law, j)) for j in range(1, 5))
    print(f"六能级例的共同一次至四次矩为 {values}。第五次矩之差为 {diff}。")


def verify():
    example()
    for d in [1, 3, 5, 7, 11, 15, 21, 31]:
        brackets = extrema(d)
        distances = []
        for c in [F(51, 100), F(2, 3), F(9, 10)]:
            a = construct(d, c, brackets)
            distances.append(str(int(a*10**8)))
        print(f"d={d}，至 {d+1} 次矩完全一致，第 {d+2} 次不同。距离乘以 10^8 后向下取整为 {', '.join(distances)}。")
    print("三列依次为 c=51/100、2/3、9/10。24 对等谱模型均通过。")
    print("每对模型的 [0,1] 多数点距离与对称位置上确界之差均不超过 2^(-28)。")


if __name__ == "__main__":
    verify()
