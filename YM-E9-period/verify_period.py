from fractions import Fraction as F
from math import comb, prod


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def coefficients(size):
    # 直接做有限乘积，不使用相邻系数比构造。
    terms = [F(1)]
    for h in range(1, size+1):
        previous = terms
        terms = previous + [F(0)]
        for j, value in enumerate(previous):
            terms[j+1] -= value / 8**h
    r = [(-1)**j * x for j, x in enumerate(terms)]
    for j in range(1, size+1):
        check(r[j] / r[j-1] == (1-F(1, 8**(size-j+1))) / (8**j-1), "系数递推")
        check(0 < r[j] <= F(1, 7**(j*(j+1)//2)), "高阶系数上界")
    check(sum(r) <= F(7, 6), "归一化上界")
    return r


def states(r, branch):
    result = []
    for n, value in enumerate(r):
        for j in [0, 1]:
            weight = (9 if (n+j+branch) % 2 == 0 else 1) * value
            amplitude = (8**(n+j)+6)//7
            result.append((weight, amplitude))
    return result


def marked(law, s, periods=1):
    return sum(w**periods * x**s for w, x in law) / sum(w**periods for w, _ in law)


def moment_formula(size, s):
    total = 0
    for h in range(s+1):
        part = prod(1+8**i for i in range(1, h+1))
        if size is not None:
            part = F(part) / prod(1+F(1, 8**i) for i in range(size-h+1, size+1))
        total += comb(s, h)*6**(s-h)*part
    return F(total, 7**s)


def verify(size):
    r = coefficients(size)
    plus, minus = [states(r, branch) for branch in (0, 1)]
    check(sorted(w for w, _ in plus) == sorted(w for w, _ in minus), "空谱")
    check([x for _, x in plus] == [x for _, x in minus], "观测量须相同")
    check(max(plus) == (9, 1) and max(minus) == (9, 2), "唯一基态对应读数")
    for k in [1, 2, 5, 11]:
        thermal = sorted((w * b for w, _ in plus for b in [1, F(1, 8**k)]), reverse=True)
        p0 = thermal[0] / sum(thermal)
        check(p0 >= F(24, 35) and p0 > F(2, 3), "严格多数基态")
        check(F(1, 9) <= thermal[1] / thermal[0] <= F(1, 7), "第一激发权重")
    for s in range(size+1):
        x, y = marked(plus, s), marked(minus, s)
        check(x == y == moment_formula(size, s), f"N={size}，式 (6) 至 (8)，阶数 {s}")
        check(x <= moment_formula(None, s), "固定阶数的一致界")
    first_even = 2 * (size//2+1)
    check(marked(plus, first_even) != marked(minus, first_even), "下一偶数阶")
    diff = abs(marked(plus, 2, 2)-marked(minus, 2, 2))
    check(diff >= F(80*48*51, 82*49**2), "两倍周期的区分下界")
    if size >= 4:
        z = marked(plus, 4) - marked(plus, 2)**2
        check(z > 0, "两对插入不能因子化")
    print(f"N={size}，维数 {4*(size+1)}，至 {size} 阶的标量矩相同。第 {first_even} 阶翻转读数可区分。")


for size in (1, 2, 3, 4, 5, 8, 12, 16, 24, 32):
    verify(size)

second = moment_formula(None, 2)
fourth = moment_formula(None, 4)
check(second == F(27, 7)**2 and fourth == F(1236868137, 2401), "极限矩")
check(fourth > second**2, "聚类检验")
for norm, cost in [(F(3, 2), F(1, 4)), (F(27, 7), F(400, 49))]:
    check(max((norm-1)**2, (norm-2)**2) == cost, "最小平方代价")
print(f"二次矩极限 {second}，四次矩极限 {fourth}，四次矩与二次矩平方之差 {fourth-second**2}。")
print("严格多数、固定体积权重界、两倍周期区分界和两种平方代价通过。")
