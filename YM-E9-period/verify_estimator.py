from fractions import Fraction as F
from math import isqrt, prod


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def coefficient(u, v, points, alpha):
    weight = 4*(v-alpha)*(u-alpha)/(v+u-2*alpha)**2
    for x in points:
        if x != u:
            weight *= (v-x)*(u+x-2*alpha)/((v+x-2*alpha)*(u-x))
    return weight


def verify(size, width, short, budget, precision):
    # c=4/5，K=4，C=1，theta=1/4，kappa=1/4。
    w = F(width, size)
    total = w+F(short, size)
    epsilon = F(1, 2**precision)
    alpha = 1-F(short, 4*size)
    base = 72*total/w
    count = 0
    while count < min(budget-1, width//2) and epsilon*base**(2*(count+1)) <= 1:
        count += 1
    check(count >= 1, "应有多个节点")
    s = (width+1)//2
    lengths = [size+s+i*((width-s)//count) for i in range(count+1)]
    points = [F(j, size) for j in lengths]
    # 式 (40) 允许任意 v>2，此处向上取整以便全程使用有理数。
    v = 3+isqrt(int((count+1)*total))
    weights = [coefficient(x, v, points, alpha) for x in points]
    p = prod((v-x)/(v+x-2*alpha) for x in points)
    check(1-sum(weights) == p**2, "常量读数的精确余项")
    for pole in points:
        measured = sum(a/(x+pole-2*alpha) for a, x in zip(weights, points))
        check(1/(v+pole-2*alpha)-measured == p**2/(pole-v), "Cauchy 核的精确余项")
        reproduced = sum(a*(x+v-2*alpha)/(x+pole-2*alpha) for a, x in zip(weights, points))
        check(reproduced == 2*(v-alpha)/(v+pole-2*alpha), "带权有理插值方程")
    amplification = sum(map(abs, weights))
    check(amplification <= base**count, "噪声放大")
    # 真实转移为两能级或三能级对角算子，各层有不同的读数。
    for levels in [[(1, 1), (F(size, size+4), F(-1, 2))],
                   [(1, F(-1, 2)), (F(size, size+6), 1), (F(1, 2), F(2, 3))]]:
        def read(n):
            return sum(t**n*a for t, a in levels)/sum(t**n for t, _ in levels)
        check(sum(t**size for t, _ in levels) <= F(5, 4), "基态权重")
        check(sum(t**(size-short) for t, _ in levels) <= 4, "短周期条件")
        target = levels[0][1]
        estimate = sum(a*read(j) for a, j in zip(weights, lengths))
        check(abs(estimate-read(size*v)) <= 5*p, "式 (39) 插值余量")
        radius = F(3, 4**(v-1))+5*p+epsilon*amplification
        errors = []
        for sign in (1, -1):
            noisy = sum(a*(read(j)+sign*epsilon*(1 if a > 0 else -1)) for a, j in zip(weights, lengths))
            errors.append(abs(noisy-target))
        check(max(errors) == abs(estimate-target)+epsilon*amplification <= radius, "式 (40)")
    print(f"M={size}，L={width}，缩短 {short} 步，预算 {budget}，误差 2^(-{precision})。"
          f"取 {len(lengths)} 个节点，v={v}，核函数方程和两种谱均通过。")


verify(32, 24, 0, 8, 128)
verify(64, 64, 32, 40, 512)
verify(100, 47, 25, 20, 144)
verify(128, 32, 0, 12, 96)
print("有理系数线性估计通过。两种极端符号的测量误差达到系数绝对值和给出的增量。")
