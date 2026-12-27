from fractions import Fraction as F
from math import ceil, factorial, prod


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def multiply(a, b):
    result = [F(0)]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            result[i+j] += x*y
    return result


def value(coefficients, x):
    total = F(0)
    for a in reversed(coefficients):
        total = total*x+a
    return total


def preserve(roots):
    p = [1, -2, 1]
    denominator = [1]
    for b in roots:
        p = multiply(p, [b, -1])
        denominator = multiply(denominator, [1, -b])
    norm = sum(map(abs, p))
    total = F(1, 1)/sum(denominator)
    inverse = [F(1)]
    tail = total-1
    for h in range(1, 501):
        if tail*norm <= 1:
            break
        term = -sum(denominator[j]*inverse[h-j] for j in range(1, min(h, len(roots))+1))
        check(term > 0, "分母倒数的系数")
        inverse.append(term)
        tail -= term
    check(0 <= tail*norm <= 1, "截断尾部")
    f = multiply(p, inverse)
    check(f[0] == prod(roots), "常数项")
    check(all(value(f, x) == 0 for x in roots+[F(1)]), "指定根")
    return f


def compare(size, extra, short):
    # 固定 q，指定周期比使模型的谱幂全为有理数。
    q = 2**12
    unit = 12//size
    check(unit*size == 12, "时间格点")
    roots = [F(1, 2**(unit*(short+j))) for j in range(extra+1) if short+j]
    f = preserve(roots)
    scale = F(1, 256)
    gamma_base = 2**(unit*(size-short))
    check(sum(map(abs, f))*scale <= 1, "系数总量")
    # 直接构造每个能级的重数与两个振幅的平方。
    levels = []
    for i, a in enumerate(f):
        raw = a*scale*gamma_base**i
        count = 1 if i == 0 else ceil(abs(raw))
        if count:
            e = raw/count
            check(abs(e) <= 1, "有界振幅")
            levels.append((i, count, (1+e)/16, (1-e)/16))
    for base in (q, gamma_base):
        z = sum(F(m, base**i) for i, m, _, _ in levels)*(1+F(1, base))**2
        check(z < F(4, 3), "式 (29) 权重界")
    gap = size//4
    z0 = F(1, 2**(unit*gap))
    first = levels[0]
    ground = (first[2]-first[3])*z0
    check(ground == scale*f[0]*z0/8 > 0, "基态差")
    for j in range(extra+2):
        base = 2**(unit*(size+j))
        traces = [F(0), F(0)]
        norm = F(0)
        for i, count, a, b in levels:
            for s, pair in enumerate(((a, b), (b, a))):
                for branch, amp in enumerate(pair):
                    weight = F(count, base**(i+s))
                    traces[branch] += weight*amp*(z0+1/(base*z0))
                    if branch == 0:
                        norm += weight*(1+F(1, base))
        difference = (traces[0]-traces[1])/norm
        check((difference == 0) == (j <= extra), "逐能级求迹")
    print(f"固定 q={q}，M={size}，L={extra}，缩短 {short} 步。"
          f"多项式次数 {len(f)-1}，基态差 {ground}，各指定迹相同。")


def singular():
    # 以常数项为一归一化式 (36)，取 D=1。微分方程决定 Taylor 系数。
    f = [F(1), F(-4)]
    degree = 1024
    for n in range(1, degree):
        f.append(((2*n-4)*f[-1]+(3-n)*f[-2])/(n+1))
    # 圆周积分给出导数平方和至多 20 exp(2)<152，余项再用 Cauchy–Schwarz。
    partial = sum((i*a)**2 for i, a in enumerate(f))
    check(0 <= 152-partial < F(degree, 16), "一致余项必须小于 1/4")
    check(all(abs(value(f, F(i, 8))) < F(1, 4) for i in range(4, 9)), "边界附近的值")
    check(f[0] == 1, "常数项保留")
    print("式 (36) 乘以 exp(1) 后截到 1024 次，闭圆盘上一致误差小于 1/4。五个检验点通过。")


def spacing(size, extra, short, precision):
    # 误差为 2^(-precision)。检查所有节点对及插值系数之和。
    w = F(extra, size)
    width = w+F(short, size)
    base = 72*width/w
    n = 0
    while n < extra//2 and base**(2*n+2) <= 2**precision:
        n += 1
    check(n >= 1, "选点数")
    s = (extra+1)//2
    points = [1+F(s+i*((extra-s)//n), size) for i in range(n+1)]
    alpha = 1-F(short, 2*size)
    total = F(0)
    for i, x in enumerate(points):
        inverse = F(1)
        for j, y in enumerate(points):
            if i == j:
                continue
            factor = abs(x-y)/(x+y-2*alpha)
            check(factor >= abs(i-j)*w/(12*n*width), "因子下界")
            inverse /= factor
        total += inverse
    check(total <= (24*n*width/w)**n/factorial(n) <= base**n, "式 (31)")
    check(total**2 <= 2**precision, "噪声项")
    print(f"M={size}，L={extra}，缩短 {short} 步，误差 2^(-{precision})。式 (31) 的 {n+1} 个节点通过。")


for values in [(4, 2, 0), (6, 3, 0), (12, 3, 0), (12, 4, 2)]:
    compare(*values)
singular()
for values in [(256, 48, 0, 160), (4096, 63, 64, 256), (10**5, 1000, 20000, 512)]:
    spacing(*values)
