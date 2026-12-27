from fractions import Fraction as F
from itertools import product
from math import comb, factorial, perm, prod


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def repeated(size, copies, q):
    # 直接按同一 h 中选取的标签数枚举状态，组合数记录简并。
    degree = 1+copies*size*(size+1)//2
    numbers = [[0]*(degree+1) for _ in range(size+1)]
    for counts in product(range(copies+1), repeat=size):
        multi = prod(comb(copies, n) for n in counts)
        offset = sum(h*n for h, n in enumerate(counts, 1))
        for j in (0, 1):
            numerator = q**(sum(counts)+j)+q-2
            bit = (sum(counts)+j) % 2
            value = multi
            for row in numbers:
                row[offset+bit] += value
                row[offset+1-bit] -= value
                value *= numerator
    check(not any(numbers[0]), "空谱一致")
    orders = []
    for s, row in enumerate(numbers[1:], 1):
        check(row[0] == (q-1)**s-(2*(q-1))**s, "基态读数")
        order = None
        for j in range(degree+1):
            # 原点平移至 1/q，清除共同分母后取 Taylor 系数。
            coefficient = sum(m*comb(h, j)*q**(degree-h) for h, m in enumerate(row) if h >= j)
            if coefficient:
                order = j
                break
        check(order is not None and order >= copies, "零点重数")
        orders.append(order)
    print(f"N={size}，重复标签 {copies} 个，q={q}，第 1 至 {size} 次矩差的零点重数为 {orders}。")


def spacing(steps, window, precision):
    # 误差为 2^(-precision)，用整数比较决定式 (25) 的向下取整。
    ratio = F(window, steps)
    base = 32/ratio
    n = 0
    while n < window and base**(2*(n+1)) <= 2**precision:
        n += 1
    check(1 <= n <= window and base**(2*n) <= 2**precision, "选点精度")
    points = [1+F(i*(window//n), steps) for i in range(n+1)]
    check(points[-1] <= 1+ratio and points[1]-points[0] >= ratio/(2*n), "节点间隔")
    exact = sum(prod((a+b-F(4, 3))/abs(a-b) for b in points if b != a) for a in points)
    estimate = (2*n*F(8, 3)/ratio)**n*F(2**n, factorial(n))
    check(exact <= estimate <= base**n and exact**2 <= 2**precision, "误差放大")
    print(f"M={steps}，增加 {window} 步，容许差为 2^(-{precision})，选 {n+1} 个节点。式 (24) 通过。")


def differences():
    # 多项式上用 Taylor 展开及容斥计数独立计算格点差分。
    total = 0
    for j in range(9):
        weights = [(-1)**(j-h)*comb(j, h) for h in range(j+1)]
        check(sum(map(abs, weights)) == 2**j, "差分放大")
        onto = [0]*(j+1)
        onto[0] = 1
        counts = [onto[j]]
        for _ in range(12):
            onto = [0]+[l*(onto[l]+onto[l-1]) for l in range(1, j+1)]
            counts.append(onto[j])
        for degree in range(13):
            for steps in (16, 64, 256):
                direct = steps**j*sum(w*(1+F(h, steps))**degree for h, w in enumerate(weights))
                expanded = sum(F(comb(degree, s)*counts[s], steps**(s-j)) for s in range(j, degree+1))
                expected = perm(degree, j)
                check(direct == expanded and direct >= expected, "单项式比较")
                if steps == 16:
                    initial = direct-expected
                else:
                    check((direct-expected)*steps <= 16*initial, "固定阶误差上界")
                total += 1
    print(f"单项式差分核对 {total} 组，最高八阶，放大系数与一阶误差界通过。")


for parameters in [(4, 1, 64), (6, 2, 64), (5, 3, 128), (4, 4, 128), (3, 5, 256), (3, 8, 512)]:
    repeated(*parameters)
for parameters in [(256, 37, 80), (4096, 512, 256), (10**5, 731, 640), (10**6, 10**4, 1024)]:
    spacing(*parameters)
differences()
