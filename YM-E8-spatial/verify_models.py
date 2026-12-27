from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial, isqrt, prod


def check(truth, label):
    if not truth:
        raise ArithmeticError(label)


def make_law(v, r):
    width = isqrt(v // r)
    blocks = [[v // 2 + j * width + offset - width // 2
               for j in range(-r, r + 1)] for offset in range(width)]
    central = [k for nodes in blocks for k in nodes]
    check(min(central) > 0 and max(central) < v and len(set(central)) == len(central), "插值节点")
    base = [F(comb(v, k), 2**v) for k in range(v + 1)]
    minimum = min(base[k] for k in central)
    change = width * minimum * factorial(r)**2 * F(width, v)**(2 * r) / 2
    plus = base.copy()
    plus[v] += change
    for nodes in blocks:
        for node in nodes:
            coef = prod(F(v - j, node - j) for j in nodes if j != node)
            plus[node] -= change * coef / width
    check(sum(plus) == 1 and min(plus) > 0, "概率归一与正性")
    check(all(abs(plus[k] - base[k]) <= base[k] / 2 for k in range(v)), "每个中心层的扰动")
    return plus, plus[::-1], change


def pattern(law, size, positive):
    # 给定前 size 个位置的具体正负号，按各层相容的构型数直接求概率。
    v = len(law) - 1
    return sum(law[k] * F(comb(v - size, k - positive), comb(v, k))
               for k in range(positive, v - size + positive + 1))


def test_small(plus, minus):
    # 对 8 个位置的全部 256 个构型逐一求迹，检验离散矩推导。
    v = len(plus) - 1
    states = list(product((-1, 1), repeat=v))
    for law, sign in [(plus, 1), (minus, -1)]:
        probabilities = [law[s.count(1)] / comb(v, s.count(1)) for s in states]
        top = max(probabilities)
        check(probabilities.count(top) == 1 and states[probabilities.index(top)] == (sign,) * v, "枚举基态")
        for size in (1, 2):
            for sites in combinations(range(v), size):
                observed = sum(p * prod(s[j] for j in sites) for p, s in zip(probabilities, states))
                check(observed == 0, "枚举低阶矩")
        check(sum(probabilities) == 1, "枚举总概率")
    print("8 个位置的 256 个构型，逐项枚举通过。")


def test_family(side, r):
    v = side**3
    plus, minus, change = make_law(v, r)
    for size in range(1, 2 * r + 1):
        for positive in range(size + 1):
            target = F(1, 2**size)
            for law in (plus, minus):
                check(pattern(law, size, positive) == target, f"联合分布 {side} {r} {size} {positive}")
    check(pattern(plus, 2 * r + 1, 2 * r + 1) != pattern(minus, 2 * r + 1, 2 * r + 1), "下一阶区分")
    one = [w / comb(v, k) for k, w in enumerate(plus)]
    top = one[-1]
    check(top > max(one[:-1]) and top == F(1, 2**v) + change, "唯一基态概率")
    check(plus[-1] == minus[0] and minus[-1] == plus[0], "反转")
    if side == 2:
        test_small(plus, minus)
        return
    check(64 * r <= v and 2 * r <= side, "空间与时间容量")
    # 用总周期的配分函数比验证。每个动力学因子在整周期的激发权重比为 2 的负 side 次方。
    z = F(1, 2**side)
    check(max(one[:-1]) < top * z, "静态因子不产生较小能隙")
    p_ground = top / (1 + z)**v
    ratios = []
    for j in [1, 2, 3]:
        static = sum(comb(v, k) * p**j for k, p in enumerate(one))
        ratios.append(static * ((1 + z**j) / (1 + z)**j)**v)
    q = ratios[2] / ratios[1]
    check(ratios[0] == 1 and ratios[1] <= q <= p_ground and 2 * q > p_ground, "整周期下界")
    # 同一位置的两个翻转算子。按两个起始状态分别求周期迹，另核对基态的一步传播。
    forward = F(1, 2)
    backward = F(1, 2**(side - 1))
    thermal = (forward + backward) / (1 + z)
    check(thermal > forward and forward * backward == z, "二能级反射读数")
    check(sum(law[k] * F(2 * k - v, v) for k in range(v + 1) for law in [plus]) == 0, "原周期均值")
    print(f"V={v}，r={r}，至 {2*r} 阶联合分布相同，第 {2*r+1} 阶有差别。"
          f"基态差为 2，Q/p₀ 在 (1/2,1] 内，单步翻转关联为 {thermal}。")


for parameters in [(2, 1), (4, 1), (6, 2), (6, 3), (8, 3), (8, 4)]:
    test_family(*parameters)
print("临界模型的有理数核验通过。")
