from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import prod


def check_path(q, t, symmetric):
    # 取有理参数，使非对易例子的两个特征值也为有理数。
    s = 1 / t - t
    m = q // 2
    if symmetric:
        slope = ((1, -1), (-1, 1))
        top, low, top_derivative = F(2), 2 * s, F(0)
    else:
        slope = ((2, 0), (0, 1))
        gap = 1 / t + t
        top, low = (2 + 3 * s + gap) / 2, (2 + 3 * s - gap) / 2
        top_derivative = (3 + s / gap) / 2
    weight = {(i, j): 1 + s * slope[i][j] for i, j in product(range(2), repeat=2)}
    score = {(i, j): slope[i][j] / weight[i, j] for i, j in weight}
    total, first, pair = F(0), F(0), F(0)
    marginal = defaultdict(F)
    for word in product(range(2), repeat=q):
        edges = list(zip(word, word[1:] + word[:1]))
        w = prod(weight[e] for e in edges)
        total += w
        first += w * score[edges[0]]
        pair += w * score[edges[0]] * score[edges[m]]
        marginal[word[:m+1]] += w
    assert total == top**q + low**q
    z = total / top**q
    mean = first / total
    g = pair / total - mean**2
    speed2 = (q * (mean - top_derivative / top))**2 / (4 * (z - 1))
    assert g > 0 and speed2 <= m**2 * g
    assert (speed2 == m**2 * g) == symmetric

    centers = [m//2] if m % 2 else [m//2-1, m//2]
    def observable(w):
        return sum(score[w[k], w[k+1]] for k in centers) / len(centers) - mean

    centered = {w: observable(w) for w in marginal}
    boundary_weight, conditional_sum = defaultdict(F), defaultdict(F)
    for w, p in marginal.items():
        key = (w[0], w[-1])
        boundary_weight[key] += p
        conditional_sum[key] += p * centered[w]
    prediction = sum(v**2 / boundary_weight[key] for key, v in conditional_sum.items()) / total
    assert prediction >= g and (prediction == g) == (m % 2 == 1 or symmetric)

    # 一次随机单点条件更新的平方对应两次更新后的自相关。
    def update(w):
        value = F(0)
        for i in range(1, m):
            options = [w[:i] + (j,) + w[i+1:] for j in range(2)]
            value += sum(marginal[v] * centered[v] for v in options) / sum(marginal[v] for v in options)
        return value / (m-1)

    autocorrelation = sum(p * update(w)**2 for w, p in marginal.items()) / total
    variance = sum(p * centered[w]**2 for w, p in marginal.items()) / total
    assert prediction <= autocorrelation <= variance
    assert (prediction == autocorrelation) == (m == 2)
    return speed2 / (m**2 * g), g / prediction


ratios = []
for q in [4, 6, 8, 10]:
    for t in [F(2, 3), F(3, 4), F(4, 5), F(9, 10)]:
        for symmetric in [False, True]:
            ratios.append(check_path(q, t, symmetric))
    print(f"周期 {q}，8 组各枚举 {2**q} 条闭合路径，导数、条件投影与自相关检查通过。")
print(f"角速度平方界等号 {sum(x == 1 for x, _ in ratios)} 组，条件投影界等号 {sum(y == 1 for _, y in ratios)} 组。")
print(f"非对易例的最小角速度平方比 {float(min(x for x, _ in ratios)):.10f}。")
