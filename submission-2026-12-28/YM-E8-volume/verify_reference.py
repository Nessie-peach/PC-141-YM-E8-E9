from fractions import Fraction as F
from itertools import product

spin = (-1, 1)


def verify(k):
    # 二值参照，固定邻居 z 时，候选 x 的接受率为 k 的 x(1+z)-2 次方。
    c = k**-4
    residual = {}
    cost = {}
    for z in spin:
        first = {x: k**(x*(1+z)-2)/2 for x in spin}
        acceptance = sum(first.values())
        cost[z] = 1/acceptance
        for x in spin:
            residual[x, z] = (first[x]-c/2+(1-acceptance)*first[x]/acceptance)/(1-c)
        assert sum(residual[x, z] for x in spin) == 1
    # 单个待求位置在倒序中可能来回依赖，用两条线性方程直接求边缘。
    slope = residual[1, 1]-residual[1, -1]
    plus = (c/2+(1-c)*residual[1, -1])/(1-(1-c)*slope)
    marginal = {-1: 1-plus, 1: plus}
    joint = {}
    weights = {(x, z): k**(x+z+x*z) for x, z in product(spin, repeat=2)}
    for x, z in weights:
        joint[x, z] = (marginal[z]*(c/2+(1-c)*residual[x, z])+
                       marginal[x]*(c/2+(1-c)*residual[z, x]))/2
    assert joint == {row: p/sum(weights.values()) for row, p in weights.items()}
    assert sum(joint.values()) == 1
    assert 1+1/c <= 2/c
    assert all(1 <= w <= 1/c for w in cost.values())
    print(k, plus, joint[1, 1], 1+1/c)


print("k prob_plus prob_both expected_events")
for ratio in (F(101, 100), F(11, 10), F(3, 2)):
    verify(ratio)
