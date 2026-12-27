from fractions import Fraction as F
from math import isqrt, prod


def check(ok, description):
    if not ok:
        raise ArithmeticError(description)


def power(t, p):
    if p.denominator == 1:
        return t**p.numerator
    check(p == F(3, 2), "只检验指定的非整数阶")
    root = F(isqrt(t.numerator), isqrt(t.denominator))
    check(root*root == t, f"节点 {t} 的平方根应为有理数")
    return t*root


def moment(law, p):
    return sum(value*power(t, p) for t, value in law.items())


def accumulate(law, node, mass):
    law[node] = law.get(node, F(0))+mass


def build(p, c, y, nodes):
    # 单独保留 c，在两个余下的测度中加入同一组正质量点。
    tail = 1-c
    left, right = {F(0): c}, {y: c}
    if p == 1:
        for law in [left, right]:
            accumulate(law, F(0), tail)
    else:
        high = c*y/tail
        tau = F(1, 1024)
        for law, point, sign in [(left, high, 1), (right, F(0), -1)]:
            accumulate(law, point, tail*(1-tau))
            q = F(1, 2)+sign*high/8
            check(0 < q < 1, "加入的概率必须在开区间内")
            accumulate(law, F(4), tail*tau*q)
            accumulate(law, F(0), tail*tau*(1-q))
    reserves = {u: F(1, 2**(16+i)) for i, u in enumerate(nodes)}
    for law in [left, right]:
        for node, mass in reserves.items():
            accumulate(law, F(0), -mass)
            accumulate(law, node, mass)
    return left, right, reserves


def correction(r, nodes, reserves, diff, p, slack, previous):
    # 直接计算 Lagrange 基值。选取足够大的平方数，随后逐项核验所有限额。
    scale = max(0, diff.numerator.bit_length()-diff.denominator.bit_length()+1)
    bits = max(previous+2, 2*scale+8*r+60)
    for trial in range(20):
        t = F(2**bits)
        weight = diff/prod(t-u for u in nodes)
        signed = {t: weight}
        for u in nodes:
            basis = prod((t-v)/(u-v) for v in nodes if v != u)
            signed[u] = -weight*basis
        variation = {z: abs(m) for z, m in signed.items()}
        small = all(variation[u]*2**(r+2) <= reserves[u] for u in nodes)
        bounded = (moment(variation, 0)+moment(variation, r-1))*2**r <= 1
        budget = p.denominator == 1 or moment(variation, p)*2**(r+1) <= slack
        if small and bounded and budget:
            return bits, signed
        bits *= 2
    raise ArithmeticError(f"第 {r} 阶没有找到满足式 (10) 的节点")


def verify(p, c, y, stop):
    nodes = [F(1, (i+2)**2) for i in range(stop)]
    left, right, reserves = build(p, c, y, nodes)
    slack = 1-max(moment(law, p) for law in (left, right))
    check(slack > 0, "初始余量")
    start = (p.numerator+p.denominator-1)//p.denominator
    shifts = []
    for r in range(start, stop+1):
        target, other = sorted((left, right), key=lambda m: moment(m, r))
        diff = moment(other, r)-moment(target, r)
        check(diff > 0, "此组例子应包含非零修正")
        bits, signed = correction(r, nodes[:r], reserves, diff, p, slack,
                                  shifts[-1] if shifts else 0)
        shifts.append(bits)
        for s in range(r+1):
            check(moment(signed, s) == (diff if s == r else 0), f"第 {r} 步的 {s} 次矩")
        for z, delta in signed.items():
            accumulate(target, z, delta)
        for law, x in [(left, F(0)), (right, y)]:
            check(min(law.values()) > 0 and sum(law.values()) == 1, "正性与归一化")
            check(law[x] >= c and moment(law, p) < 1, "多数点与矩限额")
            check(all(law[u] >= 3*m/4 for u, m in reserves.items()), "旧节点的保留质量")
        for s in range(r+1):
            check(moment(left, s) == moment(right, s), f"直接求和的 {s} 次矩")
    print(f"p={p}，c={c}，B=1，多数点距离 {y}。第 {start} 至 {stop} 步均通过。")
    print("新增节点为 2 的下列次幂", ", ".join(map(str, shifts)))


verify(F(1), F(2, 3), F(7, 5), 6)
verify(F(3, 2), F(4, 5), F(9, 16), 5)
verify(F(2), F(2, 3), F(43, 50), 6)
print("每步的有符号矩、总变差界、概率正性、归一化、受控矩余量和全部低阶矩通过。")
