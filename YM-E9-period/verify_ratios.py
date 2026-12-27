from fractions import Fraction as F
from itertools import combinations
from math import ceil, comb, prod


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def enumerate_law(steps, size, lengths, q):
    # 取 q=2^M，各态的单步转移和取整后的观测量均为有理数。
    entries = [(length, h) for length in lengths for h in range(1, size+1)]
    states = []
    for count in range(len(entries)+1):
        for subset in combinations(entries, count):
            exponent = sum(h for _, h in subset)
            level = sum(length for length, _ in subset)
            for j in (0, 1):
                readout = (1 << (level+j*steps))+q-2
                power = exponent+((count+j) % 2)
                dual_power = exponent+1-((count+j) % 2)
                states.append((power, dual_power, readout))
    return states


def direct(states, length, size):
    # 清除所有共同分母后，独立逐态求和。读数的分母是 (q-1)^s。
    largest = max(max(i, j) for i, j, _ in states)
    values = [[0, 0] for _ in range(size+1)]
    for i, j, readout in states:
        a = 1 << ((largest-i)*length)
        b = 1 << ((largest-j)*length)
        for row in values:
            row[0] += a
            row[1] += b
            a *= readout
            b *= readout
    return values, 1 << (largest*length)


def product_difference(s, size, q, lengths, period):
    result = 0
    for ell in range(1, s+1):
        factor = prod(1-F(2**(ell*n), 2**(h*period))
                      for n in lengths for h in range(1, size+1))
        result += comb(s, ell)*(q-2)**(s-ell)*(1-q**ell)*factor
    return (1-F(1, 2**period))*result


def verify(size, k, nodes, c):
    steps = size*k
    q = 2**steps
    lengths = [ceil(u*steps) for u in nodes]
    check(1-F(2, q)-F(len(nodes), q-1) > c, "选取的严格多数下界")
    states = enumerate_law(steps, size, lengths, q)
    check(2*len(states) == 4*2**(size*len(nodes)), "维数")
    check(sorted(i for i, _, _ in states) == sorted(j for _, j, _ in states), "空谱")
    for col in (0, 1):
        ground = [F(s[2], q-1) for s in states if s[col] == 0]
        check(ground == [col+1], "唯一基态和翻转振幅")
    for length in sorted(set(lengths)):
        values, den = direct(states, length, size)
        for s, (a, b) in enumerate(values):
            check(a == b, f"总步数 {length}，阶数 {s}")
        if length == steps:
            p0 = F(den, values[0][0])/(1+F(1, q**k))
            check(p0 > c, "直接配分函数")
    outside = 2*max(lengths)+1
    values, den = direct(states, outside, 2)
    diff = F(values[2][0]-values[2][1], den)
    check(diff == product_difference(2, size, q, lengths, outside) < 0, "式 (21) 外部读数")
    print(f"N={size}，k={k}，q={q}，维数 {2*len(states)}，周期步数 {lengths}。"
          f"p0>{c}，至 {size} 阶相同，总步数 {outside} 的二次矩可区分。")


verify(2, 3, [1, 2], F(9, 10))
verify(3, 2, [1, F(7, 6), F(3, 2)], F(9, 10))
verify(4, 1, [1, 2, 3], F(2, 3))
verify(4, 2, [1, F(101, 100), F(21, 20)], F(97, 100))
verify(5, 2, [1, F(7, 5)], F(99, 100))
verify(6, 1, [1, F(4, 3)], F(9, 10))
print("空谱、基态振幅、指定周期的逐态和及外部非零差均通过。")
