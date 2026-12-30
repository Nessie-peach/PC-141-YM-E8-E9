from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import prod

assert __debug__


@lru_cache(None)
def patterns(length, m, k):
    return Counter(tuple((x+i) % length < m for i in range(-k, k+1)) for x in range(m))


def mix(length, m, k):
    size = 8*k
    if m < 2*k:
        return [(m, F(1))]
    gap = length-m
    a = 2*k if gap >= 2*k else size-gap
    return [(a, F(a, m)), (size, 1-F(a, m))]


cases = 0
for k in (1, 2, 4, 12, 24):
    size = 8*k
    for length in (size, size+1, size+7, 2*size+1):
        for m in range(1, length+1):
            expected = defaultdict(F)
            for h, weight in mix(length, m, k):
                assert 0 <= weight <= 1
                for word, count in patterns(size, h, k).items():
                    expected[word] += weight*count/h
            assert {word: p*m for word, p in expected.items() if p} == patterns(length, m, k)
            cases += 1
print(f"逐点可见序列完全匹配，共 {cases} 组。")


def faces(length, box):
    edges = [m - int(m < length) for m in box]
    return sum(box[i]*edges[i-1]*edges[i-2] for i in range(3))


count = 0
for k in (12, 24):
    size = 8*k
    length = size*5+7
    for box in product((2, 2*k-1, 2*k, size+1, length-1, length), repeat=3):
        result = F(0)
        for row in product(*(mix(length, m, k) for m in box)):
            h, p = zip(*row)
            result += prod(p)*F(faces(size, h), prod(h))
        assert result == F(faces(length, box), prod(box))
        count += 1
print(f"Wilson 共同基本面首项按体积归一后完全匹配，共 {count} 组。")

# 非均匀可逆二态参照，逐条枚举两种周期的完整闭路
pi = (F(1, 3), F(2, 3))
for x in (F(1, 4), F(1, 2), F(3, 4)):
    step = [[(1-x)*pi[j]+x*(i == j) for j in range(2)] for i in range(2)]
    laws = []
    for period in (8, 5):
        mass = defaultdict(F)
        for path in product(range(2), repeat=period):
            mass[path[0], path[4]] += prod(step[i][j] for i, j in zip(path, path[1:]+path[:1]))
        assert sum(mass.values()) == 1+x**period
        laws.append({key: v/(1+x**period) for key, v in mass.items()})
    p, q = laws
    full = sum(q[key]**2/p[key] for key in p)
    single = sum(sum(q[i, j] for j in range(2))**2/pi_i
                 for i, pi_i in enumerate(sum(p[k, j] for j in range(2)) for k in range(2)))
    assert full == (1+x**2)*(1+x**8)/(1+x**5)**2
    assert 1 < single < full <= 1+x**2
print("三组二态闭路枚举核对全片比值与边缘单调性。")
