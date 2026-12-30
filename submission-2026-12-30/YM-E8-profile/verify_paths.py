from fractions import Fraction as F
from itertools import product
from math import erf, prod, sqrt

assert __debug__
states = range(2)
pi = (F(1, 3), F(2, 3))
mode = ((F(2), -F(1)), (-F(1), F(1, 2)))
lag = F(1, 4)
step = [[pi[j] * (1 + lag * mode[i][j]) for j in states] for i in states]


def path_checks(d, r):
    vacuum = {}
    for path in product(states, repeat=d+1):
        vacuum[path] = pi[path[0]] * prod(step[i][j] for i, j in zip(path, path[1:]))
    periodic = dict.fromkeys(vacuum, F(0))
    for cycle in product(states, repeat=d+r):
        periodic[cycle[:d+1]] += prod(step[i][j] for i, j in zip(cycle, cycle[1:] + cycle[:1]))
    norm = sum(periodic.values())
    assert sum(vacuum.values()) == 1 and norm == 1 + lag**(d+r)
    distance = 0
    test = 0
    for path, mass in periodic.items():
        kernel = 1 + lag**r * mode[path[0]][path[-1]]
        assert mass == vacuum[path] * kernel
        distance += abs(mass / norm - vacuum[path]) / 2
        if kernel > norm:
            test += mass / norm - vacuum[path]
    assert distance == test > 0
    return 2**(r+d)


def log_coefficients(series):
    # 对数导数与原级数相乘得到原导数
    assert series[0] == 1
    result = [F(0)]
    for n in range(1, len(series)):
        result.append(series[n] - sum(k * result[k] * series[n-k] for k in range(1, n)) / n)
    return result


def series_checks(d, r, z):
    last = 3*r
    moments = [sum(pi[i]*pi[j]*mode[i][j]**k for i, j in product(states, repeat=2))
               for k in range(5)]
    series = [F(0)] * (last+1)
    coeff = F(1)
    for k in range(4):
        series[k*r] += coeff * moments[k]
        if k*r+d <= last:
            series[k*r+d] += coeff * moments[k+1]
        coeff *= (z-k) / (k+1)
    result = log_coefficients(series)
    if d+r <= last:
        result[d+r] -= z
    result[2*r] -= z * (z-1) / 2
    assert not any(result[:last])
    assert result[last] == (z*(z-1)*(z-2)/6 + (d == r)*z*(z-1)/2) / 2


def binomial_distance(n, p, q):
    # 共同分母下的二项分布，逐项精确求和
    assert 0 < p < q < 1
    def counts(probability):
        x, y = probability.numerator, probability.denominator - probability.numerator
        value = y**n
        for k in range(n+1):
            yield value
            value, remainder = divmod(value * (n-k)*x, (k+1)*y)
            assert remainder == 0
    left, right = p.denominator**n, q.denominator**n
    delta = sum(abs(i*right - j*left) for i, j in zip(counts(p), counts(q)))
    return F(delta, 2*left*right)


pairs = [(d, r) for r in range(1, 6) for d in range(r, 11-r)]
print(f"{len(pairs)} 组段长与空白长度，共 {sum(path_checks(*pair) for pair in pairs)} 条周期路径通过。")
count = 0
for r in range(1, 9):
    for d in (r, r+1, 3*r, 4*r):
        for z in (F(-1), F(1, 2), F(3, 2), F(2)):
            series_checks(d, r, z)
            count += 1
print(f"参照转移的 {count} 组有理数级数均通过至 3r 阶。")
for d_factor in (1, 3):
    errors = []
    for r in (3, 4, 5, 6):
        n = 4**r
        x, y = F(1, 2**r), F(1, 2**(d_factor*r))
        distance = binomial_distance(n, (1+y)/2, (1+y)*(1+x)/(2*(1+x*y)))
        assert 0 < distance < 1
        errors.append(abs(float(distance) - erf(1 / (2 * sqrt(2)))))
    assert errors[-1] < 0.001 and errors[-1] < errors[0]
    print(f"独立二态参照，d={d_factor}r，r=3 至 6，临界值绝对差为", *(f"{e:.8f}" for e in errors))
