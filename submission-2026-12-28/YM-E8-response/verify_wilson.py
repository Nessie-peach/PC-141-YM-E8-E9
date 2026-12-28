from decimal import Decimal as D, getcontext
from itertools import product

getcontext().prec = 76
signs = (-1, 1)
states = list(product(signs, repeat=5))
indices = range(len(states))
q = 8


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def multiply(a, b):
    columns = list(zip(*b))
    return [[dot(row, col) for col in columns] for row in a]


def trace_pair(a, b):
    return sum(a[i][j]*b[j][i] for i in indices for j in indices)


def blank():
    return [[0 for _ in indices] for _ in indices]


def direct(h):
    # Z₂ 空间盒 2×1×1。第一条轴向边固定为 1，另一条携带空间环的符号。
    kernel = blank()
    score = [blank(), blank()]
    for i, a in enumerate(states):
        for j, b in enumerate(states):
            spatial = sum(a[r]*a[r+1]+b[r]*b[r+1]-2 for r in (1, 3)) // 2
            for t, u in product(signs, repeat=2):
                layers = [t*u, t*u*a[0]*b[0]]
                for x in (0, 1):
                    layers[x] += a[1+x]*b[1+x]+a[3+x]*b[3+x]-3+spatial
                total = sum(layers)
                assert total % 2 == 0 and total >= -24
                w = h**(12 + total//2)
                kernel[i][j] += w
                for x in (0, 1):
                    score[x][i][j] += w*layers[x]
    return kernel, score


def spectrum(u):
    # 独立分解为一个环变量及两组各含两个自旋的转移矩阵。
    square = u*u
    a, b, c = 1+square, 2*square, square*(1+square)
    gap = ((a-c)**2+4*b*b).sqrt()
    top, other = (a+c+gap)/2, (a+c-gap)/2
    ratio = (top-a)/b
    chain = sum((x/top)**q for x in (top, other, 1-square, square*(1-square)))
    z = (1+((1-u)/(1+u))**(2*q))*chain**2
    return z, 2*(1+u)**2*top**2, ratio


def check(h):
    kernel, score = direct(h)
    square = multiply(kernel, kernel)
    fourth = multiply(square, square)
    sixth = multiply(fourth, square)
    raw = trace_pair(fourth, fourth)
    u = 1/D(h)
    z, top, ratio = spectrum(u)
    scale = top*h**12
    ground = [ratio**(int(a != b)+int(c != d)) for _, a, b, c, d in states]
    assert abs(raw/scale**q-z) < D('1e-65')
    assert all(abs(dot(row, ground)/scale-v) < D('1e-65') for row, v in zip(kernel, ground))
    eps = D('1e-20')
    derivative = (spectrum(u*(-2*eps).exp())[0].ln() - spectrum(u*(2*eps).exp())[0].ln())/(2*eps)
    error = D(0)
    for f in [(1, 0, 0, 0), (3, -2, 5, -4), (1, 1, 1, 1), (-2, 0, 0, 1)]:
        def layer(x, y):
            return [[x*p+y*r for p, r in zip(a, b)] for a, b in zip(*score)]
        left = multiply(layer(*f[:2]), kernel)
        right = multiply(kernel, layer(*f[2:]))
        mark = [[p+r for p, r in zip(a, b)] for a, b in zip(left, right)]
        periodic = D(trace_pair(mark, sixth))/raw
        vacuum = dot(ground, [dot(row, ground) for row in mark])/dot(ground, ground)/scale**2
        reflected = D(trace_pair(multiply(square, list(zip(*mark))), multiply(square, mark)))/raw-periodic**2
        diff = periodic-vacuum
        error = max(error, abs(derivative - D(2*q)*diff/sum(f)))
        assert 0 < diff**2 <= (z-1)*reflected and error < D('1e-32')
    print(f"exp(2y)={h}，4 种权重，Z={z:.10f}，对数导数最大绝对差 {error:.3E}，反射界通过。")


for h in [2, 3, 6]:
    check(h)
