from itertools import product
from math import prod

assert __debug__


def advance(x, axis, size):
    return tuple((t + (j == axis)) % size for j, t in enumerate(x))


def visible(size, sides, origin):
    axes = [tuple((a+i) % size for i in range(m)) for a, m in zip(origin, sides)]
    box = set(product(*axes))
    links = {(x, j) for x in box for j in range(3) if advance(x, j, size) in box}
    return box, links


def shell_check(size, sides):
    box, links = visible(size, sides, (size-1, size//2, 1))
    n = prod(sides)
    area = sum(n//m for m in sides if m < size)
    assert len(box) == n and len(links) == 3*n-area
    # 逐次剔除一个格距邻域越出剩余集合的位置
    interior = box
    offsets = tuple(product(range(-1, 2), repeat=3))
    for k in range(size+2):
        expected = prod(m if m == size else max(m-2*k, 0) for m in sides)
        assert len(interior) == expected
        assert len(box-interior) <= min(n, 2*k*area)
        if interior != box or area:
            interior = {x for x in interior
                        if all(tuple((a+t) % size for a, t in zip(x, delta)) in interior
                               for delta in offsets)}
    return size+2


def lift_check(m, k):
    # 在盒子同一相对位置比较两个环面上全部可见链标记
    shifts = list(product(range(-k, k+1), repeat=3))
    moves = [(shift, j) for shift in shifts for j in range(3) if shift[j] < k]
    first, second = 2*m, m*m
    origin = (first-1, first-2, 1)
    _, small = visible(first, (m,)*3, origin)
    _, large = visible(second, (m,)*3, (0, 0, 0))
    assert 2*k < m and len(small) == len(large)
    checks = 0
    for x in product(range(m), repeat=3):
        for delta, axis in moves:
            y = tuple((a+t+o) % first for a, t, o in zip(x, delta, origin))
            z = tuple((a+t) % second for a, t in zip(x, delta))
            assert ((y, axis) in small) == ((z, axis) in large)
            checks += 1
    return checks


cases = [(5, (1, 1, 1)), (6, (6, 6, 6)), (9, (1, 6, 9)), (12, (7, 8, 11)),
         (17, (12, 12, 12)), (41, (12, 12, 12)), (101, (12, 12, 12))]
print(f"盒内边界层的 {sum(shell_check(*item) for item in cases)} 组计数和面积界通过。")
for m, k in ((5, 1), (8, 2), (9, 3)):
    print(f"m={m}，半径 {k}，两种外部尺寸的 {lift_check(m, k)} 条局部链标记一致。")
