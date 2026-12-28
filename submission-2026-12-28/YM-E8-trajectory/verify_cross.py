from fractions import Fraction as F
from itertools import product


def verify(prob, keep):
    # 一个二值切口，两个半周的读数都等于切口值。
    mass = [1-prob, prob]
    paths = {a: mass[a[0]]*(keep*(a[0] == a[1])+(1-keep)*mass[a[1]])
             for a in product(range(2), repeat=2)}
    assert sum(paths.values()) == 1
    target = 2*prob*(1-prob)*(1-2*prob)
    b = 2*prob*(1-prob)
    total = [F(0)]*13
    for sample in product(paths, repeat=4):
        weight = F(1)
        for row in sample:
            weight *= paths[row]
        z = [F(sum(row), 2)-prob for row in sample]

        def pair(i, j):
            p = F(sum((x-y)**2 for x, y in zip(sample[i], sample[j])), 2)
            h = sum((x-y)**2*(x+y-2*prob) for x, y in zip(sample[i], sample[j]))/2
            return p, h

        def read(i, j, k):
            # 从原读数和独立轨迹的时间均值直接计算。
            return F(sum((x-y)**2*(x+y-sum(sample[k]))
                         for x, y in zip(sample[i], sample[j])), 2)

        def group(i, j, k, t):
            return (read(i, j, k)+read(i, j, t)+read(k, t, i)+read(k, t, j))/4

        p, h = pair(0, 1)
        y = (z[0]+z[1])/2
        baseline = read(0, 1, 2)
        f, g, r = group(0, 1, 2, 3), group(0, 2, 1, 3), group(0, 3, 1, 2)
        u4 = (f+g+r)/3
        u3 = (baseline+read(0, 2, 1)+read(1, 2, 0))/3
        vals = [(h-target)**2, (p-b)**2, z[0]**2, p*y, h*y, baseline, f, u4,
                (baseline-target)**2, (f-target)**2, (u4-target)**2, (f-g)**2, u3]
        for i, val in enumerate(vals):
            total[i] += weight*val
    h, p, z, d, e, eb, ef, eu, vb, vf, vu, gap, eu3 = total
    assert eb == ef == eu == eu3 == target
    assert d and e and 2*d*d != 2*b*e
    assert vb == h+4*b*b*z+4*p*z
    assert vf == h/2+b*b*z-2*b*e+p*z+2*d*d
    assert vf-vu == gap/3 > 0
    print(prob, keep, target, d, e, vb, vf, vu)


print("prob keep D d e VarB VarF VarU4")
for p, k in product((F(1, 4), F(2, 3)), (F(1, 3), F(9, 10))):
    verify(p, k)
