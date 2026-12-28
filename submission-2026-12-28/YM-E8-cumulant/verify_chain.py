from fractions import Fraction as F
from math import comb, factorial
from itertools import combinations, product


def check_geometry(shape):
    stars = {}
    def step(x, i):
        return tuple((v+(j == i)) % shape[j] for j, v in enumerate(x))
    for x in product(*(range(n) for n in shape)):
        for i, j in combinations(range(4), 2):
            face = {(x,i), (x,j), (step(x,i),j), (step(x,j),i)}
            for edge in face:
                stars.setdefault(edge, []).append(face-{edge})
    colors = {}
    for edge, paths in stars.items():
        neighbors = set.union(*paths)
        assert len(paths) == 6 and len(neighbors) == 18
        used = {colors[e] for e in neighbors if e in colors}
        colors[edge] = min(set(range(19))-used)
    assert all(colors[e] != colors[h] for e, paths in stars.items() for path in paths for h in path)
    print(f"环面 {shape}，{len(stars)} 条链，六条路径各自用链，着色使用 {max(colors.values())+1} 种颜色。")


def check_moments(z):
    # 用 Haar 坐标的 Catalan 矩逐项积分。指数 Taylor 余项由几何级数控制。
    if not z:
        assert F(1, 4) == F(3, (4+z)*(3+2*z))
        return
    n = 200
    rest = F(z**(n+1), factorial(n+1))/(1-F(z,n+2))
    def moment(j):
        return F(comb(j,j//2), (j//2+1)*2**j) if j % 2 == 0 else 0
    raw = [sum(F(z**i,factorial(i))*moment(i+k) for i in range(n+1)) for k in range(3)]
    a, b, c = raw
    assert a > rest and b > rest and c > rest
    low = (b-rest)/(a+rest)
    high = (b+rest)/(a-rest)
    lower = (c-rest)/(a+rest)-high**2
    upper = (c+rest)/(a-rest)-low**2
    assert low >= F(z,z+4) and 1-high**2 >= F(3,z+4)
    assert lower >= F(3, (4+z)*(3+2*z)) and upper-lower < F(1,10**24)
    assert lower <= 1-low**2-3*low/z and upper >= 1-high**2-3*high/z


for shape in [(4,4,4,8), (5,6,7,10)]:
    check_geometry(shape)
for field in range(41):
    check_moments(field)
print("z=0 至 40 的 41 组单链 Haar 矩通过，方差区间宽度小于 10^(-24)。")
