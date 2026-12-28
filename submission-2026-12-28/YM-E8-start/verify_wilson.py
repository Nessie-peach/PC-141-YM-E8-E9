from csv import reader
from fractions import Fraction as F
from pathlib import Path

# 用上轮从支集及两时刻矩直接积分的结果作外部核验。
source = Path(__file__).resolve().parents[1]/"YM-E8-trajectory"/"haar_output.txt"
seen = set()
with source.open(encoding="utf8", newline="") as handle:
    rows = reader(handle, delimiter=" ")
    next(rows)
    print("q V M iid_ratio3 iid_ratio4 largest_difference")
    for row in rows:
        if row[0] == "U4/U3":
            continue
        q, volume, j, length, gap = map(int, row[:5])
        if gap != 16*q*volume:
            continue
        assert 1 <= j < q//2-1
        w = F((6*q-3)*volume, 8)
        t, u = 2*volume/w, 1/w
        scale = 8-u+F(16, length)
        ratios = []
        errors = []
        for n in [3, 4]:
            h = 1+t-u/4
            a = 4*h/n+(8-u-2*h)*2/(n*(n-1))
            s = 4*(n*(1+t)/((n-1)*(n-2))-u/(4*(n-1)))
            r = 16*t/(n*(n-1)*(n-2))
            value = ((length-1)*a+s)/length-r*(length-1)/length**2
            ratio = value/scale
            ratios.append(ratio)
            observed = F(row[n+5])
            # Haar 的谱收缩率至多 exp(-16) < 1/8000000。
            factor = F(8000001, 7999999)**(n+3)
            tol = F(1, 10**9)
            assert ratio/factor-tol <= observed <= ratio*factor+tol
            if length > 1:
                omitted = ratio+r*(length-1)/length**2/scale
                assert omitted/factor > observed+tol
            errors.append(abs(ratio-observed))
        seen.add((q, volume, length))
        print(q, volume, length, *(f"{float(z):.10g}" for z in ratios+[max(errors)]))
assert seen == {(q, v, m) for q, v in [(8, 64), (10, 80), (12, 120)] for m in range(1, 5)}
