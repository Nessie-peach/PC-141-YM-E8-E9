from fractions import Fraction as F
from math import factorial

assert sum(F(4**j, factorial(j)) for j in range(11)) > 52
tau = F(53, 51)


def verify(m, volume, prep, cap, expected):
    sites = 2*m*volume
    links = 4*sites
    step = 4*links
    start = links+prep*step
    budget = 4*(start+(cap-1)*step)
    v = F(9*volume, 8)
    w = F((12*m-3)*volume, 8)
    cx = F(3*volume, 2)
    single = v*v*(24*w-1)
    y = F(1, 10**9)
    # 有理数上界 exp(x) <= 1/(1-x)。
    x = 36*sites*y
    assert 0 < x < 1
    signal = (x/(1-x))**2*single

    def work(n, length):
        return n*(start+step*(length-1))

    def bounds(n, length):
        cost = work(n, length)
        a = 12*y*(cost-n*links)
        assert 0 <= a < 1
        h = v*v*(8*w-1)/length
        pz = 4*v*v*w/length**2
        if n == 3:
            low, high = h+4*pz, tau*h+4*tau**2*pz
        else:
            low = v*(v*w+cx**2-v/4)/length
            high = tau*h/2+tau**2*pz
        assert 0 < low < high
        return low*(1-a), (high+signal)/(1-a)

    feasible = {}
    for n in (3, 4):
        largest = 1+(budget-n*start)//(n*step)
        assert work(n, largest) <= budget < work(n, largest+1)
        intervals = [bounds(n, i) for i in range(1, largest+1)]
        feasible[n] = (largest, min(l for l, h in intervals), min(h for l, h in intervals))
    assert feasible[4][0] == cap
    low = feasible[4][1]/feasible[3][2]
    high = feasible[4][2]/feasible[3][1]
    assert 0 < low < high
    if expected == "win":
        assert high < 1
    else:
        assert low > 1
    print(2*m, volume, prep, budget, feasible[3][0], cap,
          low.numerator*10000//low.denominator/10000,
          -((-high.numerator*10000)//high.denominator)/10000, expected)


print("q V J budget M3max M4max lower upper U4_vs_B")
for setup in [(4, 64), (5, 80), (6, 120)]:
    for case in [(0, 12, "win"), (1, 12, "win"), (48, 1, "loss")]:
        verify(*setup, *case)
