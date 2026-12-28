from math import atan, cos, exp, fsum, pi, sin, sqrt, tanh


def kernel(r, x):
    if abs(x) < 1e-13:
        return r
    return (sin(r*x/2)/sin(x/2))**2/r


def run(f, q, center):
    scale = f*q
    def pressure(y):
        return scale*tanh(scale*(y-center))
    def read(y):
        a = exp(-abs(scale*(y-center)))
        return (2*f*a/(1+a*a))**2
    def exact(y):
        u = scale*(y-center)
        return (pi/2-atan(exp(-u))) if u > 0 else atan(exp(u))
    intervals = []
    def visit(u, h):
        change = h*(pressure(u+2*h)-pressure(u-h))
        if change+1/16 <= 1/4:
            intervals.append((u,h))
        else:
            visit(u,h/2)
            visit(u+h/2,h/2)
    b = 2
    u = 1/8
    while u < b:
        visit(u, u/2)
        visit(1.5*u, u/2)
        u *= 2
    assert intervals[0][0] == 1/8 and sum(h for u,h in intervals) == b-1/8
    assert all(u+h == v for (u,h),(v,_) in zip(intervals,intervals[1:]))
    k = 36
    e = 1e-12*f*f
    eta = 3*e+48*f*f*2**(-k)
    angles = [2*pi*i/(4*k) for i in range(4*k)]
    rows = []
    for j in range(65):
        t = pi*(j+0.25)/65
        row = [(2*kernel(2*k,t-x)-kernel(k,t-x))/(4*k) for x in angles]
        assert fsum(map(abs,row)) <= 3+1e-11
        for degree in range(k+1):
            assert abs(fsum(w*cos(degree*x) for w,x in zip(row, angles))-cos(degree*t)) < 1e-11
        rows.append((cos(t),row))
    bound = 0
    error = 0
    for u,h in intervals:
        def at(x):
            return read(u+h*(1+x)/2)
        values = [at(cos(x)) + (-1)**j*e for j,x in enumerate(angles)]
        for x,row in rows:
            val = fsum(a*w for a,w in zip(values,row))
            error = max(error,abs(val-at(x)))
            assert abs(val-at(x)) <= eta
        # 用独立离散余弦系数及中点求积对角度进行浮点交叉核对。
        coeff = [fsum(a*cos(j*x) for a,x in zip(values,angles))/(4*k)*
                 (1 if not j else 2)*min(1,2-j/k) for j in range(2*k)]
        def upper(x):
            a = c = 0
            for v in coeff[:0:-1]:
                a, c = v+2*x*a-c, a
            return sqrt(max(0,coeff[0]+x*a-c+eta))
        count = 512
        bound += q*h/2*fsum(upper(2*(j+0.5)/count-1) for j in range(count))/count
    target = exact(b)-exact(1/8)
    assert 0 <= bound-target <= q*(b-1/8)*sqrt(2*eta)/2
    print(f"qF={scale}，段数 {len(intervals)}，比较点 {65*len(intervals)}，最大误差与式 (9) 之比 {error/eta:.5g}，角度增加量近似 {bound-target:.6g}。")


for size in [1, 8, 64]:
    run(size, 8, 0.711)
