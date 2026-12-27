require "matrix"

def check(ok, label)
  raise label unless ok
end

def adj(matrix)
  matrix.conjugate.transpose
end

def real_value(value)
  check(value.imag.zero?, "结果须为实数")
  check(!value.real.is_a?(Float), "出现浮点运算")
  value.real
end

def change_basis(size)
  # 用复有理数构造基变换，使迹计算不依赖谱基底。
  vector = Matrix.column_vector(Array.new(size) { |i| Complex(i + 1, 1 - i) })
  u = Matrix.identity(size) - vector * adj(vector) * Rational(2, real_value((adj(vector) * vector)[0, 0]))
  check(adj(u) * u == Matrix.identity(size), "基变换须为酉矩阵")
  u
end

def direct_readings(transfer, raw, period, slab, j, target)
  normalizer = real_value((transfer**(2 * j * period)).trace)
  purity = real_value((transfer**(4 * j * period)).trace).quo(normalizer**2)
  a = (transfer**(2 * j * period - slab) * raw).trace.quo(normalizer)
  empty = transfer**(j * period - slab)
  h = lambda do |z|
    centered = raw - transfer**slab * z
    real_value((empty * adj(centered) * empty * centered).trace).quo(normalizer)
  end
  v = h.call(0) - a.abs2
  check(v >= 0 && v == h.call(a), "反射方差或复数中心化")
  check(h.call(target) == v + (a - target).abs2, "反射量的平移公式")
  [a, v, h.call(target), purity]
end

def compare(values, d, period, slab, j, target, j0 = 1)
  check(slab.even? && slab < period && j >= j0, "时间安排")
  u = change_basis(values.size)
  transfer = u * Matrix.diagonal(*values) * adj(u)
  raw = transfer**(slab / 2) * u * d * adj(u) * transfer**(slab / 2)
  measured = direct_readings(transfer, raw, period, slab, j, target)
  a, v, h, purity = measured
  rho = values.map { |x| x.quo(values.max)**period }
  sj = rho.sum { |x| x**(2 * j) }
  c = 1.quo(rho.sum { |x| x**(2 * j0) })
  expected_a = rho.each_index.sum { |i| rho[i]**(2 * j) * d[i, i] }.quo(sj)
  expected_h = rho.each_index.sum do |i|
    rho.each_index.sum do |l|
      (rho[i] * rho[l])**j * (d[i, l] - (i == l ? target : 0)).abs2
    end
  end.quo(sj)
  check(a == expected_a && h == expected_h, "式 (4) 的谱展开")
  check(purity == rho.sum { |x| x**(4 * j) }.quo(sj**2), "配分函数比")
  check(1 <= purity * sj**2 && purity * sj <= 1, "式 (4) 的两侧界")
  h0 = direct_readings(transfer, raw, period, slab, j0, target)[2]
  # 直接检查式 (7) 推导中更紧的窗口 Hilbert–Schmidt 界。
  [Rational(1, 5), Rational(1, 2), Rational(9, 10)].each do |cut|
    band = rho.each_index.select { |i| rho[i] >= cut }
    check(band.size * c * cut**(2 * j0) <= 1, "窗口秩")
    hs = lambda do |z|
      band.sum do |i|
        band.sum { |l| (d[i, l] - (i == l ? z : 0)).abs2 }
      end
    end
    check(c * cut**(2 * j) * hs.call(target) <= h, "式 (7) 的下界")
    check(h <= hs.call(target) + cut**(j - j0) * h0 / c, "式 (7) 的上界")
    check(cut**(2 * j) * hs.call(a) * purity <= v, "定理 2 的窗口控制")
  end
  measured
end

def complex_slab
  values = [Rational(1), Rational(7, 8), Rational(7, 8), Rational(1, 4)]
  d = Matrix[[2, Complex(4, 1), 0, -2], [0, Complex(0, 2), -1, 3],
             [Complex(-1, 2), 2, -1, 0], [1, 0, Complex(0, -1), 0]]
  z = Complex(Rational(4, 3), Rational(-1, 5))
  check(d != adj(d) && d * Matrix.diagonal(*values) != Matrix.diagonal(*values) * d, "非对易条件")
  [2, 3, 6].each do |j|
    first = compare(values, d, 4, 2, j, z, 2)
    scaled = compare(values.map { |x| x * 3 }, d, 4, 2, j, z, 2)
    check(first == scaled, "共同缩放")
    rho = values.map { |x| x**4 }
    mean = rho.each_index.sum { |i| rho[i] * d[i, i] }.quo(rho.sum)
    centered = compare(values, d - Matrix.identity(4) * mean, 4, 2, j, z - mean, 2)
    check(centered == [first[0] - mean, *first.drop(1)], "保留原周期减项")
  end
  puts "复数非对易插入通过。M=4，长度 2，固定起始倍数 2，三种周期、三种窗口和三种归一化安排。"
end

def three_cases(n, j)
  q = Rational(n - 1, n)
  t = n.even? ? Rational(1, 2) : Rational(1, 3)
  x = Rational(1, n)
  d = Matrix[[2, x, 3], [-2 * x, 2 + x, 0], [1, -1, 5]]
  a, _, h = compare([1, q, t], d, 1, 0, j, 2)
  weight = 1 + q**(2 * j) + t**(2 * j)
  check(weight * a == 2 + (2 + x) * q**(2 * j) + 5 * t**(2 * j), "例 1 均值")
  check(weight * h == (5 * q**j + q**(2 * j)) * x**2 + (10 + q**j) * t**j + 9 * t**(2 * j), "例 1 式 (11)")
  sign = n.even? ? 1 : -1
  half = Rational(1, 2)
  spectrum = [1, q, half, half].rotate(n.even? ? 0 : 2)
  d2 = Matrix.diagonal(1, 1, -1, -1)
  a2, v2 = compare(spectrum, d2, 1, 0, j, 0)
  extra = 2 * half**(2 * j)
  check(a2 == sign * (1 + q**(2 * j) - extra) / (1 + q**(2 * j) + extra), "例 2 均值")
  check(v2 == 1 - a2**2 && d2[spectrum.index(1), spectrum.index(1)] == sign, "例 2 方差与基态")
  mean = spectrum.each_index.sum { |i| spectrum[i] * d2[i, i] }.quo(spectrum.sum)
  check(sign - mean == sign * 2 / (2 + q), "例 2 的原周期差值")
  pair = n.even? ? [1, q] : [q, 1]
  a3, v3 = compare(pair, Matrix.diagonal(1, -1), 1, 0, j, 0)
  check(a3 == sign * (1 - q**(2 * j)) / (1 + q**(2 * j)) && v3 == 1 - a3**2, "例 3 对角")
  a4, v4 = compare(pair, Matrix[[0, 1], [1, 0]], 1, 0, j, 0)
  check(a4.zero? && v4 == 2 * q**j / (1 + q**(2 * j)), "例 3 式 (12)")
  v4
end

def diagonal_readings(rho, diag, j)
  weights = rho.map { |v| v**(2 * j) }
  total = weights.sum
  p = weights.map { |x| x.quo(total) }
  mean = p.each_index.sum { |i| p[i] * diag[i] }
  h = p.each_index.sum { |i| p[i] * diag[i]**2 }
  v = p.each_index.sum { |i| p[i] * (diag[i] - mean)**2 }
  check(v == h - mean**2, "对角方差")
  [mean, h, p.sum { |x| x**2 }, v]
end

def growing_cases(n, j)
  bath = [1] + Array.new(n**2, Rational(1, n))
  signal = [1] + Array.new(n**2, 0)
  a, h, r = diagonal_readings(bath, signal, j)
  check(bath.sum == 1 + n && a == 1.quo(1 + Rational(1, n)**(2 * j - 2)), "例 4 的基态概率")
  check(h == a && r >= Rational(1, 4), "例 4 的反射量与纯度")
  rho = [1] + Array.new(n, Rational(1, 2))
  rho[0], rho[1] = rho[1], rho[0] if n.odd?
  values = [1, -1] + Array.new(n - 1, 0)
  sign = n.even? ? 1 : -1
  a, h, r, v = diagonal_readings(rho, values, j)
  t = Rational(1, 4)**j
  check(values[rho.index(1)] == sign && a == sign * (1 - t) / (1 + n * t), "例 5 基态和均值")
  check(h == (1 + t) / (1 + n * t) && r == (1 + n * t**2) / (1 + n * t)**2, "例 5 式 (13)")
  check(v / r == ((1 + t) * (1 + n * t) - (1 - t)**2) / (1 + n * t**2), "例 5 方差与纯度之比")
  [1, Rational(1, n)].each do |factor|
    diag = Array.new(n + 1, 0)
    diag[2] = factor
    _, _, purity, variance = diagonal_readings(rho, diag, j)
    check(variance / purity == factor**2 * t * (1 + (n - 1) * t) / (1 + n * t**2), "例 5 第三个投影")
  end
end

complex_slab
meshes = [3, 4, 7, 8, 17, 20]
lengths = [1, 2, 5, 9]
data = {}
meshes.product(lengths).each do |n, j|
  data[[n, j]] = three_cases(n, j)
  growing_cases(n, j)
end
check(data.fetch([3, 9]) < Rational(1, 16) && data.fetch([20, 1]) > Rational(99, 100), "式 (12) 的两种尺度")
puts "五组模型均通过，覆盖 #{meshes.size * lengths.size} 组格距指标与周期倍数。"
puts "例 3 的非对角方差在 N=3、j=9 时为 #{data.fetch([3, 9])}，在 N=20、j=1 时为 #{data.fetch([20, 1])}。"
puts "矩阵迹、逐态求和、解析公式和窗口界的有理数核验通过。"
