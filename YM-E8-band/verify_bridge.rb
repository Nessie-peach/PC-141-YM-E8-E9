require "matrix"

def check(ok, label)
  raise label unless ok
end

def adj(a)
  a.conjugate.transpose
end

def real_number(x)
  check(x.imag.zero? && !x.real.is_a?(Float), "应得到实有理数")
  x.real
end

def upper_bound(operator, r, value)
  # 最大奇异值的 2r 次幂由正半定性检验，逐一核对全部主子式。
  test = Matrix.identity(operator.row_count) * value - (adj(operator) * operator)**r
  check(test == adj(test), "矩阵须为 Hermitian 矩阵")
  indices = (0...test.row_count).to_a
  1.upto(indices.size) do |length|
    indices.combination(length) do |selection|
      sub = Matrix.build(length) { |i, j| test[selection[i], selection[j]] }
      check(real_number(sub.determinant) >= 0, "谱范数的幂超过给定界")
    end
  end
end

def test_geometry(r, slab, gap, rest)
  h = slab + gap
  period = 2 * r * h + rest
  values = [Rational(1), Rational(3, 4), Rational(2, 3), Rational(1, 2)]
  s = Matrix.diagonal(*values)
  rho = values.map { |x| x**period }
  normalizer = rho.sum
  p = 1.quo(normalizer)
  ratio = rho.sum { |x| x**3 }.quo(normalizer * rho.sum { |x| x**2 })
  raw = Matrix[[1, 3, 1, Complex(0, 1)], [-1, -2, Complex(1, 2), 0],
               [Complex(-1, 1), 2, 3, -2], [0, 1, 1, 2]]
  mean = (s**period * raw).trace.quo(normalizer)
  centered = raw - Matrix.identity(4) * mean
  shift = Matrix.diagonal(1, 1, -1, -1)
  copies = [centered, shift * centered * shift]
  make_slab = lambda { |d| s**(slab / 2) * d * s**(slab / 2) }
  pair = lambda do |x, y|
    real_number((s**(period - h - slab) * adj(x) * s**(h - slab) * y).trace).quo(normalizer)
  end
  norms = copies.map do |x|
    copies.sum { |y| pair.call(make_slab.call(x), make_slab.call(y)).abs }
  end
  projections = [Matrix.diagonal(1, 1, 0, 0), Matrix.diagonal(0, 0, 1, 1)]
  [1, -1].each do |phase|
    d = (copies[0] + copies[1] * phase) * Rational(1, 2)
    b = make_slab.call(d)
    check(s * d != d * s && d != adj(d), "所用模型须保留非对易性")
    check((s**(period - slab) * b).trace == 0, "原周期中心化")
    check(d[0, 0] == (phase == 1 ? raw[0, 0] - mean : 0), "平移与基态")
    f = pair.call(b, b)
    expanded = values.each_index.sum do |i|
      values.each_index.sum do |l|
        values[i]**h * values[l]**(period - h) * d[i, l].abs2
      end
    end
    check(f == p * expanded && 2 * f <= norms.max, "式 (33) 同周期两点")
    [1, 2, 4].each do |j|
      sj = (s**(2 * j * period)).trace
      free = s**(j * period - slab)
      long = real_number((free * adj(b) * free * b).trace).quo(sj)
      check(long * p * sj <= f && 2 * ratio * long <= norms.max, "式 (33) 长周期")
    end
    y = s**(gap / 2) * b * s**(gap / 2)
    trace = real_number((s**rest * (adj(y) * y)**r).trace)
    alternating = s**rest * (s**gap * adj(b) * s**gap * b)**r
    check(trace == alternating.trace, "式 (36) 的周期长度和空白段")
    x = s**((period - slab) / 2) * b * s**((period - slab) / 2)
    upper_bound(x, r, trace)
    rho.drop(1).each do |cut|
      near = Matrix.diagonal(*rho.map { |x0| x0 >= cut ? 1 : 0 })
      upper_bound(near * d * near, r, trace / cut)
      projections.each_with_index do |left, index|
        right = projections[phase == 1 ? index : 1 - index]
        block = near * left * centered * right * near
        check(block == near * left * d * right * near, "式 (38) 平移相位")
        upper_bound(block, r, trace / cut)
      end
    end
  end
  puts "r=#{r}，插入长度 #{slab}，间隔 #{gap}，额外空白 #{rest}，M=#{period}。两种相位均通过。"
end

def flip_case
  flip = Matrix[[0, 1], [1, 0]]
  shift = Matrix.diagonal(1, -1)
  mean = (flip + shift * flip * shift) * Rational(1, 2)
  other = (flip - shift * flip * shift) * Rational(1, 2)
  check(mean.zero? && other == flip && mean[0, 0] == flip[0, 0], "交换矩阵的两个相位")
  check(adj(flip) * flip == Matrix.identity(2), "未平均时算子范数为一")
  puts "两个平移的平均为零，基态读数不变，另一相位恢复交换矩阵。"
end

[[1, 0, 2, 2], [2, 2, 2, 0], [2, 2, 2, 4], [3, 0, 2, 2]].each do |args|
  test_geometry(*args)
end
flip_case
puts "式 (33)、(36) 和动量投影核验通过，覆盖三种谱窗口、三种长周期倍数。"
