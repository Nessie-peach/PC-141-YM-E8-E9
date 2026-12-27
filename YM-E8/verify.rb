def check(value, label)
  raise label unless value
end

def factorial(n)
  (1..n).reduce(1, :*)
end

def trace_data(weights, signal, count)
  check(weights.size == signal.size && weights.sum == 1 && weights.min > 0, "输入维数或概率")
  powers = (1..count).map { |k| weights.sum { |p| p**k } }
  marked = (1..count).map { |k| weights.each_index.sum { |i| weights[i]**k * signal[i] } }
  [powers, marked]
end

def elementary(powers)
  values = [1]
  (1..powers.size).each do |j|
    values << (1..j).sum { |k| (-1)**(k - 1) * powers[k - 1] * values[j - k] }.quo(j)
  end
  values
end

def convolution(values, marked, t)
  (0...marked.size).sum do |k|
    t**k * (0..k).sum { |j| (-1)**(k - j) * values[k - j] * marked[j] }
  end
end

def average(weights, values)
  weights.zip(values).sum { |p, y| p * y }
end

def variance(weights, values)
  m = average(weights, values)
  average(weights, values.map { |d| (d - m).abs2 })
end

# 用有限谱的子集乘积直接计算，独立核对从读数递推得到的多项式。
def subset_sum(values, k)
  values.combination(k).sum { |part| part.reduce(1, :*) }
end

def test_upper(p, t, n, label)
  check(n.odd? && n >= 3 && p[0] > (p.drop(1).max || 0), "阶数或最大概率")
  y = p.each_index.map { |i| Rational((i + 1) * (-1)**i, 3) }
  positive = p.each_index.map { |i| Rational((i + 2)**2, 4) }
  powers, marked = trace_data(p, y, n)
  values = elementary(powers)
  check((0..n).all? { |k| values[k] == subset_sum(p, k) }, "Newton 恒等式")
  check((0..n).all? { |k| values[k] * factorial(k) <= 1 }, "阶乘界")
  check((0..n).sum { |k| values[k] * (-t)**k } == 0 && 0 < t && t * p[0] <= 1, "首根区间")
  h = (1..n).sum { |k| k * values[k] * (-t)**(k - 1) }
  check(h > 0 && h == convolution(values, powers, t), "导数恒等式")
  b = values[n] * t**n
  rho = h > b ? [1, b / (h - b)].min : 1
  q = [powers[1], (1 - rho) / t].max
  kappa = (rho + b) / h
  check(q <= p[0] && 1 - t * p[0] <= rho, "基态概率界")
  weights = p.each_index.map do |i|
    rest = p.each_index.reject { |j| j == i }.map { |j| p[j] }
    product = rest.reduce(1) { |v, a| v * (1 - a * t) }
    psi = (0...n).sum { |k| subset_sum(rest, k) * (-t)**k }
    check(psi >= product && psi - product <= b, "偶数阶余项")
    check(psi <= h * kappa, "激发态贡献界") if i > 0
    p[i] * psi / h
  end
  check(weights.min >= 0 && weights.sum == 1, "权重非负且归一")
  estimate = convolution(values, marked, t) / h
  m = marked[0]
  centered = marked.zip(powers).map { |a, z| a - m * z }
  check(estimate == average(weights, y), "有符号估计")
  check(estimate - m == convolution(values, centered, t) / h, "中心化")
  error = (estimate - y[0]).abs
  check(error**2 <= kappa**2 * variance(p, y) * (1 - q) / q, "有符号误差半径")
  _, readings = trace_data(p, positive, n)
  result = convolution(values, readings, t) / h
  check(result == average(weights, positive), "非负估计")
  upper = readings[0] / q
  rem = 1 - kappa * (1 - q)
  upper = [upper, result / rem].min if rem > 0
  check(positive[0].between?([0, result - kappa * readings[0]].max, upper), "非负观测区间")
  check((result - positive[0]).abs <= kappa * readings[0] / q, "非负误差界")
  if p.size <= n
    check(weights[0] == 1 && error == 0 && result == positive[0], "有限秩精确恢复")
  else
    check(error > 0 && weights[0] < 1 && result != positive[0], "非零误差例")
  end
  puts "#{label}，L = #{n}，首根 #{t}，激发态总权重 #{1 - weights[0]}，有符号绝对误差 #{error}。"
end

def test_lower(n)
  a = Rational(2, 3)
  h = (1 - a) / ((n + 1) * (n + 2))
  small = (1 - a) / (2 * (n + 2))
  nodes = (1..(n + 1)).map { |j| h * j }
  amplitudes = [1] + nodes.map do |x|
    -nodes.reject { |y| y == x }.reduce(1) { |u, y| u * (a - y) / (x - y) }
  end
  levels = [a] + nodes
  eta = factorial(n) * (h / (2 * a))**n
  check(amplitudes.map(&:abs).max * eta <= 1, "信号范围")
  check((0..n).all? { |k| average(amplitudes, levels.map { |p| p**k }) == 0 }, "插值恒等式")
  # 两个模型使用完全相同的观测矩阵，交换每对概率。
  signal = amplitudes.flat_map { |v| [1 + eta * v, 1 - eta * v] }
  plus = levels.flat_map { |p| [p, small] }
  minus = levels.flat_map { |p| [small, p] }
  check(plus.sort == minus.sort && plus.sort[-2] <= a / 2, "等谱与分离")
  check(signal.min >= 0 && signal.max <= 2, "同一非负观测量")
  first = trace_data(plus, signal, n + 1)
  second = trace_data(minus, signal, n + 1)
  check(first[0] == second[0] && first[1].take(n) == second[1].take(n), "已给的全部周期读数")
  check(first[1][0] == 1 && first[1][n] != second[1][n], "下一周期区分")
  check(variance(plus, signal) == variance(minus, signal) && variance(plus, signal) <= 1, "相同反射二阶矩")
  ground_gap = signal[plus.index(a)] - signal[minus.index(a)]
  check(ground_gap == 2 * eta && ground_gap > 0, "基态读数之差")
  puts "下界通过，L = #{n}，维数 #{plus.size}，基态读数之差 #{ground_gap}，第 #{n + 1} 个周期可区分。"
end

puts "YM-E8 有理数核验。L 是可用的连续整周期个数。"
test_upper([Rational(1, 1)], Rational(1, 1), 3, "单能级")
test_upper([Rational(2, 3), Rational(1, 3)], Rational(3, 2), 3, "两能级")
test_upper([Rational(1, 2), Rational(1, 4), Rational(1, 4)], Rational(2, 1), 3, "激发态简并")
[3, 5, 7, 9].each do |n|
  factors = (1..n).map { |j| n + j }
  product = factors.reduce(1, :*)
  scaled = [Rational(product, 1 + product)] + factors.map { |j| Rational(1, 1 + j) }
  t = scaled.sum
  test_upper(scaled.map { |x| x / t }, t, n, "秩为 L+1")
end
[1, 2, 3, 4, 5, 7, 9].each { |n| test_lower(n) }
puts "全部通过。"
