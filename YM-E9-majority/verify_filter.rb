require "matrix"

def check(ok, label)
  raise label unless ok
end

def projection(vector)
  v = Matrix.column_vector(vector)
  v * v.transpose * Rational(1, vector.sum { |x| x*x })
end

def coefficients(ratios)
  # 直接解矩阵方程，再在额外一点核对乘积公式。
  b = ratios.size
  rows = Matrix.build(b) { |i, j| ratios[i]**(j + 1) }
  rhs = Vector.elements(ratios.map { |x| x == 1 ? 1 : 0 })
  coeffs = rows.inverse * rhs
  check(rows * coeffs == rhs, "滤除非零能量差")
  probe = Rational(3, 5)
  direct = ratios.reject { |x| x == 1 }.reduce(probe) { |v, x| v * (probe - x) / (1 - x) }
  check(b.times.sum { |i| coeffs[i] * probe**(i+1) } == direct, "多项式在额外位置的取值")
  coeffs
end

def check_compression(values, order)
  dimension = values.size
  ratios = values.product(values).map { |x, y| x.quo(y) }.uniq.sort
  coeffs = coefficients(ratios)
  width = ratios.size
  period = 1 + (order - 1) * width
  u = (1..dimension).to_a
  norm2 = u.sum { |x| x*x }
  change = Matrix.identity(dimension) - projection(u.reverse) * 2
  transfer = change * Matrix.diagonal(*values) * change.transpose
  mark = change * (Matrix.identity(dimension) * Rational(1, 4) + projection(u) * Rational(1, 2)) * change.transpose
  check(mark * transfer != transfer * mark, "插入与传播对易")
  z = (transfer**period).trace
  check(z == values.sum { |x| x**period } && z < 2, "归一化及基态权重")
  blocks = values.each_index.group_by { |i| values[i] }
  check(blocks.size < dimension && blocks.fetch(1).size == 1, "激发态应有简并且基态唯一")
  steps = (1..period).map { |n| transfer**n * mark }
  count = 0
  1.upto(order) do |l|
    # 每个简并块内，秩一项只有一个非零特征值。
    expected = blocks.sum do |e, indices|
      shift = Rational(indices.sum { |i| u[i]**2 }, 2 * norm2)
      e**period * ((Rational(1, 4) + shift)**l + (indices.size - 1) * Rational(1, 4)**l)
    end.quo(z)
    measured = (1..width).to_a.repeated_permutation(l-1).sum do |gaps|
      last = period - gaps.sum
      check(last.positive?, "原周期必须保留正时间间隔")
      matrix = gaps.reduce(steps.fetch(last-1)) { |m, t| m * steps.fetch(t-1) }
      weight = gaps.reduce(1) { |p, t| p * coeffs[t-1] }
      count += 1
      weight * matrix.trace.quo(z)
    end
    check(measured.is_a?(Rational) && measured == expected, "压缩矩式 (6)，阶数 #{l}")
    if l == 2
      diagonal_only = values.each_index.sum do |i|
        values[i]**period * (Rational(1, 4) + Rational(u[i]**2, 2 * norm2))**2
      end.quo(z)
      check(measured > diagonal_only, "简并空间内的非对角项必须有贡献")
    end
  end
  puts "M=#{period}，维数 #{dimension}，特征值比 #{width} 种，最高 #{order} 阶。#{count} 个周期迹给出的压缩矩与各块谱一致。"
end

def check_six_levels
  counts = [8192, 512, 191, 2711, 491, 191]
  p = counts.map { |x| Rational(x, 12288) }
  q = p.each_slice(2).flat_map(&:reverse)
  mark = [9, 7, 12, 4, 16, 0].map { |x| Rational(x, 16) }
  a = Matrix.diagonal(*mark)
  plus, minus = [p, q].map { |weights| Matrix.diagonal(*weights) }
  check(plus.trace == 1 && minus.trace == 1 && p.max == Rational(2, 3), "六能级概率")
  check(mark[p.index(p.max)] - mark[q.index(q.max)] == Rational(1, 8), "基态值相差 1/8")
  1.upto(5) do |l|
    difference = ((plus - minus) * a**l).trace
    expected = l <= 4 ? 0 : Rational(4725, 4194304)
    check(difference == expected, "六能级例第 #{l} 次周期差")
  end
  puts "六能级插入至四阶完全相同，第五阶相差 4725/4194304，基态相差 1/8。"

  # 额外两能级因子的时间传播不与插入对易。原六能级传播可在各自子空间内合并。
  period = 8
  aux = Matrix.diagonal(1, Rational(1, 2))
  flip_projector = projection([1, 1])
  noise = Rational(1, 4)
  normalizer = (aux**period).trace
  check(p.max / normalizer > Rational(3, 5), "附加因子后的基态权重")
  marks = mark.map { |x| (Matrix.identity(2) * x + flip_projector * noise) * (1 / (1 + noise)) }
  check(marks.all? { |m| m * aux != aux * m }, "附加因子须为非对易")
  count = 0
  1.upto(5) do |l|
    (1...period).to_a.combination(l-1) do |cuts|
      gaps = ([0] + cuts + [period]).each_cons(2).map { |x, y| y - x }
      values = marks.map do |m|
        gaps.reduce(Matrix.identity(2)) { |v, n| v * aux**n * m }.trace.quo(normalizer)
      end
      diff = values.each_index.sum { |i| (p[i] - q[i]) * values[i] }
      expected = l <= 4 ? 0 : Rational(4725, 4194304) / (1 + noise)**l
      check(diff == expected, "非对易等谱构造，切口 #{cuts}")
      count += 1
    end
  end
  delta = marks[p.index(p.max)][0, 0] - marks[q.index(q.max)][0, 0]
  check(delta == Rational(1, 10), "附加因子后的基态差")
  puts "十二能级非对易例的 #{count} 种切口均通过，基态概率 #{p.max / normalizer}，基态相差 #{delta}。"
end

check_six_levels
check_compression([1, Rational(1, 2), Rational(1, 2)], 5)
check_compression([1, Rational(1, 2), Rational(1, 2), Rational(1, 4)], 4)
