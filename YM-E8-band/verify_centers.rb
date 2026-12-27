require "matrix"

def check(ok, name)
  raise name unless ok
end

def references(radius)
  [Complex(-radius, -radius), Complex(3 * radius, -radius), Complex(-radius, 3 * radius)]
end

def infer(radius, squared)
  x = (8 * radius**2 + squared[0] - squared[1]).quo(8 * radius)
  y = (8 * radius**2 + squared[0] - squared[2]).quo(8 * radius)
  center = Complex(x, y)
  points = references(radius)
  margins = squared.each_index.map { |i| squared[i] - (center - points[i]).abs2 }
  check(margins.uniq.size == 1 && margins.first >= 0, "三个参考值的余量")
  check(x.abs <= radius && y.abs <= radius, "中心须在规定正方形内")
  [center, margins.first]
end

def weighted_bound(radius, squared, target)
  b = (target.real + radius).quo(4 * radius)
  c = (target.imag + radius).quo(4 * radius)
  a = 1 - b - c
  check([a, b, c].min >= 0, "三角形中的重心坐标")
  [a, b, c].zip(references(radius), squared).sum do |weight, ref, q|
    weight * (q - (target - ref).abs2)
  end
end

def diagonal_cases
  radius = 3
  points = references(radius)
  axis = (-radius..radius).to_a
  grid = axis.product(axis).map { |x, y| Complex(x, y) }.select { |v| v.abs2 <= radius**2 }
  count = 0
  grid.repeated_combination(2) do |values|
    squared = points.map { |w| values.map { |v| (v - w).abs2 }.max }
    z, margin = infer(radius, squared)
    check(margin.zero? == (values.first == values.last), "共同值的充要条件")
    check(margin >= values.map { |v| (v - z).abs2 }.max, "式 (30) 误差半径")
    [z, 0, Complex(1, -2), *points].each do |target|
      upper = weighted_bound(radius, squared, target)
      check(upper == margin + (z - target).abs2, "式 (31) 的恒等式")
      check(values.all? { |v| (v - target).abs2 <= upper }, "式 (31) 的上界")
    end
    count += 1
  end
  puts "#{grid.size} 个复数点组成的 #{count} 组二能级窗口全部通过。"
  axis.repeated_combination(2) do |x, y|
    left = y + radius
    right = radius - x
    middle = (left**2 - right**2).quo(4 * radius)
    check((left + right == 2 * radius) == (x == y), "两个参考值的等号条件")
    check([(x - middle)**2, (y - middle)**2].max <= left**2 - (middle + radius)**2, "两个参考值的界")
  end
  puts "两个实数参考值的 28 组窗口全部通过。"
end

def psd_gap(matrix, square_bound)
  gap = Matrix.identity(2) * square_bound - matrix.conjugate.transpose * matrix
  check(gap == gap.conjugate.transpose, "须为 Hermitian 矩阵")
  determinant = gap.determinant
  check(determinant.imag.zero? && !determinant.real.is_a?(Float), "行列式须为实有理数")
  check([gap[0, 0].real, gap[1, 1].real, determinant.real].min >= 0, "二阶主子式")
  determinant.real
end

def nonnormal_case
  a = Complex(-1, -1)
  raw = Matrix[[a, 6], [0, a]]
  radius = 7
  check(psd_gap(raw, radius**2) > 0, "先验尺度")
  squared = [12, 26, 26].map { |x| x**2 }
  references(radius).zip(squared).each do |w, g2|
    check(psd_gap(raw - Matrix.identity(2) * w, g2).zero?, "精确算子范数")
  end
  z, margin = infer(radius, squared)
  check(z == Complex(Rational(-5, 2), Rational(-5, 2)) && margin == Rational(207, 2), "非正规例的解析读数")
  check(psd_gap(raw - Matrix.identity(2) * z, margin) > 0, "非正规例的严格上界")
  puts "非正规例的三个范数为 12、26、26，中心为 #{z}，半径平方为 #{margin}。"
end

def reflected_trace(weights, values, w, j, n)
  numerator = weights.zip(values).sum { |p, v| p**(2 * j * n) * (v - w).abs2**n }
  numerator.quo(weights.sum { |p| p**(2 * j * n) })
end

def reflection_cases
  unit = Complex(0, 1)
  same = [unit, unit]
  split = [unit, -unit]
  count = 0
  [3, 8, 21].product([1, 3, 6], [1, 2, 5]).each do |mesh, j, n|
    rho = [1, Rational(mesh - 1, mesh)]
    [-3, 3].each do |w|
      a = reflected_trace(rho, same, w, j, n)
      b = reflected_trace(rho, split, w, j, n)
      check(a == b && b == (1 + w**2)**n, "实轴上两种插入应不可区分")
      count += 1
    end
    check(reflected_trace(rho, same, unit, j, n) == 0, "标量模型")
    check(reflected_trace(rho, split, unit, j, n) > 0, "第三个参考值应区分两种模型")
    # 由两个传播权重的最大值得到有限阶的基态控制。
    points = references(3)
    upper2 = points.map do |w|
      rho.zip(split).map { |p, v| p**(2 * j) * (v - w).abs2 }.max
    end
    [0, unit, -unit, Complex(1, 1)].each do |target|
      check((unit - target).abs2 <= weighted_bound(3, upper2, target), "式 (32) 单个基态")
    end
  end
  puts "#{count} 组实轴反射读数相同，另一个复数参考值在全部 27 组中均能区分。"
end

diagonal_cases
nonnormal_case
reflection_cases
