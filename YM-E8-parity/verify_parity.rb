require "matrix"

def check(ok, name)
  raise name unless ok
end

def projector(vector)
  column = Matrix.column_vector(vector)
  (column * column.transpose) * 1.quo(vector.sum { |x| x**2 })
end

def projectors(side, branch)
  # 直接在观测量的固定基底中构造投影，归一化之前的向量分量均为有理数。
  x = Rational(1, 2**(side / 2))
  vectors = case branch
            when 1 then [[x, 0, 1], [0, 1, 0], [1, 0, -x]]
            when -1 then [[0, x, 1], [1, 0, 0], [0, 1, -x]]
            when 0 then [[0, 0, 1], [1, 1, 0], [1, -1, 0]]
            else raise "未知分支"
            end
  family = vectors.map { |v| projector(v) }
  check(family.reduce(:+) == Matrix.identity(3), "三个投影之和")
  family.product(family).each do |p, q|
    check(p * q == (p == q ? p : Matrix.zero(3)), "投影正交")
  end
  family
end

def propagate(family, time)
  family[0] + family[1] * Rational(1, 2**time) + family[2] * Rational(1, 4**time)
end

def direct(family, observable, gaps)
  cycle = gaps.reduce(Matrix.identity(3)) do |matrix, time|
    matrix * propagate(family, time) * observable
  end
  result = cycle.trace.quo(propagate(family, gaps.sum).trace)
  check(result.is_a?(Rational), "周期读数须为有理数")
  result
end

def compare_word(families, observable, side, intervals)
  rho = Rational(1, 2**side)
  a = rho / (1 + rho)
  product = intervals.reduce(1) { |v, u| v * (a + (1 - a) * Rational(1, 4**u)) }
  expected = (product + (-1)**intervals.size * rho) / (1 + rho + rho**2)
  pair = families.map { |p| direct(p, observable, intervals) }
  check(pair == [expected, (-1)**intervals.size * expected], "式 (3) 的独立迹计算")
  check(pair[0] == pair[1], "偶数阶应相同") if intervals.size.even?
  pair
end

def check_weights(side, family, threshold)
  single = [1, 2, 3].map { |j| propagate(family, side * j).trace }
  ratio = single[2].quo(single[1] * single[0])
  ground = 1.quo(single[0])
  check(ratio < ground && ground < 1, "单点权重")
  volume = side**3
  check(ratio.numerator**volume * threshold.denominator > ratio.denominator**volume * threshold.numerator,
        "全体积配分函数比下界")
end

def check_two_levels(side)
  rho = Rational(1, 2**side)
  y = Matrix[[1, 2], [2, -4]]
  [[3, 4], [5, -12]].each do |v|
    p = projector(v)
    transfer = p + (Matrix.identity(2) - p) * rho
    m = (transfer * y).trace.quo(transfer.trace)
    check((p * y).trace == ((1 + rho) * m - rho * y.trace) / (1 - rho), "两能级恒等式")
  end
end

def check_side(side, threshold)
  observable = Matrix.diagonal(1, -1, 0)
  families = [1, -1].map { |branch| projectors(side, branch) }
  rho = Rational(1, 2**side)
  a = rho / (1 + rho)
  check(compare_word(families, observable, side, [side]) == [0, 0], "原周期均值")
  check(families.map { |p| (p.first * observable).trace } == [a, -a], "基态符号")
  (1...side).each { |u| compare_word(families, observable, side, [u, side - u]) }
  compare_word(families, observable, side, [1, 1, 2, side - 4])
  compare_word(families, observable, side, Array.new(6, side / 6))
  triple = compare_word(families, observable, side, Array.new(3, side / 3))
  check(triple.first < 0 && triple.last > 0, "三点区分")
  [1, 2, 4].each do |j|
    t = rho**(2 * j)
    expected = (rho - t) * (1 - t) / ((1 + rho) * (1 + t + t**2))
    values = families.map { |p| direct(p, observable, [2 * j * side]) }
    check(values == [expected, -expected] && expected > 0, "长周期均值")
    variances = families.map do |p|
      direct(p, observable, [j * side, j * side]) - direct(p, observable, [2 * j * side])**2
    end
    check(variances.uniq.size == 1 && variances.first > 0, "反射方差")
  end
  third = projectors(side, 0)
  check((third.first * observable).trace == 0 && direct(third, observable, [side]) == 0, "绝对值反例")
  check(propagate(third, side).trace == propagate(families[0], side).trace, "三种取向等谱的配分函数")
  check_weights(side, families.first, threshold)
  check_two_levels(side)
  puts "R=#{side}，V=#{side**3}，Q>#{threshold}。基态读数为 ±#{a}，正分支的等间隔三点读数为 #{triple.first}。"
end

[[6, Rational(3, 100)], [12, Rational(65, 100)], [18, Rational(97, 100)], [24, Rational(999, 1000)]].each do |args|
  check_side(*args)
end
puts "四种体积的原周期均值为零。56 种两点间隔与所选四阶、六阶读数相同，三阶均可区分。"
puts "长周期、方差、绝对误差例和两能级恒等式的有理数核验均通过。"
