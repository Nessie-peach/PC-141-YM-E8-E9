require "matrix"

def ensure_true(expr, label)
  raise label unless expr
end

def power_trace(a)
  a.row_count.times.sum { |i| a[i, i] }
end

def path_sum(matrices, eigenvalues, gaps)
  dimension = eigenvalues.size
  indices = (0...dimension).to_a
  indices.repeated_permutation(matrices.size).sum do |path|
    path.each_index.reduce(1) do |acc, k|
      source = path[k]
      destination = path[(k + 1) % path.size]
      acc * matrices[k][source, destination] * eigenvalues[destination]**gaps[k]
    end
  end
end

def reflected_example(values, slab, gap, remainder, raw, exact_agreement: false)
  transfer = Matrix.diagonal(*values)
  shift = Matrix.diagonal(1, 1, -1)
  copies = [raw, shift * raw * shift]
  count = copies.size
  period = 4 * (slab + gap) + remainder
  z = values.sum { |l| l**period }
  p = values.map { |l| l**period / z }
  mean = power_trace(transfer**(period - slab) * raw) / z
  centered = copies.map { |a| a - transfer**slab * mean }
  b = centered.reduce(:+) / count
  ensure_true(b != b.transpose && b * transfer != transfer * b, "测试必须保留非对易性")
  delta = raw[0, 0] / values[0]**slab - mean
  ensure_true(delta.zero? == exact_agreement, "基态与周期读数的关系不符合指定模型")
  factor = transfer**(gap / 2) * b * transfer**(gap / 2)
  q_matrix = factor.transpose * factor
  c4 = power_trace(transfer**remainder * q_matrix**2) / z
  diagonal = p.each_index.sum { |i| p[i] * (b[i, i] / values[i]**slab)**4 }
  ratio = p.sum { |v| v**3 } / p.sum { |v| v**2 }
  lower = p.first + p.first**4 / (1 - p.first)**3
  ensure_true(c4 >= diagonal && diagonal >= lower * delta**4, "四阶对角界")
  ensure_true(p.first >= ratio && ratio > 0, "配分函数比")
  # 独立枚举每个切口的能级路径，逐项对照矩阵乘法。
  moments = {}
  slots = [0, 1, 2, 3]
  [1, 2, 4].each do |size|
    slots.combination(size).each do |active|
      [0, 1].repeated_permutation(size).each do |xs|
        assignment = active.zip(xs).to_h
        operators = slots.map do |index|
          next transfer**slab unless assignment.key?(index)
          m = centered[assignment[index]]
          index.even? ? m.transpose : m
        end
        value = path_sum(operators, values, [gap, gap, gap, gap + remainder]) / z
        ensure_true(value == 0, "单点未中心化") if size == 1
        moments[[active, xs]] = value
      end
    end
  end
  pairings = [[[0, 1], [2, 3]], [[0, 2], [1, 3]], [[0, 3], [1, 2]]]
  pair_norms = slots.combination(2).map do |pair|
    [0, 1].map { |x| [0, 1].sum { |y| moments.fetch([pair, [x, y]]).abs } }.max
  end
  sum_full = 0
  sum_disconnected = 0
  sum_connected = 0
  fourth_norms = [0, 0]
  [0, 1].repeated_permutation(4).each do |xs|
    full = moments.fetch([slots, xs])
    split = pairings.sum do |parts|
      parts.reduce(1) { |v, pair| v * moments.fetch([pair, pair.map { |i| xs[i] }]) }
    end
    connected = full - split
    sum_full += full
    sum_disconnected += split
    sum_connected += connected
    fourth_norms[xs.first] += connected.abs
  end
  ensure_true(c4 == sum_full.quo(count**4), "矩阵与路径和不同")
  ensure_true(sum_full == sum_disconnected + sum_connected, "四阶连通分解")
  upper = 3 * pair_norms.max**2 / count**2 + fourth_norms.max / count**3
  ensure_true(upper >= c4 && upper >= ratio * delta**4, "空间求和上界")
  ensure_true(c4 > 0, "四阶反射读数须为正")
  puts "M=#{period}，空余步数 #{remainder}，基态差 #{delta}，四阶矩 #{c4}。路径求和与转移矩阵相同。"
  [delta, c4, upper]
end

def equality_case
  # 两个激发态的对角读数相同，四阶中心界可取等。
  p = [Rational(2, 3), Rational(1, 4), Rational(1, 12)]
  signal = [1, -2, -2]
  ensure_true(p.zip(signal).sum { |w, v| w * v } == 0, "等号例中心化")
  fourth = p.zip(signal).sum { |w, v| w * v**4 }
  ensure_true(fourth == p[0] + p[0]**4 / (1 - p[0])**3, "等号例")
  puts "三能级等号例，四阶矩 #{fourth}。"
end

base = reflected_example([Rational(1), Rational(3, 4), Rational(1, 2)], 1, 2, 1,
                         Matrix[[1, 2, 3], [-1, 1, 1], [2, -2, -1]])
scaled = reflected_example([Rational(2), Rational(3, 2), Rational(1)], 1, 2, 1,
                           Matrix[[1, 2, 3], [-1, 1, 1], [2, -2, -1]] * 2)
ensure_true(base == scaled, "共同归一化")
reflected_example([Rational(1), Rational(2, 3), Rational(2, 3)], 0, 2, 0,
                  Matrix[[1, 1, 0], [-2, 0, 1], [1, 3, 2]], exact_agreement: true)
reflected_example([Rational(1), Rational(2, 3), Rational(2, 3)], 0, 2, 0,
                  Matrix[[1, 1, 0], [-2, 0, 1], [1, 3, 3]])
equality_case
puts "矩阵核验通过。"
