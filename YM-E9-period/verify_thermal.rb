require "matrix"

def check(ok, label)
  raise label unless ok
end

def compare(size, extra, short)
  # 独立求解节点处的线性方程。每个有限例只保留所需的单根。
  degree = extra+1
  grid = (0..extra).map { |j| Rational(1, 2**(short+j)) }
  evaluation = Matrix.build(degree) { |r, c| grid[r]**c }
  coeff = (evaluation.inverse * Vector.elements(grid.map { |u| -u**degree })).to_a + [1]
  check(coeff[0].abs == grid.reduce(:*), "常数项")
  scale = Rational(2, 2**((size-short)*degree))
  weights = []
  squares = []
  counts = []
  coeff.each_with_index do |a, n|
    y = scale*a*2**((size-short)*n)
    number = n == 0 ? 1 : y.abs.ceil
    check(number.positive? && y.abs <= number, "正重数和振幅")
    counts << number
    number.times do
      weights << Rational(1, 2**n) << Rational(1, 2**(n+1))
      squares << (1+y.quo(number))/16 << (1-y.quo(number))/16
    end
  end
  check(counts.last > 1 && squares.min >= 0 && squares.max <= Rational(1, 8), "简并与插入范数")
  flip = Matrix[[0, 1], [1, 0]]
  spin = Matrix.diagonal(1, Rational(1, 2))
  gap = size/4
  # 振幅对角矩阵与第一因子的传播对易，两个平方根正好相乘。
  systems = [weights, weights.each_slice(2).flat_map(&:reverse)].map do |w|
    t = Matrix.diagonal(*w.flat_map { |x| [x, x/2] })
    spin_y = flip*(spin**gap)*flip
    y = Matrix.build(t.row_count) do |i, j|
      i/2 == j/2 ? squares[i/2]*(w[i/2]**gap)*spin_y[i%2, j%2] : 0
    end
    z = (t**size).trace
    top = t.row_count.times.select { |i| t[i, i] == 1 }
    check(top.size == 1 && 1.quo(z) > Rational(3, 4), "简单基态和权重")
    check((t**(size-short)).trace < Rational(4, 3), "较短周期")
    a = (size-2*gap)/2
    b = size-2*gap-a
    reflection = ((t**a)*y.transpose*(t**b)*y).trace.quo(z)
    check(reflection.positive? && reflection <= 1, "式 (29) 反射量")
    values = (size..size+extra+2).map { |h| ((t**(h-gap))*y).trace.quo((t**h).trace) }
    [top.first, y[top.first, top.first], values, t.row_count.times.map { |i| t[i, i] }.sort]
  end
  left, right = systems
  check(left[3] == right[3] && left[0] != right[0], "等谱和基态位置")
  diff = left[1]-right[1]
  check(diff == 2*scale*coeff[0]/(16*2**gap) && diff != 0, "基态差")
  (0..extra+2).each do |j|
    delta = left[2][j]-right[2][j]
    check(delta.zero? == (j <= extra), "周期长度 #{size+j} 的迹")
    u = Rational(1, 2**(size+j))
    f = coeff.each_with_index.sum { |a, n| a*Rational(1, 2**((short+j)*n)) }
    norm = counts.each_with_index.sum { |m, n| m*u**n }
    expected = scale*f*(1-u)/(8*(1+u)*norm)*(Rational(1, 2**gap)+u*2**gap)/(1+u)
    check(expected == delta, "式 (34) 和矩阵迹")
  end
  puts "M=#{size}，L=#{extra}，缩短 #{short} 步，维数 #{left[3].size}，基态差的绝对值 #{diff.abs}。"
end

compare(4, 2, 0)
compare(5, 3, 0)
compare(6, 2, 1)
compare(8, 4, 2)
puts "四对全矩阵通过。指定窗口内所有读数一致，窗口后连续两个读数不同。"
