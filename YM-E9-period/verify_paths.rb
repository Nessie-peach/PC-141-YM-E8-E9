require "matrix"

def check(ok, message)
  raise message unless ok
end

def setup(size, branch)
  # 用相邻系数比产生每个能级的权重，保留两能级翻转因子。
  ratio = Rational(1)
  weights = []
  amplitudes = []
  (0..size).each do |n|
    ratio *= (1 - Rational(1, 8**(size-n+1))) / (8**n-1) if n > 0
    [0, 1].each do |j|
      weights << ((n+j+branch).even? ? 9 : 1) * ratio / 9
      amplitudes << Rational(8**(n+j)+6, 7)
    end
  end
  dim = 2 * weights.size
  boundary = Matrix.diagonal(*weights.flat_map { |w| [w, w] })
  flip = Matrix.build(dim) do |i, j|
    j == (i ^ 1) ? amplitudes[i / 2] : 0
  end
  check(flip == flip.transpose && boundary * flip == flip * boundary, "对角传播部分须对易")
  [boundary, flip]
end

def propagation(dim, time)
  Matrix.diagonal(*Array.new(dim/2) { [1, Rational(1, 8**time)] }.flatten)
end

def cyclic(model, periods, gaps)
  # 第一因子与插入对易，全周期的该因子可准确合并到同一切口。
  boundary, flip = model
  dim = flip.row_count
  z = (boundary**periods * propagation(dim, gaps.sum)).trace
  value = gaps.reduce(boundary**periods) do |m, time|
    m * propagation(dim, time) * flip
  end.trace.quo(z)
  check(value.is_a?(Rational), "应为精确读数")
  value
end

def ground(model, branch)
  boundary, flip = model
  dim = flip.row_count
  time = propagation(dim, 1)
  check(time * flip != flip * time, "插入须和总传播不对易")
  at_period = boundary * time**8
  top = dim.times.select { |i| at_period[i, i] == 1 }
  check(top.size == 1 && 1.quo(at_period.trace) > Rational(2, 3), "唯一基态和权重")
  check(top.first == 2*branch, "分支选择")
  vacuum = Matrix.identity(dim).column(top.first)
  column = flip * vacuum
  check(vacuum.inner_product(column).zero?, "基态正交")
  [0, 1, 2, 4].each do |t|
    # 此列只在第一因子的最高权重子空间，任意时长的该因子都等于一。
    check(boundary * column == column, "激发列的第一因子")
    check(column.inner_product(propagation(dim, t) * column) == Rational((1+branch)**2, 8**t), "Gram 与时间配对")
  end
end

[2, 4, 6].each do |size|
  models = [0, 1].map { |b| setup(size, b) }
  models.each_with_index { |model, b| ground(model, b) }
  patterns = [[8], [1, 7], [4, 4], [1, 2, 5], [1, 1, 1, 5], [1, 3, 1, 3],
              [2, 2, 2, 2], [1, 1, 1, 1, 4], [1, 1, 1, 1, 1, 3]]
  readings = {}
  patterns.each do |gaps|
    list = models.map { |m| cyclic(m, 1, gaps) }
    if gaps.size.odd?
      check(list == [0, 0], "奇数阶须为零")
    elsif gaps.size <= size
      check(list.uniq.size == 1, "应有共同的矩阵迹")
    else
      check(list.uniq.size == 2, "超出阶数后可区分")
    end
    readings[gaps] = list
  end
  check(readings.fetch([1, 1, 1, 5]) == readings.fetch([1, 3, 1, 3]), "两对间距的影响")
  paired = models.map { |m| cyclic(m, 2, [1, 15]) }
  check((paired.first-paired.last).abs >= Rational(80*48*51, 8*82*49**2), "两倍周期下界")
  puts "N=#{size}，全矩阵维数 #{models.first[0].row_count}，原周期的九种安排、两倍周期的两点读数和基态配对通过。"
end
puts "Gram 值分别为 1、4。时间为 1 时配对分别为 1/8、1/2。"
