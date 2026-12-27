require "matrix"

def check(ok, name)
  raise name unless ok
end

def blocks(size, lengths, k)
  # 通过逐层增添成对状态生成转移块。每一步都保留两能级的显式矩阵。
  steps = size*k
  q = 2**steps
  labels = [[Rational(1), 1, 0]]
  lengths.each do |length|
    (1..size).each do |h|
      labels += labels.map { |root, factor, bit| [root/2**h, factor*2**length, 1-bit] }
    end
  end
  flip = Matrix[[0, 1], [1, 0]]
  labels.flat_map do |root, factor, bit|
    [0, 1].map do |j|
      amplitude = Rational(factor*q**j+q-2, q-1)
      choices = [0, 1].map do |branch|
        t = root/2**(bit ^ j ^ branch)
        Matrix.diagonal(t, t/2**k)
      end
      [choices, flip*amplitude]
    end
  end
end

def reading(parts, branch, gaps)
  total = 0
  z = 0
  parts.each do |pair, op|
    t = pair[branch]
    z += (t**gaps.sum).trace
    total += gaps.reduce(Matrix.identity(2)) { |m, l| m*(t**l)*op }.trace
  end
  total.quo(z)
end

def check_blocks(size, k, lengths)
  parts = blocks(size, lengths, k)
  [0, 1].each do |branch|
    vac = parts.select { |pair, _| pair[branch][0, 0] == 1 }
    check(vac.size == 1, "唯一基态")
    pair, f = vac.first
    t = pair[branch]
    check(t*f != f*t, "不对易")
    [0, 1, size].each do |l|
      check((f*(t**l)*f)[0, 0] == Rational((1+branch)**2, 2**(k*l)), "基态配对")
    end
  end
  count = 0
  lengths.uniq.each do |length|
    patterns = (0..length).map { |l| [l, length-l] }
    patterns += [[1, 1, length-2], [1, 1, 1, length-3], [0, length/2, 0, length-length/2]] if size >= 4
    patterns.each do |gaps|
      values = [0, 1].map { |branch| reading(parts, branch, gaps) }
      check(values.uniq.size == 1, "不同的周期迹 #{gaps}")
      check(values.first == 0, "奇数阶") if gaps.size.odd?
      count += 1
    end
  end
  far = [1, 2*lengths.max]
  check(reading(parts, 0, far) < reading(parts, 1, far), "外部周期有序")
  puts "维数 #{parts.size*2}，周期步数 #{lengths}，#{count} 组矩阵迹相同。外部周期 #{far.sum} 和基态配对可区分。"
end

def factor(t, u)
  (t-u).quo(t+u-Rational(4, 3))
end

def product(values)
  values.reduce(Rational(1), :*)
end

def check_bound
  t = Matrix.diagonal(Rational(1), Rational(1, 2), Rational(1, 4))
  i = Complex(0, Rational(1, 8))
  a = Matrix[[1, i, 0], [0, Rational(1, 4), -i], [i, 0, Rational(1, 8)]]
  # 令两个六步及七步读数的差精确为零，直接比较相隔一个时间步的反射矩阵。
  shift = Matrix.diagonal(Rational(1, 8192), Rational(-3, 256), Rational(1, 4))
  b = a+shift
  c = Rational(3, 4)
  check(1.quo((t**6).trace) >= c && (t**2).trace <= 4, "热权重界")
  [a, b].each do |op|
    check(t*op != op*t, "复数算子不对易")
    (0..4).each do |gap|
      value = ((t**gap)*op.conjugate.transpose*(t**(4-gap))*op).trace.quo((t**6).trace)
      diag = 3.times.sum { |j| t[j, j]**4*op[j, j].abs2 }.quo((t**6).trace)
      check(value.imag == 0 && diag <= value.real && value.real <= 4, "式 (14) 正性")
    end
  end
  difference = lambda do |n|
    values = [a, b].map { |y| ((t**(n-1))*y).trace.quo((t**n).trace) }
    (values[0]-values[1]).real.abs
  end
  check(difference.call(6) == 0 && difference.call(7) == 0, "相同节点")
  check(difference.call(8) > 0, "有差异的节点")
  target = (a[0, 0]-b[0, 0]).abs
  [[6, 7], [6, 7, 8]].each do |points|
    nodes = points.map { |n| Rational(n, 6) }
    e = nodes.sum do |u|
      difference.call(Integer(6*u))/c**2/product((nodes-[u]).map { |v| factor(u, v).abs })
    end
    (6..42).each do |n|
      v = Rational(n, 6)
      # 两个模型都允许 C=2，K=4，向上取 H*=5，R=6，theta=1/64。
      interpolation = e+(40+e)*product(nodes.map { |u| factor(v, u).abs })
      check(difference.call(n) <= interpolation, "交叉乘积界")
      check(target <= 12*Rational(1, 2**(n-6))+interpolation, "式 (17)")
    end
  end
  puts "复数非对易例的 10 个反射迹、两个相同节点及一个不同节点通过。式 (17) 核对 74 组，基态相差 #{target}。"
end

def check_narrow
  # 对 1 至 1.01 之间的节点直接相乘，完全使用有理数。
  count = 1024
  nodes = count.times.map { |j| 1+Rational(j, 100*count) }
  v = 25
  radius = Rational(6, 3**24)+24*product(nodes.map { |u| factor(v, u).abs })
  check(radius < Rational(1, 10**10), "窄区间的精确数据上界")
  mid = nodes[count/2]
  denominator = product((nodes-[mid]).map { |u| factor(mid, u).abs })
  check(denominator < Rational(1, 10**1800), "相近节点的误差系数")
  puts "1024 个精确节点，v=25，式 (17) 的上界乘以 10^14 后向上取整为 #{(radius*10**14).ceil}。中间节点误差系数大于 10^1800。"
end

check_blocks(2, 3, [6, 12])
check_blocks(2, 2, [4, 5, 8])
check_blocks(4, 2, [8, 12])
check_bound
check_narrow
