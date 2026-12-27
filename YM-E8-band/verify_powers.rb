require "matrix"

def check(ok, label)
  raise label unless ok
end

def adj(a)
  a.conjugate.transpose
end

def scalar(value)
  check(value.imag.zero? && !value.real.is_a?(Float), "应得到有理数")
  value.real
end

def tensor(a, b)
  Matrix.build(a.row_count * b.row_count, a.column_count * b.column_count) do |i, k|
    a[i / b.row_count, k / b.column_count] * b[i % b.row_count, k % b.column_count]
  end
end

def moment(y, n)
  scalar(((adj(y) * y)**n).trace)
end

def compare_bounds(y, empty, exact_norm, orders)
  first_rank_product = nil
  previous = nil
  orders.each do |n|
    f = moment(y, n)
    f2 = moment(y, 2 * n)
    z = moment(empty, n)
    z2 = moment(empty, 2 * n)
    if f.zero?
      check(y.zero? && f2.zero? && exact_norm.zero?, "零反射迹")
      next
    end
    w = f.quo(z)
    w2 = f2.quo(z2)
    purity = z2.quo(z**2)
    lower = purity * w2 / w
    upper = w / purity
    product = (f**2).quo(f2) * (z**2).quo(z2)
    first_rank_product = product if n == 1
    check(lower <= exact_norm**(2 * n) && exact_norm**(2 * n) <= upper, "式 (21) 区间")
    check(upper / lower == product && product <= first_rank_product, "式 (21) 宽度")
    check(product <= previous, "阶数增加时的幂和比") if previous
    previous = product
  end
end

def nonnormal_case(j, scale)
  s = Matrix.diagonal(3 * scale, 2 * scale)
  l = 4 * j
  slab = 2
  d = Matrix[[0, Complex(0, 2)], [-3, 0]]
  target = Complex(1, -2)
  raw = s * (d + Matrix.identity(2) * target) * s
  centered = raw - s**slab * target
  y = s**((l - slab) / 2) * centered * s**((l - slab) / 2)
  check(y * adj(y) != adj(y) * y, "插入须为非正规矩阵")
  orders = [1, 2, 3, 5, 9, 16]
  orders.each do |n|
    cyclic = (s**(l - slab) * adj(centered) * s**(l - slab) * centered)**n
    analytic = ((6 * scale**2)**(l / 2))**(2 * n) * (2**(2 * n) + 3**(2 * n))
    check(cyclic.trace == analytic && moment(y, n) == analytic, "整数间隔与奇异值")
  end
  compare_bounds(y, s**l, 3 * Rational(2, 3)**(l / 2), orders)
  compare_bounds(y - y, s**l, 0, [1])
end

def independent_product(a, b, c, d, n)
  # 在两个系统中分别按时间顺序相乘，最后对周期迹作带符号求和。
  [0, 1].repeated_permutation(2 * n).sum do |choices|
    left = Matrix.identity(a.row_count)
    right = Matrix.identity(c.row_count)
    choices.each_with_index do |choice, k|
      first, second = choice.zero? ? [a, d] : [b, c]
      left *= k.even? ? adj(first) : first
      right *= k.even? ? adj(second) : second
    end
    (-1)**choices.sum * left.trace * right.trace
  end
end

def paired_cases
  s = Matrix.diagonal(3, 2)
  t = Matrix.diagonal(2, 1)
  b = s**4
  d = t**6
  a = s**2 * Matrix[[1, Complex(0, 2)], [-3, 1]] * s**2
  c = t**3 * Matrix[[1, -2], [Complex(1, 1), 0]] * t**3
  difference = tensor(a, d) - tensor(b, c)
  [1, 2, 3, 4].each do |n|
    check(moment(difference, n) == independent_product(a, b, c, d, n), "式 (24) 张量积与独立周期求和")
    check(moment(tensor(b, d), n) == moment(b, n) * moment(d, n), "两个空配分函数")
  end
  # 一个系统的读数是常数时，选取其基态可达到式 (25) 的第一项等号。
  y = tensor(a, d) - tensor(b, d)
  compare_bounds(y, tensor(b, d), Rational(4, 3), [1, 2, 4, 8])
  u = Matrix.diagonal(1, Rational(1, 2))
  v = Matrix.diagonal(Rational(1, 2), 1)
  diag = Matrix.diagonal(1, -1)
  [1, 3, 8].each do |j|
    x = tensor(u**j * diag, v**j) - tensor(u**j, v**j * diag)
    check(x[1, 1] == 2 && x.diagonal?, "两个相反基态")
    compare_bounds(x, tensor(u**j, v**j), 2, [1, 2, 4, 8])
  end
end

[1, 2, 3].product([1, 2]).each { |j, scale| nonnormal_case(j, scale) }
puts "非正规矩阵的六组时间与缩放参数均通过，每组核对六种阶数和零插入。"
paired_cases
puts "两个周期分别为 4 步、6 步。四种阶数的张量积与独立迹展开相同，共 340 项。"
puts "式 (21) 区间宽度与式 (25) 等号例均通过，交替基态的差为 2。"
