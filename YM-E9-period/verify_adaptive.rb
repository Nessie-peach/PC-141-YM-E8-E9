require "matrix"

def check(ok, label)
  raise label unless ok
end

def prescribe(size, short, budget)
  # 查询前就固定重数，每个候选集合都用同一个最高次数。
  counts = [1]
  1.upto(budget) do |n|
    counts << Rational(2**((size-short)*n), 16*(n+1)**2).ceil
  end
  counts
end

def polynomial(size, short, budget, nodes)
  # 有限例只需给每个被询问的周期放置一个精确零点。
  coefficients = [Rational(1)]
  nodes.uniq.each do |j|
    root = Rational(1, 2**(short+j))
    following = Array.new(coefficients.size+1, Rational(0))
    coefficients.each_with_index do |a, i|
      following[i] += a*root
      following[i+1] -= a
    end
    coefficients = following
  end
  check(coefficients.size <= budget+1, "最高次数")
  coefficients + Array.new(budget+1-coefficients.size, Rational(0))
end

def build(size, short, counts, coefficients, sign, scale)
  identity = Matrix.identity(3)
  mark = Matrix[[0, 0, 1], [0, 0, 0], [1, 0, 0]]
  parts = counts.each_with_index.map do |number, n|
    e = sign*scale*coefficients[n]*2**((size-short)*n)/number
    check(e.abs <= Rational(1, 2), "本征向量投影")
    a = (1+e)/2
    b = 1-a
    # 对第二个基向量作对角相似变换以消去平方根，该变换保持 F 不变。
    metric = Matrix.diagonal(1, 1/(a*b), 1)
    projection = Matrix[[a, 1, 0], [a*b, b, 0], [0, 0, 0]]
    t = (identity+projection)*Rational(1, 2**(n+1))
    check(projection**2 == projection && projection.trace == 1, "秩一投影")
    check(t.transpose*metric == metric*t && mark.transpose*metric == metric*mark, "自伴性")
    check(mark*t != t*mark, "非对易性")
    check(t*projection == projection*Rational(1, 2**n), "较大特征值")
    check(t*(identity-projection) == (identity-projection)*Rational(1, 2**(n+1)), "简并特征值")
    [number, t, projection]
  end
  z = parts.sum { |m, t, _| m*(t**size).trace }
  short_z = parts.sum { |m, t, _| m*(t**(size-short)).trace }
  check(1.quo(z) >= Rational(3, 4) && short_z <= Rational(4, 3), "式 (29) 权重")
  gap = size/4
  a = (size-2*gap)/2
  reflected = parts.sum do |m, t, _|
    y = mark*(t**gap)*mark
    m*((t**a)*y*(t**(size-2*gap-a))*y).trace
  end
  check(0 < reflected && reflected <= 4*z, "反射量")
  top = parts.first
  ground = (top[2]*mark*(top[1]**gap)*mark).trace
  [parts, mark, ground]
end

def curve(model, length)
  parts, mark, _ = model
  z = parts.sum { |m, t, _| m*(t**length).trace }
  check(parts.all? { |_, t, _| ((t**length)*mark).trace.zero? }, "中心化")
  values = (0..length).map do |l|
    parts.sum { |m, t, _| m*((t**(length-l))*mark*(t**l)*mark).trace }.quo(z)
  end
  check(values == values.reverse, "反射对称")
  [z, values]
end

def ask(model, size, extra, budget, cut)
  # 对实际读得的一步间隔曲线执行二分选点，完整记录每次获得的所有间隔。
  left = 0
  right = extra
  history = []
  target = Rational(1, 4)+Rational(1, 2**(size+cut))
  while left <= right && history.size < budget
    j = (left+right)/2
    z, values = curve(model, size+j)
    history << [j, z, values]
    if values[1] > target
      left = j+1
    else
      right = j-1
    end
  end
  history
end

def test(size, extra, short, budget, cut)
  counts = prescribe(size, short, budget)
  scale = Rational(1, 16*2**(budget+1)*(budget+1)**2)
  center = build(size, short, counts, Array.new(budget+1, 0), 0, scale)
  reference = ask(center, size, extra, budget, cut)
  nodes = reference.map(&:first)
  f = polynomial(size, short, budget, nodes)
  plus, minus = [1, -1].map { |sign| build(size, short, counts, f, sign, scale) }
  [plus, minus].each do |model|
    check(ask(model, size, extra, budget, cut) == reference, "询问顺序、空配分函数和整个曲线")
  end
  diff = plus.last-minus.last
  check(diff == scale*f[0]/2**(size/4) && diff.positive?, "基态差")
  spare = ((0..extra).to_a-nodes).first
  ca = curve(plus, size+spare)
  cb = curve(minus, size+spare)
  check(ca[0] == cb[0] && ca[1].zip(cb[1]).all? { |x, y| x != y }, "未询问节点")
  puts "M=#{size}，L=#{extra}，缩短 #{short} 步，预算 #{budget}，维数 #{3*counts.sum}。询问 #{nodes}，核对 #{reference.sum { |a| a.last.size }} 个间隔，基态相差 #{diff}。"
end

test(6, 5, 0, 3, 0)
test(6, 5, 0, 3, 4)
test(8, 6, 2, 4, 2)
test(8, 6, 2, 4, 6)
puts "共同的插入与预定谱、两分支的全部查询历史、停止时刻和未询问节点均通过。"
