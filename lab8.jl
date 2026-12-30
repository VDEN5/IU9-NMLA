using Plots
using Random


const N_MUL = Ref(0)
const N_ADD = Ref(0)

reset_ops() = (N_MUL[] = 0; N_ADD[] = 0)


function naive_mul(A, B)
    n = size(A, 1)
    C = zeros(eltype(A), n, n)
    for i in 1:n
        for j in 1:n
            s = zero(eltype(A))
            for k in 1:n
                s += A[i, k] * B[k, j]
                N_MUL[] += 1
                N_ADD[] += 1
            end
            C[i, j] = s
        end
    end
    return C
end


function strass(A, B, n_min)
    n = size(A, 1)
    if n <= n_min
        return naive_mul(A, B)  
    else
        m = n ÷ 2
        u = 1:m
        v = (m + 1):n
        m² = m * m

        P₁ = (N_ADD[] += m²;  strass(A[u, u] + A[v, v], B[u, u] + B[v, v], n_min))
        P₂ = (N_ADD[] += m²;  strass(A[v, u] + A[v, v], B[u, u],           n_min))
        P₃ = (N_ADD[] += m²;  strass(A[u, u],           B[u, v] - B[v, v], n_min))
        P₄ = (N_ADD[] += m²;  strass(A[v, v],           B[v, u] - B[u, u], n_min))
        P₅ = (N_ADD[] += m²;  strass(A[u, u] + A[u, v], B[v, v],           n_min))
        P₆ = (N_ADD[] += 2m²; strass(A[v, u] - A[u, u], B[u, u] + B[u, v], n_min))
        P₇ = (N_ADD[] += 2m²; strass(A[u, v] - A[v, v], B[v, u] + B[v, v], n_min))

        C = Matrix{eltype(A)}(undef, n, n)
        N_ADD[] += 3m²; C[u, u] = P₁ + P₄ - P₅ + P₇
        N_ADD[] += m²;  C[u, v] = P₃ + P₅
        N_ADD[] += m²;  C[v, u] = P₂ + P₄
        N_ADD[] += 3m²; C[v, v] = P₁ + P₃ - P₂ + P₆
        return C
    end
end


Random.seed!(2026)

sizes = 2 .^ (4:10)         
n_min = 32
t_strass = Float64[]
t_naive  = Float64[]

for n in sizes
    A = rand(n, n)
    B = rand(n, n)

    strass(A, B, n_min)    
    naive_mul(A, B)

    t1 = @elapsed strass(A, B, n_min)
    t2 = @elapsed naive_mul(A, B)

    push!(t_strass, t1)
    push!(t_naive, t2)

    println("n = $(rpad(n, 5))  strass: $(rpad(round(t1, digits=5), 8)) с   тупо: $(round(t2, digits=5)) с")
end


println("\nЧисло операций:")
println(rpad("n", 7), rpad("умн. Штрассен", 18), rpad("умн. тупо", 14),
        rpad("экон., %", 10), rpad("слож. Штрассен", 18), "слож. тупо")

mul_s = Int[]; mul_n = Int[]; add_s = Int[]; add_n = Int[]

for n in sizes
    A = rand(n, n)
    B = rand(n, n)

    reset_ops(); strass(A, B, n_min)
    m_s, a_s = N_MUL[], N_ADD[]

    reset_ops(); naive_mul(A, B)
    m_n, a_n = N_MUL[], N_ADD[]

    push!(mul_s, m_s); push!(mul_n, m_n)
    push!(add_s, a_s); push!(add_n, a_n)

    println(rpad(n, 7), rpad(m_s, 18), rpad(m_n, 14),
            rpad(round(100 * (1 - m_s / m_n), digits=1), 10),
            rpad(a_s, 18), a_n)
end


plt = plot(sizes, t_strass,
    label = "Штрассен",
    marker = :circle,
    xscale = :log2, yscale = :log10,
    xlabel = "n",
    ylabel = "Время, с",
    title  = "Штрассен против тупого умножения",
    legend = :topleft,
    grid   = true)

plot!(plt, sizes, t_naive,
    label = "Тупо (циклы)",
    marker = :square)

display(plt)


plt_ops = plot(sizes, mul_s,
    label = "Умножения: Штрассен",
    marker = :circle,
    xscale = :log2, yscale = :log10,
    xlabel = "n",
    ylabel = "Число операций",
    title  = "Сравнение по операциям",
    legend = :topleft,
    grid   = true)

plot!(plt_ops, sizes, mul_n, label = "Умножения: тупо",    marker = :square)
plot!(plt_ops, sizes, add_s, label = "Сложения: Штрассен", marker = :circle, ls = :dash)
plot!(plot = plt_ops, sizes, add_n, label = "Сложения: тупо", marker = :square, ls = :dash)

display(plt_ops)
