using Plots
using Printf
default(gridalpha=0.3, fmt=:png, size=(800, 450), titlefontsize=11)

f(x)  = x^3 - x - 1
df(x) = 3x^2 - 1
α     = 1.324717957244746  

function bisection(f, a, b; ε=1e-6, maxiter=1000)
    fa, fb = f(a), f(b)
    fa == 0 && return a, 0, [(a, b)]
    fb == 0 && return b, 0, [(a, b)]
    fa*fb > 0 && error("f(a)·f(b) > 0: f($a)=$fa, f($b)=$fb")
    hist = [(a, b)]; it = 0
    while (b - a) > ε && it < maxiter
        c = (a + b)/2; fc = f(c)
        if fa*fc < 0
            b, fb = c, fc
        else
            a, fa = c, fc
        end
        push!(hist, (a, b)); it += 1
    end
    return (a + b)/2, it, hist
end

function plot_bisection(f, hist, α; nsteps=6)
    a0, b0 = hist[1]
    xx = range(a0 - 0.2, b0 + 0.2, length=400)
    p = plot(xx, f.(xx), lw=2, label="f(x)", color=:navy)
    hline!([0], color=:black, ls=:dash, label="")
    N = min(nsteps, length(hist))
    for i in 1:N
        a, b = hist[i]; c = (a + b)/2
        av = 0.35 + 0.65*(i-1)/max(N-1, 1)
        plot!([a, a], [0, f(a)], color=:red, lw=1.8, alpha=av, label="")
        plot!([b, b], [0, f(b)], color=:red, lw=1.8, alpha=av, label="")
        scatter!([c], [0.0], color=:darkred, ms=6, alpha=av, label="")
    end
    vline!([α], color=:green, ls=:dot, lw=2, label="α")
    xlabel!("x"); ylabel!("f(x)")
    title!("Бисекция: сужение [a,b] (первые $N шагов)")
    return p
end

function newton(f, df, x0; ε=1e-10, maxiter=200)
    seq = Float64[x0]; x = x0
    for it in 1:maxiter
        d = df(x)
        abs(d) < 1e-15 && return x, it, seq
        xn = x - f(x)/d
        push!(seq, xn)
        abs(xn - x) < ε && return xn, it, seq
        x = xn
    end
    return seq[end], maxiter, seq
end

function plot_newton(f, df, seq, α; nsteps=4)
    lo = min(minimum(seq[1:min(nsteps+1, length(seq))]), α) - 0.4
    hi = max(maximum(seq[1:min(nsteps+1, length(seq))]), α) + 0.4
    xx = range(lo, hi, length=400)
    p = plot(xx, f.(xx), lw=2, label="f(x)", color=:navy)
    hline!([0], color=:black, ls=:dash, label="")
    for i in 1:min(nsteps, length(seq)-1)
        xk, xkn = seq[i], seq[i+1]
        plot!([xk, xkn], [f(xk), 0.0], color=:red, lw=1.4, alpha=0.85, label="")
        scatter!([xk], [f(xk)], color=:darkred, ms=5, label="")
        scatter!([xkn], [0.0], color=:darkred, ms=5, label="")
    end
    vline!([α], color=:green, ls=:dot, lw=2, label="α")
    xlabel!("x"); ylabel!("f(x)")
    title!("Ньютон: касательные в (xₙ, f(xₙ))")
    return p
end

φ(x)  = cbrt(x + 1)
dφ(x) = (1/3)*(x + 1)^(-2/3)

function simple_iteration(φ, x0; ε=1e-10, maxiter=2000)
    seq = Float64[x0]; x = x0
    for it in 1:maxiter
        xn = φ(x); push!(seq, xn)
        abs(xn - x) < ε && return xn, it, seq
        x = xn
    end
    return seq[end], maxiter, seq
end

function plot_cobweb(φ, seq, α; title="Паутина", nsteps=8)
    lo = min(minimum(seq[1:min(nsteps+1, length(seq))]), α) - 0.3
    hi = max(maximum(seq[1:min(nsteps+1, length(seq))]), α) + 0.3
    xx = range(lo, hi, length=400)
    p = plot(xx, φ.(xx), lw=2, label="y = φ(x)", color=:navy)
    plot!(xx, xx, ls=:dash, color=:gray, label="y = x")
    x = seq[1]
    for i in 1:min(nsteps, length(seq)-1)
        xn = seq[i+1]
        plot!([x, x], [x, xn], color=:red, lw=1, alpha=0.75, label="")
        plot!([x, xn], [xn, xn], color=:red, lw=1, alpha=0.75, label="")
        x = xn
    end
    scatter!([α], [α], color=:green, ms=8, marker=:star5, label="α")
    xlabel!("x"); ylabel!("y")
    title!(title)
    return p
end

function relaxation(f, τ, x0; ε=1e-10, maxiter=2000)
    φr = x -> x - τ*f(x)
    return simple_iteration(φr, x0; ε=ε, maxiter=maxiter)
end

function secant(f, x0, x1; ε=1e-10, maxiter=200)
    seq = Float64[x0, x1]
    x_prev, x = x0, x1
    for it in 1:maxiter
        f0, f1 = f(x_prev), f(x)
        abs(f1 - f0) < 1e-15 && return x, it, seq
        xn = x - (x - x_prev)*f1/(f1 - f0)
        push!(seq, xn)
        abs(xn - x) < ε && return xn, it, seq
        x_prev, x = x, xn
    end
    return seq[end], maxiter, seq
end

function plot_secant(f, seq, α; nsteps=4)
    lo = min(minimum(seq[1:min(nsteps+2, length(seq))]), α) - 0.4
    hi = max(maximum(seq[1:min(nsteps+2, length(seq))]), α) + 0.4
    xx = range(lo, hi, length=400)
    p = plot(xx, f.(xx), lw=2, label="f(x)", color=:navy)
    hline!([0], color=:black, ls=:dash, label="")
    for i in 2:min(nsteps+1, length(seq)-1)
        xa, xb, xc = seq[i-1], seq[i], seq[i+1]
        plot!([xa, xb, xc], [f(xa), f(xb), 0.0], color=:red, lw=1.4, alpha=0.85, label="")
        scatter!([xa, xb], [f(xa), f(xb)], color=:darkred, ms=4, label="")
        scatter!([xc], [0.0], color=:darkred, ms=4, label="")
    end
    vline!([α], color=:green, ls=:dot, lw=2, label="α")
    xlabel!("x"); ylabel!("f(x)")
    title!("Секущие: хорды через (xₙ₋₁,f(xₙ₋₁)), (xₙ,f(xₙ)) → xₙ₊₁")
    return p
end

x_bi, n_bi, hist_bi = bisection(f, 1.0, 2.0; ε=1e-6)
x_n,  n_n,  seq_n   = newton(f, df, 1.5; ε=1e-10)
x_si, n_si, seq_si  = simple_iteration(φ, 1.5; ε=1e-10)
x_rl, n_rl, seq_rl  = relaxation(f, 0.2, 1.5; ε=1e-10)
x_se, n_se, seq_se  = secant(f, 1.0, 2.0; ε=1e-10)

println("="^72)
@printf("%-24s %-18s %-10s %s\n", "Метод", "x*", "итераций", "|x* - α|")
println("-"^72)
for (name, x, n) in [
        ("Половинное деление", x_bi, n_bi),
        ("Ньютон",            x_n,  n_n),
        ("Простые итерации",  x_si, n_si),
        ("Релаксация τ=0.2",  x_rl, n_rl),
        ("Секущие",           x_se, n_se)]
    @printf("%-24s %-18.12f %-10d %.2e\n", name, x, n, abs(x - α))
end
println("="^72)
println("|φ′(α)| для x = (x+1)^{1/3}:      ", round(abs(dφ(α)), digits=4))
println("|1 - τ·f′(α)| при τ=0.2:          ", round(abs(1 - 0.2*df(α)), digits=4))
println("(оба < 1 ⇒ условия сходимости из книги выполнены)")

display(plot_bisection(f, hist_bi, α))
display(plot_newton(f, df, seq_n, α))
display(plot_cobweb(φ, seq_si, α;
        title="Простые итерации: паутина y = (x+1)^{1/3}", nsteps=10))
display(plot_cobweb(x -> x - 0.2*f(x), seq_rl, α;
        title="Релаксация τ = 0.2: паутина φ(x) = x - τf(x)", nsteps=6))
display(plot_secant(f, seq_se, α))

using Pkg
Pkg.add("Polynomials")

using Plots
using Printf
using Polynomials

default(gridalpha=0.3, fmt=:png, size=(800, 450), titlefontsize=11)

A = [2.0 1.0 0.0;
     1.0 2.0 1.0;
     0.0 1.0 2.0]

pchar  = Polynomial([-4.0, 10.0, -6.0, 1.0])
dpchar = derivative(pchar)

α = 2 - sqrt(2)

println("pchar(λ) = ", pchar)
println("dpchar(λ) = ", dpchar)
println("α = 2 - √2 ≈ ", α)
println("pchar′(α) = ", dpchar(α), "   ← ровно 4\n")

function bisection(f, a, b; ε=1e-6, maxiter=1000)
    fa, fb = f(a), f(b)
    fa == 0 && return a, 0, [(a, b)]
    fb == 0 && return b, 0, [(a, b)]
    fa*fb > 0 && error("f(a)·f(b) > 0")
    hist = [(a, b)]; it = 0
    while (b - a) > ε && it < maxiter
        c = (a + b)/2; fc = f(c)
        if fa*fc < 0
            b, fb = c, fc
        else
            a, fa = c, fc
        end
        push!(hist, (a, b)); it += 1
    end
    return (a + b)/2, it, hist
end

function plot_bisection(f, hist, α; nsteps=6)
    a0, b0 = hist[1]
    xx = range(a0 - 0.2, b0 + 0.2, length=400)
    pl = plot(xx, f.(xx), lw=2, label="pchar(λ)", color=:navy)
    hline!([0], color=:black, ls=:dash, label="")
    N = min(nsteps, length(hist))
    for i in 1:N
        a, b = hist[i]; c = (a + b)/2
        av = 0.35 + 0.65*(i-1)/max(N-1, 1)
        plot!([a, a], [0, f(a)], color=:red, lw=1.8, alpha=av, label="")
        plot!([b, b], [0, f(b)], color=:red, lw=1.8, alpha=av, label="")
        scatter!([c], [0.0], color=:darkred, ms=6, alpha=av, label="")
    end
    vline!([α], color=:green, ls=:dot, lw=2, label="α")
    xlabel!("λ"); ylabel!("pchar(λ)")
    title!("Бисекция: сужение [a,b] (первые $N шагов)")
    return pl
end

function newton(f, df, x0; ε=1e-10, maxiter=200)
    seq = Float64[x0]; x = x0
    for it in 1:maxiter
        d = df(x)
        abs(d) < 1e-15 && return x, it, seq
        xn = x - f(x)/d
        push!(seq, xn)
        abs(xn - x) < ε && return xn, it, seq
        x = xn
    end
    return seq[end], maxiter, seq
end

function plot_newton(f, df, seq, α; nsteps=4)
    lo = min(minimum(seq[1:min(nsteps+1, length(seq))]), α) - 0.4
    hi = max(maximum(seq[1:min(nsteps+1, length(seq))]), α) + 0.4
    xx = range(lo, hi, length=400)
    pl = plot(xx, f.(xx), lw=2, label="pchar(λ)", color=:navy)
    hline!([0], color=:black, ls=:dash, label="")
    for i in 1:min(nsteps, length(seq)-1)
        xk, xkn = seq[i], seq[i+1]
        plot!([xk, xkn], [f(xk), 0.0], color=:red, lw=1.4, alpha=0.85, label="")
        scatter!([xk], [f(xk)], color=:darkred, ms=5, label="")
        scatter!([xkn], [0.0], color=:darkred, ms=5, label="")
    end
    vline!([α], color=:green, ls=:dot, lw=2, label="α")
    xlabel!("λ"); ylabel!("pchar(λ)")
    title!("Ньютон: касательные")
    return pl
end

phi_map(λ)  = (6λ^2 - λ^3 + 4) / 10
dphi_map(λ) = (12λ - 3λ^2) / 10

function simple_iteration(phi, x0; ε=1e-10, maxiter=5000)
    seq = Float64[x0]; x = x0
    for it in 1:maxiter
        xn = phi(x); push!(seq, xn)
        abs(xn - x) < ε && return xn, it, seq
        x = xn
    end
    return seq[end], maxiter, seq
end

function plot_cobweb(phi, seq, α; title="Паутина", nsteps=8, xlim=nothing)
    lo = xlim === nothing ? min(minimum(seq[1:min(nsteps+1, length(seq))]), α) - 0.3 :
                            xlim[1]
    hi = xlim === nothing ? max(maximum(seq[1:min(nsteps+1, length(seq))]), α) + 0.3 :
                            xlim[2]
    xx = range(lo, hi, length=400)
    pl = plot(xx, phi.(xx), lw=2, label="y = φ(λ)", color=:navy)
    plot!(xx, xx, ls=:dash, color=:gray, label="y = λ")
    x = seq[1]
    for i in 1:min(nsteps, length(seq)-1)
        xn = seq[i+1]
        plot!([x, x], [x, xn], color=:red, lw=1, alpha=0.75, label="")
        plot!([x, xn], [xn, xn], color=:red, lw=1, alpha=0.75, label="")
        x = xn
    end
    scatter!([α], [α], color=:green, ms=8, marker=:star5, label="α")
    xlabel!("λ"); ylabel!("y")
    title!(title)
    return pl
end

function relaxation(f, τ::Real, x0; ε=1e-10, maxiter=5000)
    return simple_iteration(x -> x - τ*f(x), x0; ε=ε, maxiter=maxiter)
end

function relaxation_taufunc(f, τfun::Function, x0; ε=1e-10, maxiter=5000)
    seq  = Float64[x0]
    taus = Float64[]                       
    x = x0
    for k in 0:(maxiter-1)
        τk = τfun(k)
        push!(taus, τk)
        xn = x - τk * f(x)                
        push!(seq, xn)
        abs(xn - x) < ε && return xn, length(seq) - 1, seq, taus
        x = xn
    end
    return seq[end], maxiter, seq, taus
end

function secant(f, x0, x1; ε=1e-10, maxiter=200)
    seq = Float64[x0, x1]
    x_prev, x = x0, x1
    for it in 1:maxiter
        f0, f1 = f(x_prev), f(x)
        abs(f1 - f0) < 1e-15 && return x, it, seq
        xn = x - (x - x_prev)*f1/(f1 - f0)
        push!(seq, xn)
        abs(xn - x) < ε && return xn, it, seq
        x_prev, x = x, xn
    end
    return seq[end], maxiter, seq
end

function plot_secant(f, seq, α; nsteps=4)
    lo = min(minimum(seq[1:min(nsteps+2, length(seq))]), α) - 0.4
    hi = max(maximum(seq[1:min(nsteps+2, length(seq))]), α) + 0.4
    xx = range(lo, hi, length=400)
    pl = plot(xx, f.(xx), lw=2, label="pchar(λ)", color=:navy)
    hline!([0], color=:black, ls=:dash, label="")
    for i in 2:min(nsteps+1, length(seq)-1)
        xa, xb, xc = seq[i-1], seq[i], seq[i+1]
        plot!([xa, xb, xc], [f(xa), f(xb), 0.0], color=:red, lw=1.4, alpha=0.85, label="")
        scatter!([xa, xb], [f(xa), f(xb)], color=:darkred, ms=4, label="")
        scatter!([xc], [0.0], color=:darkred, ms=4, label="")
    end
    vline!([α], color=:green, ls=:dot, lw=2, label="α")
    xlabel!("λ"); ylabel!("pchar(λ)")
    title!("Секущие: хорды → λₙ₊₁")
    return pl
end

x_bi, n_bi, hist_bi = bisection(pchar, 0.0, 1.0; ε=1e-8)
x_n,  n_n,  seq_n   = newton(pchar, dpchar, 0.5; ε=1e-10)
x_si, n_si, seq_si  = simple_iteration(phi_map, 0.5; ε=1e-10)
x_se, n_se, seq_se  = secant(pchar, 0.3, 0.9; ε=1e-10)

println("="^72)
@printf("%-24s %-18s %-10s %s\n", "Метод", "λ*", "итераций", "|λ* - α|")
println("-"^72)
for (name, x, n) in [
        ("Половинное деление", x_bi, n_bi),
        ("Ньютон",            x_n,  n_n),
        ("Простые итерации",  x_si, n_si),
        ("Секущие",           x_se, n_se)]
    @printf("%-24s %-18.12f %-10d %.2e\n", name, x, n, abs(x - α))
end
println("="^72)
println("|φ′(α)| для φ(λ)=(6λ²−λ³+4)/10:   ", round(abs(dphi_map(α)), digits=4))
println("pchar′(α) = ", dpchar(α),
        "; для φ_τ(λ)=λ−τ·pchar(λ): φ_τ′(α)=1−4τ, ")
println("сходимость ⇔ 0 < τ < 0.5, оптимум τ = 0.25 (φ′ = 0).\n")

τs_const = [0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.6]

println("="^72)
println("Постоянное τ")
println("-"^72)
@printf("%-10s %-14s %-10s %-18s %s\n", "τ", "|1−4τ|", "итераций", "x*", "|x*−α|")
println("-"^72)

results_const = []
for τ in τs_const
    x, n, seq = relaxation(pchar, τ, 0.5; ε=1e-10, maxiter=2000)
    q = abs(1 - τ*dpchar(α))
    converged = abs(x - α) < 1e-6
    push!(results_const, (τ=τ, x=x, n=n, seq=seq, q=q, conv=converged))
    @printf("%-10.4f %-14.4f %-10d %-18.10f %.2e\n",
            τ, q, n, x, abs(x - α))
end
println("="^72)

println("\n" * "="^72)
println("Функциональное τ_k")
println("-"^72)

τfun_exp(k)   = 0.25 * (1 - 0.5^(k + 1))      
τfun_rat(k)   = k < 1 ? 0.125 : 0.25 * k/(k + 1)  
τfun_const(k) = 0.125

variants = [
    ("τ_k = 0.25·(1 − 0.5^(k+1))", τfun_exp),
    ("τ_k = 0.25·k/(k+1) (k≥1)",    τfun_rat),
    ("τ_k = 0.125  (const)",        τfun_const),
]

println(@sprintf("%-30s %-10s %-14s %s", "вариант", "итераций", "x*", "|x*−α|"))
println("-"^72)

results_func = []
for (name, τfun) in variants
    x, n, seq, taus = relaxation_taufunc(pchar, τfun, 0.5; ε=1e-10, maxiter=2000)
    push!(results_func, (name=name, τfun=τfun, x=x, n=n, seq=seq, taus=taus))
    @printf("%-30s %-10d %-14.10f %.2e\n", name, n, x, abs(x - α))
end
println("="^72)

println("\nПаутины: постоянное τ")
for r in results_const
    r.τ in (0.05, 0.125, 0.25, 0.4, 0.6) || continue
    phiτ = λ -> λ - r.τ * pchar(λ)
    xlim = r.conv ? nothing : (α - 0.5, α + 0.5)
    label = r.conv ? "τ=$(round(r.τ,digits=3)), q=$(round(r.q,digits=3)), n=$(r.n)" :
                     "τ=$(round(r.τ,digits=3)), q=$(round(r.q,digits=3)), РАСХОДИТСЯ"
    display(plot_cobweb(phiτ, r.seq, α;
                        title="Релаксация (const τ): $label",
                        nsteps=10, xlim=xlim))
end

println("\nПаутины: функциональное τ_k")
for r in results_func
    nsteps = min(10, r.n)
    lo = min(minimum(r.seq[1:nsteps+1]), α) - 0.3
    hi = max(maximum(r.seq[1:nsteps+1]), α) + 0.3
    xx = range(lo, hi, length=400)
    pl = plot(xx, xx, ls=:dash, color=:gray, lw=1.5, label="y = λ")
    for k in 0:min(4, length(r.taus)-1)
        plot!(xx, xx .- r.taus[k+1] .* pchar.(xx), lw=1,
              alpha=0.4, label="τ_k=$(round(r.taus[k+1],digits=4))", legend=false)
    end
    x = r.seq[1]
    for i in 1:nsteps
        xn = r.seq[i+1]
        plot!([x, x], [x, xn], color=:red, lw=1, alpha=0.75, label="")
        plot!([x, xn], [xn, xn], color=:red, lw=1, alpha=0.75, label="")
        x = xn
    end
    scatter!([α], [α], color=:green, ms=8, marker=:star5, label="α")
    xlabel!("λ"); ylabel!("y")
    title!("$(r.name): n=$(r.n), |x*−α|=$(round(abs(r.x - α),digits=2))")
    display(pl)
end

qq(k) = abs(1 - 4 * τfun_exp(k))
qr(k) = abs(1 - 4 * τfun_rat(k))
qc(k) = abs(1 - 4 * τfun_const(k))

K = 10
pl = plot(0:K, qq.(0:K), lw=2, marker=:circle, ms=5,
          label="q_k = |1 − 4·τ_k|, τ_k = 0.25(1−0.5^(k+1))",
          yscale=:log10, ylims=(1e-4, 1.5))
plot!(0:K, qr.(0:K), lw=2, marker=:square, ms=5,
      label="τ_k = 0.25·k/(k+1)")
plot!(0:K, qc.(0:K), lw=2, marker=:diamond, ms=5,
      label="τ_k = 0.125 (const)")
xlabel!("k (номер итерации)")
ylabel!("q_k = |φ′_{τ_k}(α)|  (лог. масштаб)")
title!("Скорость сжатия ошибки: с ростом k ступеньки становятся чаще")
display(pl)

using LinearAlgebra
using Polynomials

function gershgorin_disks(A::AbstractMatrix{<:Real})
    n = size(A, 1)
    c = [A[i,i] for i in 1:n]
    r = [sum(abs(A[i,j]) for j in 1:n if j != i) for i in 1:n]
    return c, r
end

function gershgorin_bounds(A::AbstractMatrix{<:Real})
    c, r = gershgorin_disks(A)
    return minimum(c .- r), maximum(c .+ r)
end

c_g, r_g = gershgorin_disks(A)
lo_g, hi_g = gershgorin_bounds(A)

println("Круги Гершгорина:")
for i in 1:length(c_g)
    println("  i=", i, "  центр=", c_g[i], "  радиус=", r_g[i],
            "  отрезок=[", c_g[i]-r_g[i], ", ", c_g[i]+r_g[i], "]")
end
println("Границы скана (Гершгорин): [", lo_g, ", ", hi_g, "]\n")

ideal_roots   = sort(real.(roots(pchar)))
ideal_eigvals = sort(real.(eigvals(A)))

println("Идеал (библиотечный roots(pchar)): ", round.(ideal_roots, digits=10))
println("Идеал (библиотечный eigvals(A)):   ", round.(ideal_eigvals, digits=10))
println("max|roots(pchar) - eigvals(A)|    = ", maximum(abs.(ideal_roots .- ideal_eigvals)), "\n")

display(A)
println()

function _dedup_sort(rts::Vector{Float64}; tol=1e-6)
    isempty(rts) && return rts
    s = sort(rts); out = [s[1]]
    for r in s[2:end]
        abs(r - out[end]) > tol && push!(out, r)
    end
    return out
end

function find_roots_bisection(poly; xmin=lo_g - 0.1, xmax=hi_g + 0.1, ngrid=2000, ε=1e-10)
    xs = range(xmin, xmax, length=ngrid); rts = Float64[]
    for i in 1:ngrid-1
        a, b = Float64(xs[i]), Float64(xs[i+1])
        abs(poly(a)) < 1e-14 && push!(rts, a)
        poly(a)*poly(b) < 0 && push!(rts, bisection(poly, a, b; ε=ε)[1])
    end
    return _dedup_sort(rts)
end

function find_roots_secant(poly; xmin=lo_g - 0.1, xmax=hi_g + 0.1, ngrid=2000, ε=1e-10)
    xs = range(xmin, xmax, length=ngrid); rts = Float64[]
    for i in 1:ngrid-1
        a, b = Float64(xs[i]), Float64(xs[i+1])
        poly(a)*poly(b) < 0 && push!(rts, secant(poly, a, b; ε=ε)[1])
    end
    return _dedup_sort(rts)
end

function find_roots_newton(poly; xmin=lo_g - 0.1, xmax=hi_g + 0.1, ngrid=2000, ε=1e-10)
    dpoly = derivative(poly)
    xs = range(xmin, xmax, length=ngrid); rts = Float64[]
    for i in 1:ngrid-1
        a, b = Float64(xs[i]), Float64(xs[i+1])
        if poly(a)*poly(b) < 0
            push!(rts, newton(poly, dpoly, (a+b)/2; ε=ε, maxiter=100)[1])
        end
    end
    return _dedup_sort(rts)
end

function krylov_method(A::Matrix{Float64};
                       y0::Union{Nothing,Vector{Float64}}=nothing,
                       rootfinder::Symbol=:bisection)
    n = size(A, 1)
    y0 === nothing && (y0 = zeros(n); y0[1] = 1.0)
    y = Vector{Vector{Float64}}(undef, n + 1)
    y[1] = copy(y0)
    for k in 1:n
        y[k+1] = A * y[k]
    end
    Y = hcat([y[n - k] for k in 0:n-1]...)
    pcoef = Y \ y[n+1]
    poly = Polynomial(vcat(-reverse(pcoef), 1.0))

    lambdas = rootfinder == :bisection ? find_roots_bisection(poly) :
              rootfinder == :secant    ? find_roots_secant(poly)    :
              rootfinder == :newton    ? find_roots_newton(poly)    :
                                         sort(real.(roots(poly)))

    vectors = Vector{Vector{Float64}}()
    for λ in lambdas
        q = zeros(n - 1); q_prev = 1.0
        for j in 1:(n-1)
            q[j] = λ * q_prev - pcoef[j]; q_prev = q[j]
        end
        x = copy(y[n])
        for j in 1:(n-1); x .+= q[j] .* y[n - j]; end
        push!(vectors, x ./ norm(x))
    end
    return lambdas, vectors, pcoef, poly
end

function danilevsky_method(A::Matrix{Float64}; rootfinder::Symbol=:bisection)
    n = size(A, 1)
    D = copy(A)
    B_total = Matrix{Float64}(I, n, n)
    for k in 1:(n-1)
        r = n - k; s = n - k + 1
        pv = D[s, r]
        abs(pv) < 1e-12 && error("Danilevsky: нулевой опорный на шаге k=$k")
        B_k = Matrix{Float64}(I, n, n); B_k_inv = Matrix{Float64}(I, n, n)
        for j in 1:n
            B_k[r, j] = (j == r) ? 1.0/pv : -D[s, j]/pv
            B_k_inv[r, j] = D[s, j]
        end
        D = B_k_inv * D * B_k
        B_total = B_total * B_k
    end
    P = D
    poly = Polynomial(vcat(-reverse(P[1, :]), 1.0))

    lambdas = rootfinder == :bisection ? find_roots_bisection(poly) :
              rootfinder == :secant    ? find_roots_secant(poly)    :
              rootfinder == :newton    ? find_roots_newton(poly)    :
                                         sort(real.(roots(poly)))

    vectors = Vector{Vector{Float64}}()
    for λ in lambdas
        y_vec = [λ^(n - k) for k in 1:n]
        x = B_total * y_vec
        push!(vectors, x ./ norm(x))
    end
    return lambdas, vectors, B_total, P, poly
end

println("="^72)
@printf("%-14s %-16s %-22s %-22s %s\n", "Метод", "rootfinder", "наши корни",
        "идеал roots(pchar)", "max|Δ|")
println("-"^72)
for rf in (:bisection, :secant, :newton)
    lk, vk, pk, polyk = krylov_method(A; rootfinder=rf)
    ld, vd, B, P, polyd = danilevsky_method(A; rootfinder=rf)
    ek = isempty(lk) ? "—" : @sprintf("%.2e", maximum(abs.(lk .- ideal_roots)))
    ed = isempty(ld) ? "—" : @sprintf("%.2e", maximum(abs.(ld .- ideal_roots)))
    @printf("%-14s %-16s %-22s %-22s %s\n", "Крылов",      rf,
            string(round.(lk, digits=8)), string(round.(ideal_roots, digits=8)), ek)
    @printf("%-14s %-16s %-22s %-22s %s\n", "Данилевский", rf,
            string(round.(ld, digits=8)), string(round.(ideal_roots, digits=8)), ed)
end
println("="^72)

println("\n" * "="^72)
println("СОБСТВЕННЫЕ ЗНАЧЕНИЯ И СОБСТВЕННЫЕ ВЕКТОРЫ")
println("="^72)

for rf in (:bisection, :secant, :newton)
    println("\n--- rootfinder = $rf ---")

    lk, vk, _, polyk = krylov_method(A; rootfinder=rf)
    println("Метод Крылова: λ = ", round.(lk, digits=10))
    for (i, v) in enumerate(vk)
        @printf("  λ_%d = % .10f   x_%d = [% .6f, % .6f, % .6f]\n",
                i, lk[i], i, v[1], v[2], v[3])
    end

    ld, vd, _, _, _ = danilevsky_method(A; rootfinder=rf)
    println("Метод Данилевского: λ = ", round.(ld, digits=10))
    for (i, v) in enumerate(vd)
        @printf("  λ_%d = % .10f   x_%d = [% .6f, % .6f, % .6f]\n",
                i, ld[i], i, v[1], v[2], v[3])
    end
end

println("\n" * "="^72)
println("ИДЕАЛЬНЫЕ (библиотечные) значения для сверки")
println("="^72)

E = eigen(A)
println("eigvals(A) = ", round.(E.values, digits=10))
for (i, v) in enumerate(eachcol(E.vectors))
    @printf("  λ_%d = % .10f   x_%d = [% .6f, % .6f, % .6f]   A·x - λ·x = %.2e\n",
            i, E.values[i], i, v[1], v[2], v[3],
            norm(A*v - E.values[i]*v))
end

println("\nПроверка собственных пар для наших методов (‖A·x − λ·x‖):")
for rf in (:bisection, :secant, :newton)
    lk, vk, _, _ = krylov_method(A; rootfinder=rf)
    ld, vd, _, _, _ = danilevsky_method(A; rootfinder=rf)
    println("  rootfinder = $rf")
    println("    Крылов:      ", round.([norm(A*vk[i] - lk[i]*vk[i]) for i in 1:length(lk)], digits=4))
    println("    Данилевский: ", round.([norm(A*vd[i] - ld[i]*vd[i]) for i in 1:length(ld)], digits=4))
end

println("\n" * "="^72)
println("ПОПАРНЫЕ СКАЛЯРНЫЕ ПРОИЗВЕДЕНИЯ ВЕКТОРОВ (ортогональность)")
println("="^72)
println("Для симметричной A векторы разных λ должны быть ортогональны\n")
for rf in (:bisection, :secant, :newton)
    lk, vk, _, _ = krylov_method(A; rootfinder=rf)
    ld, vd, _, _, _ = danilevsky_method(A; rootfinder=rf)
    println("--- rootfinder = $rf ---")
    n = length(vk)
    for i in 1:n
        for j in (i+1):n
            @printf("  x_%d·x_%d  Крылов = % .3e   Данилевский = % .3e\n",
                    i, j, dot(vk[i], vk[j]), dot(vd[i], vd[j]))
        end
    end
end

function plot_gershgorin(A, c, r, lo, hi)
    n = length(c)
    real_λ = sort(real.(eigvals(A)))
    p = plot(legend=:topright, xlabel="Re λ", ylabel="строка i",
             title="Круги Гершгорина и границы скана")
    for i in 1:n
        plot!([c[i]-r[i], c[i]+r[i]], [i, i], lw=4, color=:steelblue,
              label=(i==1 ? "Гершгорин (строка i)" : ""))
        scatter!([c[i]], [i], color=:navy, ms=6, label="")
    end
    plot!([lo, hi], [0, 0], lw=6, color=:orange, label="[lo, hi]")
    for λ in real_λ
        vline!([λ], color=:green, ls=:dot, lw=2, label="")
    end
    scatter!(real_λ, fill(n + 1, length(real_λ)), color=:green, ms=8,
             marker=:star5, label="eigvals(A)")
    return p
end

display(plot_gershgorin(A, c_g, r_g, lo_g, hi_g))