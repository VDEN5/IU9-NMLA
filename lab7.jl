using LinearAlgebra, Printf, Random, Plots

n  = 20
A  = SymTridiagonal(2ones(n), -ones(n-1))
f  = ones(n)
Random.seed!(42)
x0 = randn(n)
ex = A \ f

λ, Λ = eigmin(A), eigmax(A)
ξ    = λ/Λ
τopt = 2/(λ + Λ)
q0   = (1 - ξ)/(1 + ξ)
ε    = 1e-10
e0   = norm(x0 .- ex)

@printf("λ = %.6f  Λ = %.6f  ξ = %.6f\n", λ, Λ, ξ)
@printf("τ_opt = %.6f  q0 = %.6f  прогноз: ~%.0f итераций до 1e-10\n",
        τopt, q0, log(e0/ε) / log(1/q0))

function richardson(A, f, τ, x0, ex; kmax=150_000, ε=1e-10)
    x    = copy(x0)
    hist = Float64[]
    e    = norm(x .- ex)
    push!(hist, e)
    while e > ε && length(hist) <= kmax
        x = x .- τ .* (A*x .- f)
        e = norm(x .- ex)
        push!(hist, e)
    end
    return x, hist
end

τlist = [(0.3/Λ, "τ = 0.3/Λ"), (1.0/Λ, "τ = 1/Λ"),
         (τopt,  "τ = τopt"),  (1.9/Λ, "τ = 1.9/Λ"),
         (2.2/Λ, "τ = 2.2/Λ")]

println("τ           итераций    ‖x - x*‖")
for (τ, _) in τlist
    x, hist = richardson(A, f, τ, x0, ex)
    ok = hist[end] < ε
    @printf("%.4f     %8d     %.2e  %s\n",
            τ, length(hist)-1, norm(x .- ex), ok ? "сошлось" : "НЕ СОШЛОСЬ")
end

hists = Dict{String,Vector{Float64}}()
for (τ, lab) in τlist
    _, hist = richardson(A, f, τ, x0, ex)
    hists[lab] = [h for h in hist if isfinite(h)]
end

p = plot(xlims=(0, 30000), ylims=(1e-14, 10),
         yticks=10.0.^(-14:2:0),
         xlabel="итерация k", ylabel="‖x⁽ᵏ⁾ - x*‖ / ‖x0 - x*‖",
         title="Приближение к решению в зависимости от итерации",
         legend=:bottomleft)
for (τ, lab) in τlist
    plot!(p, hists[lab] ./ e0, lw=2, label=lab)
end
plot!(p, [q0^k for k in 0:30000], ls=:dash, c=:red, label="q0^k (теория, τopt)")
display(p)
savefig(p, "error_history.png")

ls = range(0, 1.15Λ, length=200)
q = plot(xlabel="λ", ylabel="μ = 1 - τλ",
         xticks=0:1:4, yticks=-1.5:0.5:1.5,
         xlims=(0, 1.15Λ), ylims=(-1.6, 1.6),
         title="Сектор |μ| ≤ 1 и прямые μ = 1 - τλ",
         legend=:bottomleft)
hline!(q, [1, -1], ls=:dash, c=:black, label="границы сектора")
for (τ, lab) in τlist
    plot!(q, ls, 1 .- τ .* ls, label=lab)
end
scatter!(q, [λ, Λ], 1 .- τopt .* [λ, Λ], c=:red, ms=5,
         label="края спектра при τopt")
display(q)
savefig(q, "minimax.png")

slist = vcat(collect(0.10:0.05:1.9), collect(1.9:0.001:2.031),
             collect(2.05:0.05:2.6))
iters = Float64[]
for s in slist
    _, hist = richardson(A, f, s/Λ, x0, ex; kmax=120_000, ε=ε)
    if hist[end] <= ε
        push!(iters, length(hist) - 1)
    else
        push!(iters, NaN)
    end
end
qtheor(s) = max(abs(1 - s*ξ), abs(1 - s))
kth = [qtheor(s) < 1 ? log(e0/ε)/log(1/qtheor(s)) : NaN for s in slist]

t = plot(layout=(1, 2), size=(1150, 420))
plot!(t[1], slist, iters, lw=2, c=:blue, yscale=:log10,
      xlabel="τ·Λ", ylabel="итераций", title="Полный диапазон",
      legend=:bottomleft, label="численно")
plot!(t[1], slist, kth, ls=:dash, c=:red, label="теория")
vline!(t[1], [2.0], ls=:dot, c=:black, label="τ·Λ = 2")
vline!(t[1], [τopt*Λ], ls=:dash, c=:green, label="τopt·Λ = 1.989")
plot!(t[2], slist, iters, lw=2, c=:blue, yscale=:log10,
      xlims=(1.5, 2.03), xlabel="τ·Λ",
      title="Вблизи оптимума (зум)", legend=:bottomleft, label="численно")
plot!(t[2], slist, kth, ls=:dash, c=:red, label="теория")
vline!(t[2], [τopt*Λ], ls=:dash, c=:green, label="τopt")
display(t)
savefig(t, "iters_vs_tau.png")
