using Fease
using Printf

# Nos dois exemplos, c(t, 0) = c(t, 1) = 0.
function malha_transiente(ne)
    fronteira = Fease.monta_fronteira_1D_uniforme(0, 1, ne)
    return monta_malha_1D_uniforme(BaseTypes.linearLagrange, ne, 0, 1, fronteira)
end

# Rincon e Liu, capítulo 6, Exemplo 1. Com T = 1 e ne passos, Δt = h.
function exemplo_rincon(ne)
    malha = malha_transiente(ne)
    α = β = 1
    c0(x) = sinpi(x) / π^2
    exata(t, x) = exp(-(π^2 + 1) * t) * c0(x)
    t, a = solve_transiente_1D(malha, α, β, c0, 1.0, ne; U=0)

    # Como na Tabela 6.3, buscamos o maior erro em L² entre os instantes da malha.
    return maximum(erro_L2(malha, x -> exata(t[n], x), a[:, n]) for n in eachindex(t))
end

println("Rincon e Liu (α = β = 1, U = 0)")
println("Elementos   Δt = h   Maior erro em L²")
for ne in (10, 20, 40, 80)
    @printf("%9d   %.4f   %.3e\n", ne, 1 / ne, exemplo_rincon(ne))
end


function exemplo_adveccao_difusao(ne, passos, β)
    malha = malha_transiente(ne)
    α(x) = 0.1 + sinpi(x / 2)
    U(x) = 1 + sinpi(x) * cospi(x / 2)
    c0(x) = sinpi(x)
    _, a = solve_transiente_1D(malha, α, β, c0, 0.5, passos; U=U)
    return a[:, end]
end

β_reacao(x) = 1 + x
println("\nAdvecção-Difusão (10 elementos, 50 passos, T = 0,5)")
@printf("Máximo sem beta (β = 0)        %.5f\n", maximum(exemplo_adveccao_difusao(10, 50, 0)))
@printf("Máximo com beta (β(x) = 1 + x) %.5f\n", maximum(exemplo_adveccao_difusao(10, 50, β_reacao)))