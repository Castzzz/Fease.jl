using Fease, Test

# Teste com α = 0, β = 1 e U = 0.
# Nessas condições, a equação se reduz a dc/dt + c = 0, que tem solução exata c(t,x) = exp(-t) * sin(πx).

@testset "Crank–Nicolson em 1D com reação pura" begin
    ne = 16
    fronteira = Fease.monta_fronteira_1D_uniforme(0, 1, ne)
    malha = monta_malha_1D_uniforme(BaseTypes.linearLagrange, ne, 0, 1, fronteira)
    u0(x) = sinpi(x)
    x = malha.coords[1][2:(end-1)]
    # Reação pura isola a ordem temporal pois K = M.
    erros = map((4, 8, 16)) do n
        t, c = solve_transiente_1D(malha, 0, 1, u0, 1.0, n)
        @test c[:, 1] ≈ u0.(x)
        @test (first(t), last(t), size(c)) == (0, 1, (ne - 1, n + 1))
        maximum(abs.(c[:, end] .- exp(-1) .* u0.(x)))
    end
    @test all(3.9 .< erros[1:2] ./ erros[2:3] .< 4.1)
end
