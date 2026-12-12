"""
    solve_transiente_1D(malha, α, β, c0, T, passos; U=0)

Resolve ct + (U*c)x - (α*cx)x + β*c = 0 em uma malha 1D com Dirichlet homogêneo. Os coeficientes espaciais aceitam números oufunções de x. 
A função inicial é interpolada nos nós livres. Retorna os tempos e uma matriz com os graus de liberdade nas linhas e os tempos nas colunas.
OBS: usamos c para representar a concentração e U para representar a Advecção, seguindo uma notação que já tinhamos feito. 
"""
function solve_transiente_1D(malha::Malha, α, β, c0, T::Real, passos::Integer;
    U=0)
    malha.n_dim == 1 || throw(ArgumentError("A malha deve ser unidimensional"))
    isfinite(T) && T > 0 || throw(ArgumentError("T deve ser finito e positivo"))
    passos > 0 || throw(ArgumentError("O número de passos deve ser positivo"))
    tempos = range(0, T; length=passos + 1)
    meio_passo = step(tempos) / 2
    M = montaK_geral(malha, q -> q.u * q.v)
    difusao_reacao = forma_poisson(α, β)
    K = montaK_geral(malha, q ->
        difusao_reacao(q) - valor_coeficiente(U, q.x) * q.u * only(q.∇v))
    esquerda = lu(M + meio_passo * K)
    direita = M - meio_passo * K
    a = zeros(malha.neq, length(tempos))
    for (i, eq) in enumerate(malha.EQ)
        if eq <= malha.neq
            a[eq, 1] = c0(malha.coords[1][i])
        end
    end
    for n in 1:passos
        a[:, n+1] = esquerda \ (direita * view(a, :, n))
    end
    return tempos, a
end
