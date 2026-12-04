# Port of tests/chebop/test_eigs_system.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebop/eigs_system" begin
    # Eigenvalue test, inspired by Maxwell's equation. The eigenvalues are
    # computed first on a global domain, then on a piecewise domain.
    # NOTE: This was taken chebop_systemeig in the V4 tests.
    # NOTE: We compare ABS values to avoid confusions over ordering of complex
    # values.
    pref = cheboppref()

    lamCorrect = [0
                  -0.5 + sqrt(3) / 2 * 1im
                  -0.5 - sqrt(3) / 2 * 1im
                  -0.5 + sqrt(15) / 2 * 1im
                  -0.5 - sqrt(15) / 2 * 1im]

    err = zeros(4)
    ## Smooth domain
    d = [0, pi]
    A = chebop((x, u, v) -> [-u + diff(v); diff(u)], d)
    A.lbc = (u, v) -> u
    A.rbc = (u, v) -> u
    V, D = eigs(A, 5, pref; nargout = 2)
    lam = diag(D)
    lam = abs.(lam)
    lamCorrect = abs.(lamCorrect)
    # MATLAB: AV = []; AV = [AV, A(V(:, vCounter))]
    AV = nothing
    for vCounter in 1:size(V, 2)
        AVk = A(V(:, vCounter))
        AV = AV === nothing ? AVk : [AV AVk]
    end
    err[1] = norm(lam - lamCorrect, Inf)
    err[2] = norm(AV - V * D)
    ## Piecewise domain
    A.domain = [0, pi / 2, pi]
    V, D = eigs(A, 5, pref; nargout = 2)
    lam_pw = diag(D)
    lam_pw = abs.(lam_pw)
    AV = nothing
    for vCounter in 1:size(V, 2)
        AVk = A(V(:, vCounter))
        AV = AV === nothing ? AVk : [AV AVk]
    end
    err[3] = norm(lam_pw - lamCorrect, Inf)
    err[4] = norm(AV - V * D)
    ##

    for k in 1:4
        @test err[k] < 1e-9
    end
end
