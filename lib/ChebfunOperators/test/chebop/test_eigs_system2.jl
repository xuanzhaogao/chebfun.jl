# Port of tests/chebop/test_eigs_system2.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebop/eigs_system2" begin
    # Eigenvalue test, inspired by Maxwell's equation. The eigenvalues are
    # computed first on a global domain, then on a piecewise domain.
    # NOTE: This test tries solving the same problem as test_eigs_system, but using
    # the CHEBMATRIX notation for describing the coupled system of ODEs.
    # NOTE: This was taken chebop_systemeig in the V4 tests.
    # NOTE: We compare ABS values to avoid confusions over ordering of complex
    # values.
    pref = cheboppref()

    lamCorrect = [0
                  -0.5 + sqrt(3) / 2 * 1im
                  -0.5 - sqrt(3) / 2 * 1im
                  -0.5 + sqrt(15) / 2 * 1im
                  -0.5 - sqrt(15) / 2 * 1im]

    # MATLAB: AV = []; for vCounter = 1:size(V, 2), AV = [AV, A(V(:, vCounter))]; end
    applyColumns = (A, V) -> begin
        AV = nothing
        for vCounter in 1:size(V, 2)
            AVk = A(V(:, vCounter))
            AV = AV === nothing ? AVk : [AV AVk]
        end
        AV
    end

    err = zeros(6)
    ## Smooth domain
    d = [0, pi]
    A = chebop((x, u) -> [-u[1] + diff(u[2]); diff(u[1])], d)
    A.lbc = u -> u[1]
    A.rbc = u -> u[1]
    V, D = eigs(A, 5, pref; nargout = 2)
    lam = diag(D)
    lam = abs.(lam)
    lamCorrect = abs.(lamCorrect)
    AV = applyColumns(A, V)
    err[1] = norm(lam - lamCorrect, Inf)
    err[2] = norm(AV - V * D)
    ## Piecewise domain
    A.domain = [0, pi / 2, pi]
    V, D = eigs(A, 5, pref; nargout = 2)
    lam_pw = diag(D)
    lam_pw = abs.(lam_pw)
    AV = applyColumns(A, V)
    err[3] = norm(lam_pw - lamCorrect, Inf)
    err[4] = norm(AV - V * D)
    ## Smooth domain again, but not including x in the argument list A.op.
    d = [0, pi]
    A = chebop(u -> [-u[1] + diff(u[2]); diff(u[1])], d)
    A.lbc = u -> u[1]
    A.rbc = u -> u[1]
    # Let's change the discretization, just for fun:
    pref.discretization = chebcolloc1
    V, D = eigs(A, 5, pref; nargout = 2)
    lam = diag(D)
    lam = abs.(lam)
    lamCorrect = abs.(lamCorrect)
    AV = applyColumns(A, V)
    err[5] = norm(lam - lamCorrect, Inf)
    err[6] = norm(AV - V * D)

    ##

    for k in 1:6
        @test err[k] < 1e-9
    end
end
