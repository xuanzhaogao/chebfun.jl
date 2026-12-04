# Port of tests/chebop/test_eigs_orrsom.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebop/eigs_orrsom" begin
    # Orr-Sommerfeld eigenvalues
    # Toby Driscoll and Nick Trefethen, October 2010

    # TODO: These eigenvalues aren't as accurate as they should be.
    # It's not reliable as a test.

    pref = cheboppref()
    pref.bvpTol = 1e-9

    Re = 5772.22               # Reynolds number
    alph = 1                   # longitudinal Fourier parameter

    A = chebop((x, u) -> (diff(u, 4) - 2 * alph^2 * diff(u, 2) + alph^4 * u) / Re -
                         2im * alph * u - 1im * alph * (1 - x .^ 2) .* (diff(u, 2) - alph^2 * u),
               [-1, 1])
    B = chebop((x, u) -> diff(u, 2) - u, [-1, 1])
    A.lbc = u -> [u; diff(u)]
    A.rbc = u -> [u; diff(u)]

    discType = [chebcolloc2, ultraS, chebcolloc1]

    tol = 5e-6

    for disc in 1:3
        pref.discretization = discType[disc]
        V, D = eigs(A, B, 20, "LR", pref; nargout = 2)
        e = diag(D)
        e = e[.!(abs.(e) .> 1e5)]
        ignored, idx = findmax(real.(e))
        e_crit = e[idx]

        e_crit_v4 = -0.000078029804093 - 0.261565915010080im
        err = abs(e_crit - e_crit_v4)
        @test err < tol

        # If we had to remove some entries, then there were spurious eigenvalues..
        @test length(e) == 20
    end
end
