# Port of tests/linop/test_linopAdjoint.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "linop/linopAdjoint" begin
    # Get preferences:
    pref = cheboppref()
    tol = pref.bvpTol

    #% Building blocks
    dom = [-1, 1]
    I = operatorBlock_eye(dom)
    D = operatorBlock_diff(dom)
    Z = operatorBlock_zeros(dom)
    x = chebfun("x", dom)
    c = sin(pi * x .^ 2)
    C = operatorBlock_mult(c)
    z = functionalBlock_zero(dom)
    E = functionalBlock_eval(dom)
    El = E(dom[1])
    Er = E(dom[end])

    #% Self-adjoint operator (dirichlet BCs): L*u = -u'' + sin(pi*x.^2).*u
    u = (x .- dom[1]) .* (x .- dom[end]) .* exp(x) # function that satisfies BCs
    nrm = norm(u)
    L = linop(-D^2 + C)
    L = addbc(L, El, 0)
    L = addbc(L, Er, 0)
    Ls, op, bcOpL, bcOpR, bcOpM = linopAdjoint(L, "bvp")
    # test action of operator and function handle
    @test norm(-diff(u, 2) + c .* u - Ls * u) < nrm * tol
    @test norm(-diff(u, 2) + c .* u - op(x, u)) < nrm * tol
    # test boundary conditions and functionals
    @test norm(Ls.constraint.functional * u) < nrm * tol
    @test feval(bcOpL(u), dom[1]) < nrm * tol
    @test feval(bcOpR(u), dom[end]) < nrm * tol
    @test bcOpM === nothing
    # check constraint values
    @test norm(Ls.constraint.values) == 0
    # check commutator
    @test abs((u' * (L * u))[1] - ((Ls * u)' * u)[1]) < nrm * tol

    #% Self-adjoint operator (periodic BCs): L*u = -u'' + sin(pi*x.^2).*u
    u = (x .- dom[1]) .* (x .- dom[end]) .* exp(x) # function that satisfies BCs
    nrm = norm(u)
    L = linop(-D^2 + C)
    Ls, op, bcOpL, bcOpR, bcOpM = linopAdjoint(L, "periodic")
    # test action of operator and function handle
    @test norm(-diff(u, 2) + c .* u - Ls * u) < nrm * tol
    @test norm(-diff(u, 2) + c .* u - op(x, u)) < nrm * tol
    # test boundary conditions and functionals
    @test isempty(Ls.constraint.functional)
    @test bcOpL === nothing
    @test bcOpR === nothing
    @test bcOpM == "periodic"
    # check constraint values
    @test isempty(Ls.constraint.values)
    # check commutator
    @test abs((u' * (L * u))[1] - ((Ls * u)' * u)[1]) < nrm * tol

    #% Operator with no BCs: L*u = u'
    u = exp(x) # test function for L
    v = (x .- dom[1]) .* (x .- dom[end]) .* exp(x) # test function for Ls
    nrm = norm(u) + norm(v)
    L = linop(D)
    Ls, op, bcOpL, bcOpR, bcOpM = linopAdjoint(L, "bvp")
    # test action of operator and function handle
    @test norm(-diff(v) - Ls * v) < nrm * tol
    @test norm(-diff(v) - op(x, v)) < nrm * tol
    # test boundary conditions and functionals
    @test norm(Ls.constraint.functional * v) < nrm * tol
    @test norm(feval(bcOpL(v), dom[1])) < nrm * tol
    @test norm(feval(bcOpR(v), dom[end])) < nrm * tol
    @test bcOpM === nothing
    # check constraint values
    @test norm(Ls.constraint.values) == 0
    # check commutator
    @test abs((v' * (L * u))[1] - ((Ls * v)' * u)[1]) < nrm * tol

    #% Block operator (IVP): L(u1,u2) = [ u1'+u2; u1+u2' ]
    u1 = (x .- dom[1]) .* exp(x); u2 = (x .- dom[1]) .* sin(x) # test functions for L
    v1 = (x .- dom[end]) .* exp(x); v2 = (x .- dom[end]) .* sin(x) # test functions for Ls
    nrm = norm(u1) + norm(u2) + norm(v1) + norm(v2)
    L = linop([D I; I D])
    L = addbc(L, [El z], 0)
    L = addbc(L, [z El], 0)
    Ls, op, bcOpL, bcOpR, bcOpM = linopAdjoint(L, "bvp")
    # test action of operator and function handle
    @test norm([-diff(v1) + v2; v1 - diff(v2)] - Ls * [v1; v2]) < nrm * tol
    @test norm([-diff(v1) + v2; v1 - diff(v2)] - op(x, v1, v2)) < nrm * tol
    # test boundary conditions and functionals
    @test norm(Ls.constraint.functional * [v1; v2]) < nrm * tol
    @test bcOpL === nothing
    @test norm(feval(bcOpR(v1, v2), dom[end])) < nrm * tol
    @test bcOpM === nothing
    # check constraint values
    @test norm(Ls.constraint.values) == 0
    # check commutator
    @test abs(([v1; v2]' * (L * [u1; u2]))[1] - ((Ls * [v1; v2])' * [u1; u2])[1]) < nrm * tol

    #% Block operator (FVP): L(u1,u2) = [ u1'-u2'; u1+u2' ]
    u1 = (x .- dom[end]) .* exp(x); u2 = (x .- dom[end]) .* sin(x) # test functions for L
    v1 = (x .- dom[1]) .* exp(x); v2 = (x .- dom[1]) .* sin(x) # test functions for Ls
    nrm = norm(u1) + norm(u2) + norm(v1) + norm(v2)
    L = linop([D -D; I D])
    L = addbc(L, [Er z], 0)
    L = addbc(L, [z Er], 0)
    Ls, op, bcOpL, bcOpR, bcOpM = linopAdjoint(L, "bvp")
    # test action of operator and function handle
    @test norm([-diff(v1) + v2; diff(v1) - diff(v2)] - Ls * [v1; v2]) < nrm * tol
    @test norm([-diff(v1) + v2; diff(v1) - diff(v2)] - op(x, v1, v2)) < nrm * tol
    # test boundary conditions and functionals
    @test norm(Ls.constraint.functional * [v1; v2]) < nrm * tol
    @test norm(feval(bcOpL(v1, v2), dom[1])) < nrm * tol
    @test bcOpR === nothing
    @test bcOpM === nothing
    # check constraint values
    @test norm(Ls.constraint.values) == 0
    # check commutator
    @test abs(([v1; v2]' * (L * [u1; u2]))[1] - ((Ls * [v1; v2])' * [u1; u2])[1]) < nrm * tol
end
