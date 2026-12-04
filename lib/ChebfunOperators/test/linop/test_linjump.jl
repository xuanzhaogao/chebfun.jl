# Port of tests/linop/test_linjump.m
# Test jump condition in an ODE.
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "linop/linjump" begin
    tol = 1e-8

    solver = (chebcolloc2, chebcolloc1, ultraS)
    kind = [2, 1, 2]
    err = zeros(3, 6)

    for k in eachindex(solver)
        domain = [0, 0.3, 1]
        Z, I, D, C = linop_primitiveOperators(domain)
        z, e, s = linop_primitiveFunctionals(domain)
        j = functionalBlock_jumpAt(domain)

        # ODE:
        A = linop([D^2 I; -D D^2+I])

        # Add constraints:
        A = addConstraint(A, [e(0) z], -1)
        A = addConstraint(A, [e(1) z], 0)
        A = addConstraint(A, [z e(0)], 0)
        A = addConstraint(A, [z e(1)], 1)
        A = addContinuity(A, [j(0.3, 1) z], 2)
        A = addContinuity(A, [z j(0.3, 1)], 0)
        A = addContinuity(A, [j(0.3, 0) z], 0)
        A = addContinuity(A, [z j(0.3, 0)], 1)

        x = chebfun("x", domain, "chebkind", kind[k])
        prefs = cheboppref()
        prefs.discretization = solver[k]
        u = linsolve(A, [x; 0 * x], prefs)

        #%
        # jumps
        J = functionalBlock_jump(0.3, domain, 0)
        err[k, 1] = abs(J * u[2] - 1)
        err[k, 2] = abs(J * (D * u[1]) - 2)

        #%
        # BCs
        err[k, 3] = abs(feval(u[1], 0) + 1)
        err[k, 4] = abs(feval(u[2], 1) - 1)

        #%
        # ODEs
        res = D^2 * u[1] + u[2] - x
        if res.funs[1] isa DeltaFun
            res.funs[1] = res.funs[1].funPart
        end
        if res.funs[2] isa DeltaFun
            res.funs[2] = res.funs[2].funPart
        end
        err[k, 5] = norm(res)

        res = -D * u[1] + D^2 * u[2] + u[2]
        if res.funs[1] isa DeltaFun
            res.funs[1] = res.funs[1].funPart
        end
        if res.funs[2] isa DeltaFun
            res.funs[2] = res.funs[2].funPart
        end
        err[k, 6] = norm(res)
    end

    @test all(err .< tol)
end
