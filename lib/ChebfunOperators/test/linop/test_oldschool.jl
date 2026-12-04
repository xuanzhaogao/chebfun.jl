# Port of tests/linop/test_oldschool.m
# Test the 'old-school' linop syntaxes for ATAP compatibility.
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra
using ChebfunCore: eye

function _oldschool_doesNotCrash(fn)
    try
        fn()
        return true
    catch
        return false
    end
end

@testset "linop/oldschool" begin
    d = domain(-1, 1)

    pref = cheboppref()
    pref.discretization = chebcolloc2

    #% Just test whether these will execute.
    @test _oldschool_doesNotCrash(() -> diff(d))
    @test _oldschool_doesNotCrash(() -> eye(d))
    @test _oldschool_doesNotCrash(() -> diag(chebfun("x", d[[1, end]]), d))
    @test _oldschool_doesNotCrash(() -> cumsum(d))
    @test _oldschool_doesNotCrash(() -> sum(d))
    @test _oldschool_doesNotCrash(() -> feval(d, 0, "left"))
    @test _oldschool_doesNotCrash(() -> zeros(d))

    #% Test the feval-style instantiation syntax.
    D = diff(d)
    warning_off("CHEBFUN:LINOP:feval:deprecated")
    @test norm(D(8) - matrix(D, 8, pref)) < 2e-14
    warning_on("CHEBFUN:LINOP:feval:deprecated")

    #% Test boundary condition syntax
    A = D^2
    dummy1, dummy2, dummy3, A0 = matrix(A, 10, pref; nargout = 4)   # version with no BCs
    z, e, s, dif = linop_primitiveFunctionals(d[[1, end]])
    A = addConstraint(A, e(d[1]), 0)
    A = addConstraint(A, e(d[end]) * D, 0)
    A1 = matrix(A, 10, pref)   # first two rows hold BCs
    correct = copy(ChebfunOperators._cm_cell2mat(A0))
    correct[[1, end], :] = A1[1:2, :]  # classic row replacement
    warning_off("CHEBFUN:LINOP:feval:deprecated")
    Aold = feval(A, 12, "oldschool")
    warning_on("CHEBFUN:LINOP:feval:deprecated")
    @test norm(correct - Aold) < 2e-14
end
