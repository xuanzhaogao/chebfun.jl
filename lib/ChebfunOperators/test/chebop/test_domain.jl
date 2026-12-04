# Port of tests/chebop/test_domain.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebop/domain" begin
    # Ensure that we can both pass row and column vectors to CHEBOP
    # (MATLAB: the domain must be a row vector; a column vector dom' is an
    # error.  Julia domains are Vectors; the analogue of the MATLAB column
    # vector used here is an n x 1 Matrix.)

    ## Setup
    dom = [0, 2]
    domCol = reshape(dom, :, 1)   # MATLAB dom'

    ## Column vector passed to constructor -- should give an error
    err = try
        chebop(u -> diff(u, 2) + u, domCol)
        nothing
    catch e
        e
    end
    @test err isa ChebfunError && err.identifier == "CHEBOP:CHEBOP:domain"

    ## Column vector set after construction -- should give an error
    N = chebop(u -> diff(u, 2) + u)
    err = try
        N.domain = domCol
        nothing
    catch e
        e
    end
    @test err isa ChebfunError && err.identifier == "CHEBOP:SET:domain"

    ## Row vector passed to constructor -- should be OK
    N = chebop(u -> diff(u, 2) + u, dom)
    N.bc = 0
    u1 = N \ 1

    ## Row vector set after construction -- should be OK
    N = chebop(u -> diff(u, 2) + u)
    N.domain = dom
    N.bc = 0
    u2 = N \ 1

    ## Check that both allowed approaches give the same solution
    @test norm(u1 - u2) == 0
end
