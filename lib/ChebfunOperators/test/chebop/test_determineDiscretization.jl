# Port of tests/chebop/test_determineDiscretization.m
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra

@testset "chebop/determineDiscretization" begin
    # Test DETERMINEDISCRETIZATION method:
    pref = cheboppref()

    ## Test the VALUES/COEFFS syntax:

    # Test when values is passed with periodic boundary conditions:
    dom = [0, 2 * pi]
    N = chebop((x, u) -> diff(u, 2) + cos(u), dom)
    u0 = chebfun(0, dom)
    x = chebfun(x -> x, dom)
    L = linearize(N, u0, x)
    N.bc = "periodic"
    options = cheboppref()
    options.discretization = "values"
    out = determineDiscretization(N, length(L.domain), options)
    @test out.discretization === trigcolloc

    # Test when coeffs is passed with periodic boundary conditions:
    options.discretization = "coeffs"
    out = determineDiscretization(N, length(L.domain), options)
    @test out.discretization === trigspec

    # Test when values is passed with periodic boundary conditions and breakpoints:
    dom = [0, pi, 2 * pi]
    N = chebop((x, u) -> diff(u, 2) + cos(u), dom)
    u0 = chebfun(0, dom)
    x = chebfun(x -> x, dom)
    L = linearize(N, u0, x)
    options.discretization = "values"
    out = determineDiscretization(N, length(L.domain), options)
    @test out.discretization === chebcolloc2

    # Test when coeffs is passed with periodic boundary conditions and breakpoints:
    options.discretization = "coeffs"
    out = determineDiscretization(N, length(L.domain), options)
    @test out.discretization === ultraS

    # Test when values is passed with dirichlet boundary conditions:
    dom = [-1, 1]
    N = chebop((x, u) -> diff(u) + exp(u), dom)
    u0 = chebfun(0, dom)
    x = chebfun(x -> x, dom)
    L = linearize(N, u0, x)
    N.bc = "dirichlet"
    options.discretization = "values"
    out = determineDiscretization(N, length(L.domain), options)
    @test out.discretization === chebcolloc2

    # Test when coeffs is passed with dirichlet boundary conditions:
    options.discretization = "coeffs"
    out = determineDiscretization(N, length(L.domain), options)
    @test out.discretization === ultraS

    ## Test default:

    # Default with dirichlet:
    dom = [-1, 1]
    N = chebop((x, u) -> diff(u) + sin(u), dom)
    u0 = chebfun(0, dom)
    x = chebfun(x -> x, dom)
    L = linearize(N, u0, x)
    N.bc = "dirichlet"
    out = determineDiscretization(N, length(L.domain), pref)  # use pref
    @test out.discretization === chebcolloc2

    # Default with periodic:
    N.bc = "periodic"
    out = determineDiscretization(N, length(L.domain), pref)  # use pref
    @test out.discretization === trigcolloc

    ## Test CHEBCOLLOC1/ULTRAS:

    options.discretization = chebcolloc1
    out = determineDiscretization(N, length(L.domain), options)
    @test out.discretization === chebcolloc1

    options.discretization = ultraS
    out = determineDiscretization(N, length(L.domain), options)
    @test out.discretization === ultraS

    ## Test a discontinuous RHS:

    # Zero boundary condition at the left:
    dom = [-1, 1]
    L = chebop(dom)
    L.op = (x, u) -> diff(u) + 2 * u
    L.lbc = u -> u - 0
    rhs = chebfun(x -> abs(x), "splitting", "on")
    lengthDom = max(length(L.domain), length(rhs.domain))
    out = determineDiscretization(L, lengthDom, pref)
    @test out.discretization === chebcolloc2

    # Periodic boundary condition. The rhs is discontinuous so it should use
    # CHEBCOLLOC2:
    L.bc = "periodic"
    out = determineDiscretization(L, lengthDom, pref)
    @test out.discretization === chebcolloc2
end
