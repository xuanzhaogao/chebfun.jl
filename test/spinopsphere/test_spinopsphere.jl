# Port of tests/spinopsphere/test_spinopsphere.m.
using Chebfun, Test

@testset "spinopsphere/constructor" begin
    # needs spherefun
    @test_broken begin
        S = spinopsphere("GL")
        N = S.nonlin
        u = [1.0 2.0im; 3.0im 4.0]
        # Julia closures lack the source strings checked by MATLAB.
        N(u) == u - (1 + 1.5im) * u .* abs.(u).^2
    end

    tspan = [0, 1]
    S = spinopsphere(tspan)
    @test vec(S.tspan) == tspan
end
