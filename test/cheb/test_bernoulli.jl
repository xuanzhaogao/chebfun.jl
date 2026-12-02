# Port of tests/cheb/test_bernoulli.m.
using Chebfun, Test

@testset "bernoulli" begin
    @test size(cheb.bernoulli(4), 2) == 5
end
