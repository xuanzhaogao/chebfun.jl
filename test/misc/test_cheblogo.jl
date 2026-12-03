using Chebfun, Test

@testset "misc/cheblogo" begin
    f = cheblogo(; nargout = 1)
    @test f isa ChebFun && Chebfun.domain(f)[[1, end]] == [-1, 0.957]
    @test length(f) == 11
end
