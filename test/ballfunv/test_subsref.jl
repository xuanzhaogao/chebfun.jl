using Chebfun, Test

@testset "ballfunv subsref" begin
    f = ballfun(1)
    v = ballfunv(f, 2f, 3f)
    @test Chebfun.subsref(v, "()", 2) === v(2)
    @test Chebfun.subsref(v, ".", "components") === get(v, "components")
    @test_throws Chebfun.ChebfunError Chebfun.subsref(v, "{}")
    @test isempty(Chebfun.subsref(ballfunv(), "()", 1))
end
