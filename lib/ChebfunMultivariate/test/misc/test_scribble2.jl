using ChebfunCore, Chebfun1D, ChebfunOperators, ChebfunMultivariate, Test, LinearAlgebra

@testset "misc/scribble2" begin
    f = scribble2("A")
    @test f isa ChebFun2
    @test rank(scribble2("A", 2)) == 2

    S = ChebfunMultivariate._scribble2_bitmap("HAPPY BIRTHDAY LNT!")  # MATLAB's bitmap
    @test size(S) == (68, 309) && sum(S) == 780
    @test_throws ChebfunError scribble2("A.")
end
