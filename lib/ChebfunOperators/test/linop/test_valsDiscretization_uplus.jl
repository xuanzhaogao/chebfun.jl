# Port of the identity operation in @valsDiscretization/uplus.m.
using ChebfunCore, Chebfun1D, ChebfunOperators, Test

@testset "linop/valsDiscretization_uplus" begin
    dom = [-1, 1]
    source = linop(operatorBlock_diff(dom))
    disc = chebcolloc2(source, 8, dom)
    @test +disc === disc
    @test uplus(disc) === disc
end
