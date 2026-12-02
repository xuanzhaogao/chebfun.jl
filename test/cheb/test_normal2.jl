# Port of tests/cheb/test_normal2.m.
using Chebfun, Test
using Chebfun: ChebfunError

@testset "normal2" begin
    tol = chebfunpref().cheb2Prefs.chebfun2eps

    # Indefinite and nonsymmetric covariance matrices.
    for Sigma in ([1 2; 2 1], [3 1; 2 3])
        @test try
            cheb.normal2([0, 0], Sigma)
            false
        catch err
            err isa ChebfunError &&
                lowercase(err.identifier) == "cheb:normal2:covariance:nonsymposdef"
        end
    end

    p = cheb.normal2([2, 6], [4 -1.2; -1.2 4])
    @test abs(sum2(p) - 1) < 1000*tol
end
