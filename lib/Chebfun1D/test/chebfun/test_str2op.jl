import SpecialFunctions
using ChebfunCore, Chebfun1D, Test

@testset "chebfun/str2op elementary and special functions" begin
    # R2025a scalar results at x = 0.25. Keep discontinuous expressions out of
    # the constructor comparisons so these tests only exercise name resolution.
    for (expr, expected, smooth) in (
            ("sin(x)+cos(x)+tan(x)", 1.4716583021862037, true),
            ("sec(x)+csc(x)+cot(x)", 8.9903748898513971, true),
            ("asin(x)+acos(x)+atan(x)+acot(x)", 3.1415926535897931, true),
            ("sinh(x)+cosh(x)+tanh(x)+sech(x)+csch(x)+coth(x)", 10.540111036607263, true),
            ("asinh(x)+acosh(1+x)+atanh(x)+acoth(1+x)+asech(x)+acsch(x)",
             6.4527883588149759, true),
            ("sind(x)+cosd(x)+tand(x)+secd(x)+cscd(x)+cotd(x)", 460.37423554410219, true),
            ("asind(x)+acosd(x)+atand(x)+acotd(x)+asecd(x+1)+acscd(x+1)", 270.0, true),
            ("exp(x)+expm1(x)+log(x)+log1p(x)+log2(x)+log10(x)", -2.1971599677581604, true),
            ("reallog(x)+realsqrt(x)+realpow(x,2)+pow2(x)+nextpow2(x)", -1.6345872461171695, false),
            ("nthroot(x-1,3)", -0.90856029641606983, true),
            ("sqrt(-x)+log(-x)+log2(-x)+log10(-x)+acos(1+x)+asin(1+x)",
             -2.4175580256529567 + 9.5383291492588285im, true),
            ("erf(x)+erfc(x/2)+erfcx(x)", 1.9063567330978999, true),
            ("erfinv(x)+erfcinv(x/2)", 1.3100990950814613, true),
            ("gamma(x+1)+gammaln(x+1)", 0.80813064063366391, true),
            ("besselj(1,x)+bessely(1,x)+besseli(1,x)+besselk(1,x)+besselh(1,x)",
             1.4169518087163506 - 2.7041052293152825im, true),
            ("besselj(1,x,1)+bessely(1,x,1)+besseli(1,x,1)+besselk(1,x,1)+besselh(1,2,x,1)",
             1.7804739349451704 + 2.6507256641363428im, true),
            ("airy(x)+airy(3,x)+airy(0,x,1)", 1.0774924291725525, true),
            ("airy(0,-x,1)", 0.41727155055019116 - 0.034853345629453109im, true),
            ("airy(1,-x,1)", -0.24553416687647664 + 0.020508676354048017im, true),
            ("ellipj(x,0.5)+ellipke(x)", 1.9319100257824575, true),
            ("abs(x-1)+sign(x-1)+heaviside(x)", 0.75, true),
            ("angle(complex(-1,x))+real(conj(complex(x,1)))+imag(complex(0,x))",
             3.3966139904629289, true),
            ("atan2(x,-1)+atan2d(x,-1)+hypot(x,1)", 169.89114692894086, true),
            ("floor(x)+ceil(x)+fix(x-1)+round(-2*x)+mod(-1,x+1)+rem(-1,x+1)", -0.75, false),
            ("nchoosek(4*x+3,2)", 6.0, false),
            ("power(x,2)+sinc(x)", 0.96281631615710606, true))
        @testset "$expr" begin
            tol = 16 * eps() * max(1, abs(expected))
            @test abs(chebfun_str2op(expr)(0.25) - expected) < tol
            if smooth
                @test abs(chebfun(expr, [0.2, 0.3])(0.25) - expected) < tol
            end
        end
    end

    @test chebfun_str2op("erf.(x)")([0.25, 0.5]) == Chebfun1D.merf.([0.25, 0.5])
    @test chebfun_str2op("gamma(5)") == 24
    @test_throws DomainError chebfun_str2op("nthroot(x-1,2)")(0.25)

    @testset "Bessel orders" begin
        expected = [0.98443592929585277 0.12402597732272692]  # R2025a
        tol = 16 * eps()
        @test size(chebfun_str2op("besselj([0 1],x)")(0.25)) == (1, 2)
        @test size(chebfun_str2op("besselj([0; 1],x)")(0.25)) == (2,)
        f = chebfun("besselj([0 1],x)", [0.2, 0.3], "vectorize")
        @test norm(f(0.25) - expected, Inf) < tol
    end

    @testset "Scalar rounding and remainders" begin
        for name in ("mod", "rem")
            op = chebfun_str2op("$name(x,0.1)")
            @test op(0.3) == 0
            @test op(-0.3) == 0
            @test op(nextfloat(0.3, 2)) == 8.3266726846886741e-17
            @test chebfun_str2op("$name(x,1)")(prevfloat(3.0)) == 0.99999999999999956
        end
        @test chebfun_str2op("mod(x,0)")(0.3) == 0.3
        @test isnan(chebfun_str2op("rem(x,0)")(0.3))
        @test chebfun_str2op("round(complex(x,x),1)")(0.25) == 0.3 + 0.3im
        # Binary pow2 follows the port's f .* 2.^e convention.
        @test chebfun_str2op("pow2(3,x)")(0.25) == 3.5676213450081633
        @test chebfun_str2op("pow2([3 4],x)")(0.25) == [3.5676213450081633 4.756828460010884]
    end

    x = chebfun("x", [0.2, 0.3])
    for (expr, expected) in (
            ("log2(x)+log10(x)", log2(x) + log10(x)),
            ("pow2(3,x)", 3 .* pow2(x)),
            ("mod(x,0.1)+rem(x,0.1)", mod(x, 0.1) + rem(x, 0.1)),
            ("erf(x)+erfc(x/2)", SpecialFunctions.erf(x) + SpecialFunctions.erfc(x/2)),
            ("besselj(1,x)+airy(3,x)", SpecialFunctions.besselj(1, x) + airy(3, x)),
            ("ellipj(x,0.5)+ellipke(x)", ellipj(x, 0.5) + ellipke(x)))
        @test norm(chebfun_str2op(expr)(x) - expected, Inf) == 0
    end
end
