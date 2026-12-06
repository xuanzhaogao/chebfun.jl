module ChebfunCoreFastTransformsExt

using ChebfunCore
import FastTransforms
using PrecompileTools: @setup_workload, @compile_workload

# Compile after FastTransforms has extended the shared numerical generics.
# Core's initializer can still observe FFTW before loading the dependency.
@setup_workload begin
    ChebfunCore._basis_backend[] = FastTransforms
    FastTransforms.ft_set_num_threads(1)
    vals = reshape([1.0, 0.0, -1.0], :, 1)
    @compile_workload begin
        for v in (vec(vals), hcat(vals, reverse(vals)), complex.(vals, reverse(vals)))
            ChebfunCore.vals2coeffs(ChebTech1, v)
            ChebfunCore.coeffs2vals(ChebTech1, v)
            for kind in 1:4
                chebfun_dct(v, kind)
                chebfun_idct(v, kind)
                chebfun_dst(v, kind)
                chebfun_idst(v, kind)
            end
        end
        ChebfunCore.vals2coeffs(ChebTech2, vals)
        ChebfunCore.coeffs2vals(ChebTech2, vals)
        feval(ChebTech2(vals), 0.25)
        x = collect(range(-1.0, 1.0; length=32))
        c = [1.0, 2.0, 3.0, 0.0, 1.0, 0.0, 1.0, 2.0, 0.0]
        for family in (Chebyshev1, Chebyshev2)
            f = from_coefficients(family, c)
            g = from_values(family, hcat(c, c))
            f(x[1])
            g(x[1])
            f(x)
            evaluate!(Matrix{Float64}(undef, length(x), 2), g, x)
            samplevalues(g)
            a = approximate(family, sin)
            a + a
            a - 0.25
            2 * a
            a / 2
            a .* a
            diff(f)
            cumsum(g)
            sum(f)
            sum(g)
            ChebfunCore.norm(g)
            roots(a)
            findmax(f)

            z = from_values(family, complex.(c, reverse(c)))
            samplevalues(z)
            z(x)
        end
        approximate(Chebyshev2, sin; value_type=Float32)
        # Exercise the scalar fit and the complex batched transform after
        # FastTransforms has installed its methods.
        periodic = approximate(FourierSeries, cospi)
        samplevalues(periodic)
        periodic([0.125, 0.25])
        trigtech(cospi)
        mixed = from_values(FourierSeries, ComplexF32[1 im; 0 1; -1 -im; 0 -1])
        samplevalues(mixed)
        mixed(Float32[0.125, 0.25])

        a = approximate(Chebyshev2, cos; value_type=Float64)
        a ./ (2 + a)
        chebtech2(cos)
        chebpts(17, 1; nargout=2)
        jacpts(256, 0.25, 0.75; nargout=2)
        hermpts(200; nargout=2)
        lagpts(32; nargout=2)
        # The default Riemann–Hilbert branch starts at 3,000 nodes.
        lagpts(3000; nargout=2)
        quadrature(JacobiGrid(0.25, 0.75), 42)
        diffmat(17)
        diffmat(16, 2, "periodic", [-1, 1])
        chop_index(zeros(17))
        barycentric!(Vector{Float64}(undef, 3), [-0.8, 0.0, 0.5],
                     [1.0, 0.0, 1.0], [-1.0, 0.0, 1.0], [0.5, -1.0, 0.5])
        c = collect(1.0:8.0)
        cheb2leg(c)
        leg2cheb(c, "norm", "transpose")
        ultra2ultra(c, 0.5, 1.0)
        jac2jac(c, 0.25, 0.75, 0.4, 0.7)
        cheb2jac(c, 0.25, 0.75)
        jac2cheb(c, 0.25, 0.75)
        k = collect(0.0:31.0)
        u = cis.(k ./ 5)
        t = k .+ 0.1 .* sin.(k)
        chebfun_nufft(u, t, 1)
        chebfun_nufft(u, t ./ length(t), 2)
    end
end

end
