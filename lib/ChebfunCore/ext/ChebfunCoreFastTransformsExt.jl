module ChebfunCoreFastTransformsExt

using ChebfunCore
import FastTransforms
using PrecompileTools: @setup_workload, @compile_workload

# Compile after FastTransforms has extended the shared numerical generics.
# Core's initializer can still observe FFTW before loading the dependency.
@setup_workload begin
    ChebfunCore._basis_backend[] = FastTransforms
    ChebfunCore.FFTW.set_num_threads(1)
    FastTransforms.ft_set_num_threads(1)
    vals = reshape([1.0, 0.0, -1.0], :, 1)
    @compile_workload begin
        for v in (vec(vals), hcat(vals, reverse(vals)),
                  complex.(vals, reverse(vals)), Float32.(vals))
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
        c = collect(1.0:8.0)
        cheb2leg(c)
        leg2cheb(c, "norm", "transpose")
        ultra2ultra(c, 0.5, 1.0)
        jac2jac(c, 0.25, 0.75, 0.4, 0.7)
        cheb2jac(c, 0.25, 0.75)
        jac2cheb(c, 0.25, 0.75)
    end
end

end
