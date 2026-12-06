module ChebfunCoreFastTransformsExt

using ChebfunCore
import FastTransforms
using PrecompileTools: @setup_workload, @compile_workload

# Compile after FastTransforms has extended the shared numerical generics.
# Core's initializer can still observe FFTW before loading the dependency.
@setup_workload begin
    ChebfunCore._basis_backend[] = FastTransforms
    FastTransforms.ft_set_num_threads(1)
    @compile_workload begin
        # FastTransforms extends shared generics used by these paths.
        jacpts(256, 0.25, 0.75; nargout=2)
        roots(trigtech(t -> cospi(5t) + 0.125, nothing, MStruct()))
        x = chebpts(17)
        ChebfunCore.qr(chebtech2(hcat(cos.(x), sin.(x))); nargout=2)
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
