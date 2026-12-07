module ChebfunFastTransformsExt

using Chebfun, LinearAlgebra
using PrecompileTools: @setup_workload, @compile_workload
import FastTransforms

# Cache methods shared by several Chebfun packages after all packages and
# FastTransforms have installed their methods.
@setup_workload begin
    # Linearization needs the two-argument derivative after all packages load.
    precompile(diff, (ChebFun, Int))

    @compile_workload begin
        # Exercise variable-coefficient linearization with the full method table.
        chebop((x, u) -> diff(u, 2) + x*u, [-1, 1], "dirichlet") \ 1
        d = [-1.0, 0.0, 1.0]
        e = [-1.0, 0.25, 1.0]
        A = hcat(chebfun(cos, d), chebfun(sin, e), chebfun(exp, d))
        qr(A; nargout = 2)
        chebfun3((x, y, z) -> cos(3x*y*z) + exp(x+y-z), "classic")
        spherefun((x, y, z) -> cos(7x*y) + exp(3z*x))
        spherefun_poisson(spherefun((x, y, z) -> x*z), 0, 8)
        ballfun((x, y, z) -> cos(3x*y*z) + exp(2z), [5, 8, 8])
    end
end

end
