module ChebfunFastTransformsExt

using Chebfun, LinearAlgebra
using PrecompileTools: @setup_workload, @compile_workload
import FastTransforms

# Cache methods shared by several Chebfun packages after all packages and
# FastTransforms have installed their methods.
@setup_workload begin
    # Linearization needs the two-argument derivative after all packages load.
    precompile(diff, (ChebFun, Int))

    # Mapped fits and periodic roots select storage from the initial batch.
    C = Chebfun.ChebfunCore
    legacy_args = (Any, typeof(C.ApproximationOptions()), Float64, Float64,
                   C.MStruct, C.MStruct, Val{nothing}, Bool, Bool)
    precompile(C._chebtech_legacy_fit, (Type{C.ChebTech1}, legacy_args..., Nothing))
    precompile(C._chebtech_legacy_fit, (Type{C.ChebTech2}, legacy_args..., Nothing))
    # Dense ODE output uses the legacy callback form of standardCheck.
    precompile(C._chebtech_legacy_fit, (Type{C.ChebTech2}, legacy_args...,
                                       Tuple{Nothing,typeof(C.standardCheck)}))

    @compile_workload begin
        # Exercise variable-coefficient linearization with the full method table.
        chebop((x, u) -> diff(u, 2) + x*u, [-1, 1], "dirichlet") \ 1
        rhs = (t, y) -> [y[2], (1 - y[1]^2)*y[2] - y[1]]
        chebfun_ode45(rhs, [0, 1], [2, 0])
        chebfun_ode45(rhs, [0, 1], [2, 0], Chebfun.odeset("RelTol", 1e-10, "AbsTol", 1e-12))
        d = [-1.0, 0.0, 1.0]
        e = [-1.0, 0.25, 1.0]
        f = chebfun(cos, d)
        A = hcat(f, chebfun(sin, e), chebfun(exp, d))
        svd(A)
        # These operations reenter the adaptive fit with mapped or custom sampling.
        chebfun(t -> [sin(t), cos(t)], 17)
        chebfun(t -> exp(t) / ((1+t)^0.25 * (1-t)^0.5), "exps", [-0.25, -0.5])
        chebfun(t -> exp(-t^2), [-Inf, Inf])
        chebfun(t -> inv(1+t)^2, [0, Inf])
        exp(f)
        compose(f, (a, b) -> cos(a*b), f)
        roots(chebfun(t -> cospi(32t) + 0.1sinpi(9t), "trig"))
        chebpade(chebfun(t -> exp(sin(3t))), 4, 2; nargout=3)
        chebfun3((x, y, z) -> cos(3x*y*z) + exp(x+y-z), "classic")
        spherefun((x, y, z) -> cos(7x*y) + exp(3z*x))
        spherefun_poisson(spherefun((x, y, z) -> x*z), 0, 8)
        ballfun((x, y, z) -> cos(3x*y*z) + exp(2z), [5, 8, 8])
    end
end

end
