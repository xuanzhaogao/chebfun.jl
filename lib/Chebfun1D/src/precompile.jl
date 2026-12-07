# Cache the small constructor and numerical paths used by this package.
@setup_workload begin
    let dom = [-1, 1], mapped = [0.0, 2.0]
        t = linspace(-1, 1, 33)
        θ = (2pi / 32) .* collect(0:31)
        x = chebfun(identity, dom)
        @compile_workload begin
            chebfun(t -> sin(5t))
            chebfun(t -> exp(t), [0, 1])
            chebfun(cos, mapped)
            chebfun(t -> abs(t - 0.2), dom, "splitting", "on")
            chebfun(t -> inv(1 + t)^2, [0, Inf])
            chebfun(t -> exp(-t^2), [-Inf, Inf])
            p = x.^2 - 0.25
            f = exp(x) .* p
            sin(x)
            sum(f)
            diff(f)(0.5)
            cumsum(f)
            roots(f)
            roots(chebfun(t -> cospi(32t) + 0.1sinpi(9t), "trig"))
            max(f, x)
            maximum(f)
            norm(f)
            singfun(sqrt ∘ (t -> 1 + t), MStruct(exponents = [0.5, 0.0]))
            A = hcat(chebfun(cos, [-1.0, 0.0, 1.0]), sin(x), p)
            qr(A; nargout = 2)
            piecewise = chebfun(cos, [-1.0, 0.0, 1.0])
            exp(piecewise)
            compose(piecewise, (a, b) -> cos(a*b), piecewise)
            aaatrig(exp.(cos.(θ)), θ, "odd", "tol", 1e-10; nargout = 5)
            f ./ (2 + p)
            minimax(f, 8)
            chebpade(f, 4, 2; nargout=3)
        end

        # Compile the local entry points without collecting every dispatched
        # array operation from the setup and numerical subroutines.
        chebfun(t -> [sin(t), cos(t)], 17)
        ratinterp(chebfun(t -> exp(sin(3t))), 3, 2, nothing, "type2"; nargout = 3)
        aaa(exp.(sin.(t)), t, "tol", 1e-10; nargout = 5)
    end
end
