# Cache the small constructor and numerical paths used by this package.
@setup_workload begin
    let dom = [-1, 1], mapped = [0.0, 2.0]
        t = linspace(-1, 1, 33)
        θ = (2pi / 32) .* collect(0:31)
        @compile_workload begin
            x = chebfun(identity, dom)
            chebfun(cos, mapped)
            chebfun(t -> [sin(t), cos(t)], 17)
            chebfun(t -> abs(t - 0.125), [-1.0, 0.0, 1.0], "splitting", "on")
            chebfun(t -> exp(-t^2), [-Inf, Inf])
            periodic = chebfun(cospi, "trig")
            p = x.^2 - 0.25
            f = exp(x) .* p
            sin(x)
            f ./ (2 + p)
            sum(f)
            diff(f)(0.5)
            cumsum(f)
            roots(f)
            roots(periodic)
            max(f, x)
            maximum(f)
            norm(f)
            singfun(sqrt ∘ (t -> 1 + t), MStruct(exponents = [0.5, 0.0]))

            A = hcat(chebfun(cos, [-1.0, 0.0, 1.0]), sin(x), p)
            qr(A; nargout = 2)

            aaa(exp.(sin.(t)), t, "tol", 1e-10; nargout = 5)
            aaatrig(exp.(cos.(θ)), θ, "odd", "tol", 1e-10; nargout = 5)
            r = chebfun(t -> exp(sin(3t)))
            ratinterp(r, 3, 2, nothing, "type2"; nargout = 3)
        end
    end
end
