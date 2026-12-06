# Cache the small constructor and numerical paths used by this package.
@setup_workload begin
    let dom = [-1, 1], mapped = [0.0, 2.0]
        t = linspace(-1, 1, 33)
        θ = (2pi / 32) .* collect(0:31)
        x = chebfun(identity, dom)
        @compile_workload begin
            chebfun(cos, mapped)
            p = x.^2 - 0.25
            f = exp(x) .* p
            sin(x)
            sum(f)
            diff(f)(0.5)
            cumsum(f)
            roots(f)
            max(f, x)
            maximum(f)
            norm(f)
            singfun(sqrt ∘ (t -> 1 + t), MStruct(exponents = [0.5, 0.0]))
            aaa(exp.(sin.(t)), t, "tol", 1e-10; nargout = 5)
            aaatrig(exp.(cos.(θ)), θ, "odd", "tol", 1e-10; nargout = 5)
        end

        # Compile the local entry points without collecting every dispatched
        # array operation from the setup and numerical subroutines.
        chebfun(t -> [sin(t), cos(t)], 17)
        p = x.^2 - 0.25
        exp(x) .* p ./ (2 + p)
        qr(hcat(chebfun(cos, [-1.0, 0.0, 1.0]), sin(x), p); nargout = 2)
        ratinterp(chebfun(t -> exp(sin(3t))), 3, 2, nothing, "type2"; nargout = 3)
        minimax(exp(x) .* p, 8)
    end
end
