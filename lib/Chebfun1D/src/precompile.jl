# Cache the small constructor and numerical paths used by this package.
@setup_workload begin
    let dom = [-1, 1], mapped = [0.0, 2.0]
        @compile_workload begin
            x = chebfun(identity, dom)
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
        end
    end

    # Cache the quotient's entry point without tracing generic array and
    # constructor dispatch a second time.
    precompile(rdivide, (ChebFun, ChebFun))
end
