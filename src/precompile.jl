# Use short numerical problems to cache the shared constructor, arithmetic,
# and solver paths. Keep the workload independent of plotting extensions.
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

            chebtech1(cos)
            trigtech(cospi)
            singfun(sqrt ∘ (t -> 1 + t), MStruct(exponents = [0.5, 0.0]))

            N = chebop(u -> diff(u, 2), dom, "dirichlet")
            N \ (-2)

            g = chebfun2((x, y) -> cos(x * y))
            sum2(g)
            g(0.2, 0.4)
            chebfun3((x, y, z) -> x + y * z)
            s = spherefun((x, y, z) -> z)
            s(0.0, 0.0, 1.0)
        end
    end
end
