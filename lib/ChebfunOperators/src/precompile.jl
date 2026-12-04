# Cache the small constructor and numerical paths used by this package.
@setup_workload begin
    let dom = [-1, 1]
        @compile_workload begin
            N = chebop(u -> diff(u, 2), dom, "dirichlet")
            N \ (-2)
        end
    end
end
