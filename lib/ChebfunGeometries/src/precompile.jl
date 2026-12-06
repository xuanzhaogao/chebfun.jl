# Cache shared sampling on the sphere and disk with low-rank data.
@setup_workload begin
    @compile_workload begin
        s = spherefun((x, y, z) -> x * z)
        s(0.0, 0.0, 1.0)
        diskfun((x, y) -> x + y^2)
    end
end
