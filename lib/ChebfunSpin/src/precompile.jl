# Exercise both real and complex Fourier symbols with a short integration.
@setup_workload begin
    @compile_workload begin
        for (name, dt) in (("KdV", 3e-6), ("AC", 0.03125))
            S = spinop(name)
            S.tspan = [0, 4dt]
            spin(S, 32, dt, "plot", "off")
        end
    end
end
