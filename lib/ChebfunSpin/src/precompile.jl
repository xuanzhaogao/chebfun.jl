# Exercise the time-stepping path with a short integration.
@setup_workload begin
    @compile_workload begin
        dt = 3e-6
        S = spinop("KdV")
        S.tspan = [0, 4dt]
        spin(S, 32, dt, "plot", "off")
    end
end
