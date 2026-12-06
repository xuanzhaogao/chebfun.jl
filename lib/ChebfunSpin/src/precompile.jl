# Cache the numerical kernels for a one-dimensional time step.
@setup_workload begin
    S = spinop()
    S.lin = identity
    K = expinteg("etdrk4")
    dt = 3e-6
    L = ComplexF64[0, im, -im, 8im]
    Nc = copy(L)
    u = [ComplexF64[0, 1, 0, 1]]
    Nu = [zeros(ComplexF64, length(L))]
    @compile_workload begin
        coeffs = computeCoeffs(K, dt, L, 8, S)
        oneStep(K, dt, coeffs, Nc, v -> v .^ 2, 1, S, u, Nu)
    end

    precompile(solvepde, (SpinOp, Int, Float64, SpinPref))
end
