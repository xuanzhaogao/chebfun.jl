# Event location (terminal / direction semantics), compared with MATLAB R2025a.
using ChebfunCore, Chebfun1D, ChebfunOperators, Test, LinearAlgebra
using ChebfunOperators: odeset, deval, ode45, ode23, ode113, ode15s, ode23t

@testset "odesolvers/events" begin
    # Bouncing ball: y1'' = -9.8, event y1 = 0 (terminal, decreasing).
    # MATLAB: numel(t) = 41, te = 4.0816326530612841, numel(sol.x) = 11.
    ball(t, y) = [y[2]; -9.8]
    opts = odeset("Events", (t, y) -> (y[1], 1, -1))
    t, y, te, ye, ie = ode45(ball, [0, 30], [0.0, 20.0], opts; nargout = 5)
    @test length(t) == 41
    @test abs(te[1] - 40 / 9.8) < 1e-13
    @test ie == [1]
    @test t[end] == te[1] && y[end, :] == ye[1, :]
    @test abs(ye[1, 2] + 20) < 1e-12
    @test t[2] == 2.5118864315095802e-06            # MATLAB's (refined) first output point
    sol = ode45(ball, [0, 30], [0.0, 20.0], opts)
    @test length(sol.x) == 11
    @test sol.x[end] == sol.xe[1] && sol.y[:, end] == sol.ye[:, 1] && sol.ie == reshape([1], 1, 1)
    @test deval(sol, [0.5, 1.5]) ≈ [8.775 18.975; 15.1 5.3] rtol = 1e-13
    # dense output in the truncated last step is still exact (quadratic solution)
    tm = (sol.x[end-1] + sol.x[end]) / 2
    @test abs(deval(sol, tm)[1] - (20tm - 4.9tm^2)) < 1e-12
    for solver in (ode23, ode113, ode15s, ode23t)
        s = solver(ball, [0, 30], [0.0, 20.0], odeset(opts, "RelTol", 1e-6, "AbsTol", 1e-8))
        @test abs(s.xe[1] - 40 / 9.8) < 1e-5
        @test s.x[end] == s.xe[1]
    end

    # Non-terminal events in both directions (MATLAB: 73 output points,
    # te = 1.7347e-18 1.04717 3.14132 5.23532 6.28252 7.32945 9.42372,
    # ie = 2 1 2 1 2 1 2)
    opts2 = odeset("Events", (t, y) -> ([y[1] - 0.5; y[2]], [0; 0], [0; 0]))
    t, y, te, ye, ie = ode45((t, y) -> [y[2]; -y[1]], [0, 10], [1.0; 0.0], opts2; nargout = 5)
    @test length(t) == 73
    @test ie == [2, 1, 2, 1, 2, 1, 2]
    @test te ≈ [1.7347234759768071e-18, 1.0471665138618282, 3.14132039344168, 5.2353171503033877,
                6.2825180281644126, 7.3294476093529655, 9.4237231229278944] rtol = 1e-12
    @test size(ye) == (7, 2)
    sol = ode45((t, y) -> [y[2]; -y[1]], [0, 10], [1.0; 0.0], opts2)
    @test size(sol.ye) == (2, 7) && size(sol.xe) == (1, 7)
    # the solution crosses y1 = 0.5 near pi/3, 5pi/3, 7pi/3 (accuracy of ode45)
    @test abs(te[2] - pi / 3) < 1e-3

    # Direction: only increasing crossings of y2 = 0
    opts3 = odeset("Events", (t, y) -> (y[2], 0, 1))
    t, y, te, ye, ie = ode45((t, y) -> [y[2]; -y[1]], [0, 10], [1.0; 0.0], opts3; nargout = 5)
    @test all(i -> abs(sin(te[i])) < 5e-3, eachindex(te)) && length(te) == 2

    # An event at the initial point is reported but does not terminate the
    # integration (MATLAB: numel(t) = 57, te = 1.73472347597681e-18, ie = 1).
    opts4 = odeset("Events", (t, y) -> (y[1], 1, 0))
    t, y, te, ye, ie = ode45((t, y) -> 1, [0, 1], 0, opts4; nargout = 5)
    @test length(t) == 57 && t[end] == 1
    @test te == [2.0^-59] && ie == [1]
    # MATLAB: numel(t) = 25, te = 0.50000000000000711
    t, y, te, ye, ie = ode45((t, y) -> -1, [0, 1], 0.5, opts4; nargout = 5)
    @test length(t) == 25
    @test te[1] == 0.50000000000000711 && t[end] == te[1]

    # tspan output with a terminal event: the event point is appended
    t, y, te, ye, ie = ode45(ball, 0:0.5:30, [0.0, 20.0], opts; nargout = 5)
    @test t[end] == te[1] && t[end-1] == 4.0
end
