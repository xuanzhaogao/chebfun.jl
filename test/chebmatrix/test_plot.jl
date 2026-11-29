# Port of tests/chebmatrix/test_plot.m.  (The plots are the data functions of
# the plotting component: Chebfun.plot, loglog, semilogx, semilogy record what
# MATLAB draws in a ChebAxes.)
using Chebfun, Test, LinearAlgebra

@testset "chebmatrix/plot" begin
    doesNotCrash(fn) = try
        fn()
        true
    catch
        false
    end
    pass = falses(9)

    d = [-2, 2]
    I = operatorBlock_eye(d)
    D = operatorBlock_diff(d)
    x = chebfun(x -> x, d)
    M = operatorBlock_mult(x .^ 2)
    S = functionalBlock_sum(d)
    E = functionalBlock_eval(d)
    A = [I+D abs(x) M; S 0 E(2); D x.^2 I]
    @test size(A) == (3, 3)

    pass[1] = doesNotCrash(() -> Chebfun.plot(A))

    pass[2] = try
        loglog(A)
        false
    catch ME
        lowercase(ME.message) == lowercase("loglog plot of infinite blocks is not supported.")
    end
    pass[3] = try
        semilogx(A)
        false
    catch ME
        lowercase(ME.message) == lowercase("semilogx plot of infinite blocks is not supported.")
    end
    pass[4] = try
        semilogy(A)
        false
    catch ME
        lowercase(ME.message) == lowercase("semilogy plot of infinite blocks is not supported.")
    end

    d = [-1, 1]
    f = chebfun(x -> x, d)
    g = chebfun(exp, d)
    A = [f g; 2*f 3*g]

    pass[5] = doesNotCrash(() -> Chebfun.plot(A, ".-"))
    pass[6] = doesNotCrash(() -> loglog(A))
    pass[7] = doesNotCrash(() -> semilogx(A))
    pass[8] = doesNotCrash(() -> semilogy(A))
    @test all(pass[1:8])

    # (Extra checks.)  Function blocks are plotted as a quasimatrix in
    # column-major block order; operator blocks give the SPY of the matrix.
    ax = Chebfun.plot(A, ".-")
    @test length(ax.output[1]) == 4
    @test ax.output[1][2].YData[2:end] ≈ 2 .* ax.output[1][1].YData[2:end]
    ax = Chebfun.plot([I+D abs(x) M; S 0 E(2); D x.^2 I])
    @test ax.props.YDir == "reverse" && startswith(ax.props.XLabel, "piecewise dimension")
    @test ax.props.XLabel == "piecewise dimension = [6,6]"   # (abs(x): a breakpoint at 0)
    @test length(ax.children) == 5   # the nonzeros and 2 + 2 block separators
    ax = loglog(A)
    @test ax.props.XScale == "log" && ax.props.YScale == "log"

    # PLOT(REAL(V), '-', IMAG(V), '--') for eigenfunctions of a CHEBOP:
    if isdefined(Chebfun, :chebop) && isdefined(Chebfun, :eigs)
        pass[9] = doesNotCrash() do
            N = chebop((x, u) -> diff(u, 2) + 1im * diff(u), [-1, 1], 0)
            V, Dd = eigs(N, 2; nargout = 2)
            Chebfun.plot(real(V), "-", imag(V), "--")
        end
        @test pass[9]
    else
        # needs chebop: eigs(chebop) (chebop component)
        @test_broken isdefined(Chebfun, :chebop)
    end
end
