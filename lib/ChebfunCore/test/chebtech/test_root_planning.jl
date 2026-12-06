using Test

@testset "Cold root subdivision under FFTW planner contention" begin
    # A fresh process keeps the subdivision matrices cold and bounds a
    # deadlock without leaving blocked tasks in the rest of the suite.
    script = raw"""
        using ChebfunCore, FFTW, Test

        @testset "Public roots with two cold callers" begin
            @test ChebfunCore._ROOTS_TLEFT[] === nothing
            f = from_coefficients(Chebyshev2, [zeros(50); 1.0])
            expected = [-cospi((k - 0.5) / 50) for k in 1:50]
            owner = @async begin
                waiter, r = lock(FFTW.fftwlock) do
                    waiter = @async roots(f)
                    # Both tasks run on this thread. Let the waiter reach
                    # the cold FFT and park before calling roots again.
                    yield()
                    @test !istaskdone(waiter)
                    waiter, roots(f)
                end
                r, fetch(waiter)
            end
            status = timedwait(() -> istaskdone(owner), 60; pollint=0.01)
            @test status === :ok
            if status === :ok
                first, second = fetch(owner)
                # Match the oscillatory MATLAB roots test's length-scaled
                # max error on [-1, 1]. LAPACK rounding varies by BLAS kernel.
                @test length(second) == length(expected) &&
                      maximum(abs, second - expected) < length(f) * eps()
                @test first == second
            end
        end
        """
    cmd = `$(Base.julia_cmd()) --startup-file=no --threads=1 --project=$(Base.active_project()) -e $script`
    @test success(run(ignorestatus(cmd)))
end
