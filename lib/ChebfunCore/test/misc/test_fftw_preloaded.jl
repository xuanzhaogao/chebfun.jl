using ChebfunCore, FFTW, Test

@testset "Planner counts with FastTransforms preloaded" begin
    if FFTW.fftw_provider == "fftw" &&
       ChebfunCore._fft_has_thread_query(Float64) && ChebfunCore._fft_has_thread_query(Float32)
        # Core normally loads FastTransforms itself. Run the reverse load
        # order in a fresh process so the C initializer actually runs first.
        script = raw"""
            using FFTW, Test
            Base.require(Base.PkgId(Base.UUID("057dd010-8810-581a-b7be-e3fc3b93f78c"),
                                   "FastTransforms"))
            counts() = (FFTW.get_num_threads(),
                        ccall((:fftwf_planner_nthreads, FFTW.libfftw3f), Cint, ()))
            preloaded = counts()
            using ChebfunCore
            const C = ChebfunCore

            @testset "FastTransforms-first process" begin
                @test counts() == preloaded
                # Make the asymmetry deterministic even on a machine with
                # one CPU, or if FastTransforms uses a separate FFTW build.
                for T in (Float64, Float32)
                    FFTW.set_num_threads(8)
                    ccall((:fftwf_plan_with_nthreads, FFTW.libfftw3f), Cvoid, (Cint,), 3)
                    chebfun_dct(T[sin(i / 13) for i in 1:139])
                    @test counts() == (8, 3)
                end

                k = 0:1023
                c = exp.(-k ./ 128) .* cis.(k ./ 5)
                x = (k .+ 0.1 .* sin.(k)) ./ length(k)
                omega = k .+ 0.2 .* sin.(k)
                @test all(isfinite, chebfun_nufft(c, x, omega))
                @test counts() == (8, 3)

                n = 1 << 18
                for (T, selected, other) in ((Float32, 3, 8), (Float64, 8, 3))
                    u = T[sin(i / 13) for i in 1:n]
                    coeffs = chebfun_dct(u)
                    @test chebfun_dct(u) == coeffs
                    f = @inferred from_values(FourierSeries, u)
                    @test eltype(coefficients(f)) === Complex{T}
                    @test counts() == (8, 3)
                    if VERSION >= v"1.12"
                        dct = keys(C._r2r_workspace_cache().idle)
                        fourier = keys(C._trigtech_fft_cache().idle)
                        @test (T, Int32(FFTW.REDFT10), n, 1, 0, selected) in dct
                        @test (T, Int32(FFTW.REDFT10), n, 1, 0, other) ∉ dct
                        @test (T, :r2c, n, 0, selected) in fourier
                        @test (T, :r2c, n, 0, other) ∉ fourier
                    end
                end
            end
            """
        cmd = `$(Base.julia_cmd()) --startup-file=no --threads=1 --project=$(Base.active_project()) -e $script`
        @test success(run(ignorestatus(cmd)))
    end
end

@testset "Bundled double and system single FFTW" begin
    library = "/lib64/libfftw3f_threads.so.3"
    if FFTW.fftw_provider == "fftw" && FFTW.version >= v"3.3.9" && isfile(library)
        mktempdir() do preferences
            write(joinpath(preferences, "Project.toml"), """
                [deps]
                FFTW_jll = "f5851436-0d7a-5f13-b9de-f02708fd171a"
                """)
            write(joinpath(preferences, "LocalPreferences.toml"), """
                [FFTW_jll]
                libfftw3f_path = "$library"
                """)
            script = raw"""
                using FFTW, Libdl, Test
                @test FFTW.version >= v"3.3.9"
                single_library = Libdl.dlopen(FFTW.libfftw3f)
                @test realpath(Libdl.dlpath(single_library)) ==
                      realpath("/lib64/libfftw3f_threads.so.3")
                single_query = Libdl.dlsym_e(single_library, :fftwf_planner_nthreads) != C_NULL
                ccall((:fftw_plan_with_nthreads, FFTW.libfftw3), Cvoid, (Cint,), 8)
                using ChebfunCore
                @test FFTW.get_num_threads() == 8
                @test ChebfunCore._fft_has_thread_query(Float64)
                @test ChebfunCore._fft_has_thread_query(Float32) == single_query
                x = Float32[sin(i/13) for i in 1:139]
                for T in (Float32, Float64)
                    u = T.(x)
                    y = chebfun_dct(u)
                    @test eltype(y) === T
                    @test chebfun_idct(y) ≈ u
                    @test FFTW.get_num_threads() == 8
                end
                """
            cmd = `$(Base.julia_cmd()) --startup-file=no --threads=1 --project=$(Base.active_project()) -e $script`
            paths = join((preferences, dirname(Base.active_project()), "@stdlib"),
                         Sys.iswindows() ? ';' : ':')
            @test success(run(ignorestatus(addenv(cmd, "JULIA_LOAD_PATH" => paths))))
        end
    end
end
