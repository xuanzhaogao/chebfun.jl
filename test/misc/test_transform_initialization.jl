using Chebfun, FFTW, Test

@testset "Chebfun initialization preserves the FFTW planner count" begin
    if FFTW.fftw_provider != "fftw" || FFTW.version >= v"3.3.9"
        project = dirname(Base.active_project())
        script = """
            using Test, FFTW
            initial = FFTW.get_num_threads()
            using Chebfun
            @test FFTW.get_num_threads() == initial
            @test Base.root_module(Base.PkgId(Base.UUID("057dd010-8810-581a-b7be-e3fc3b93f78c"), "FastTransforms")) isa Module
            """
        @test success(run(ignorestatus(`$(Base.julia_cmd()) --project=$project --startup-file=no --threads=1 -e $script`)))
        configured = replace(script, "initial =" => "FFTW.set_num_threads(3)\ninitial =")
        @test success(run(ignorestatus(`$(Base.julia_cmd()) --project=$project --startup-file=no --threads=1 -e $configured`)))
    end
end
