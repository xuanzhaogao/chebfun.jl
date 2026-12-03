using Chebfun, Test

module FillDispatchTest
    struct Axis <: AbstractUnitRange{Int} end
    Base.fill(value, ::Axis, ::Axis, ::Axis, ::Axis, ::Axis) = :downstream
end

if Base.find_package("Plots") !== nothing
    import Plots
end
include("setup.jl")

if isdefined(@__MODULE__, :ChebfunPlotsExt)
    @testset "plotting/fill dispatch" begin
        axis = FillDispatchTest.Axis()
        @test Base.fill(0, axis, axis, axis, axis, axis) === :downstream
    end
end
