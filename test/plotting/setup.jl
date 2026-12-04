using Chebfun

if !isdefined(@__MODULE__, :ChebfunMakieExt) && Base.find_package("CairoMakie") !== nothing
    import CairoMakie
    const ChebfunMakieExt = Base.get_extension(Chebfun, :ChebfunMakieExt)
    ChebfunMakieExt === nothing && error("ChebfunMakieExt failed to load")
    rendered_plots(result) = ChebfunMakieExt._makie_childplots(result.plot)
end
