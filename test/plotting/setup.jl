using Chebfun

if !isdefined(@__MODULE__, :ChebfunPlotsExt)
    # Plots can activate the extension through transitive dependencies.
    if Base.get_extension(Chebfun, :ChebfunPlotsExt) === nothing &&
       all(name -> Base.find_package(name) !== nothing, ("RecipesBase", "PlotUtils"))
        import RecipesBase, PlotUtils
        Base.get_extension(Chebfun, :ChebfunPlotsExt) === nothing &&
            error("ChebfunPlotsExt failed to load")
    end
    if Base.get_extension(Chebfun, :ChebfunPlotsExt) !== nothing
        const ChebfunPlotsExt = Base.get_extension(Chebfun, :ChebfunPlotsExt)
    end
end
