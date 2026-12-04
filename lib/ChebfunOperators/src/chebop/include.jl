# Source files of the chebop component (see types.jl for the group split).
isfile(joinpath(@__DIR__, "include_ad.jl")) && include("include_ad.jl")
isfile(joinpath(@__DIR__, "include_chebop.jl")) && include("include_chebop.jl")
