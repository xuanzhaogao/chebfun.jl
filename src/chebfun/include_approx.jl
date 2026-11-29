# Files of the @chebfun "approx" group (DESIGN.md 1b): remez, cf, chebpade,
# trigpade, trigremez (@chebfun) and the top-level aaa, aaatrig, minimax,
# ratinterp, trigratinterp.
include("../compat/extra_chebfun_approx.jl")
include("approx/aaa.jl")
include("approx/aaatrig.jl")
include("approx/ratinterp.jl")
include("approx/trigratinterp.jl")
include("approx/chebpade.jl")
include("approx/cf.jl")
include("approx/trigpade.jl")
include("approx/trigremez.jl")
include("approx/minimax.jl")
include("approx/remez.jl")

export aaa, aaatrig, ratinterp, trigratinterp, chebpade, cf, trigpade, trigremez, minimax, remez
