# Files of the chebfun "core" group (DESIGN.md 1b): the CHEBFUN constructor
# and its helpers, evaluation, indexing, concatenation, domain manipulation,
# and the top-level functions splitting, blowup, resampling, sing,
# chebfunroot.
include("../compat/extra_chebfun_core.jl")
include("core/chebfun.jl")
include("core/constructor.jl")
include("core/breaks.jl")
include("core/feval.jl")
include("core/get.jl")
include("core/subsref.jl")
include("core/domain.jl")
include("core/cat.jl")
include("core/define.jl")
include("core/misc.jl")
include("core/toplevel.jl")
include("core/trigdouble.jl")

export ChebPref, chebfun_parseInputs, chebfun_constructor, chebfun_getValuesAtBreakpoints,
    chebfun_tolUnion, chebfun_tolUnique, chebfun_whichInterval, chebfun_update,
    chebfun_str2op, chebfunpref_getFactoryDefaults, chebfunpref_mergeTechPrefs,
    chebfunpref_factoryDefaultPrefs, chebpref_mergePrefStructs, chebpref_setDefaults
export subsref, subsasgn, horzcat, vertcat, define, defineInterval, definePoint,
    restrict, overlap, newDomain, tweakDomain, domainCheck, addBreaks, addBreaksAtRoots,
    getRootsForBreaks, thresholdBreakpointValues, resetPointValues, changeTech, sample,
    simplify
export splitting, blowup, resampling, sing, chebfunroot, trigdouble, TrigDouble
