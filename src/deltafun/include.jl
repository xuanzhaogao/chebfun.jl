# Files of the deltafun component (@deltafun).
#
# Not ported (purely graphical): plot.m, plotcoeffs.m.  subsref.m is covered
# by Julia syntax: f(x), f(x, "left"), f.prop (getproperty -> get), and
# F{s1,...,sk} -> restrict(F, [s1, ..., sk]).
include("deltafun.jl")
include("queries.jl")
include("arith.jl")
include("calculus.jl")
include("plotData.jl")

export deltafun, anyDelta, isdelta, removeDeltas, simplifyDeltas, sameDeltaLocs,
    transferDeltas, minandmax, restrict, roots, innerProduct, conv, changeMap,
    chebcoeffs, mrdivide, uplus, issing, normest, sample, plotData, lval, rval
