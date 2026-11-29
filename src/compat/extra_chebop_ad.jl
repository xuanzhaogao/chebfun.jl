# MATLAB builtins needed by the chebop/ad group (see DESIGN.md, section 1).
#
# MATLAB's uminus and plus also work on doubles.  The ported linop code
# (blockFunction/uminus, blockFunction/plus) calls them on the numbers that
# FUNCTIONALBLOCKs return when applied to a CHEBFUN (e.g. the derivative of
# `u(b) - u(a)` applied to a perturbation, in adchebfun/sum(u, a, b) and in the
# Taylor tests of ADCHEBFUN).  NOTE for the integrator: if another component
# adds the same methods, keep only one copy.
uminus(a::Union{Number,AbstractArray{<:Number}}) = -a
plus(a::Union{Number,AbstractArray{<:Number}}, b::Union{Number,AbstractArray{<:Number}}) = a .+ b
