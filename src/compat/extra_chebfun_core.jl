# Helpers added by the chebfun "core" group (included from
# src/chebfun/include_core.jl).

# isequal of MATLAB structs treats NaN == NaN (MATLAB isequaln), recursively.
Base.isequal(a::MStruct, b::MStruct) = isequal(_mdict(a), _mdict(b))
