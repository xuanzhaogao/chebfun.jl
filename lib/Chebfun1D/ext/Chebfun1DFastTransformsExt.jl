module Chebfun1DFastTransformsExt

using Chebfun1D: chebfun
import FastTransforms
using PrecompileTools: @setup_workload, @compile_workload

# Warm the constructors after the backend has extended the shared generics.
@setup_workload begin
    @compile_workload begin
        chebfun(identity)
        chebfun(identity, [-1, 1])
        chebfun(cos, [0.0, 2.0])
    end
end

end
