module Chebfun1DFastTransformsExt

using Chebfun1D: chebfun
using ChebfunCore: FFTW
import FastTransforms
using PrecompileTools: @setup_workload, @compile_workload

# Warm the constructors after the backend has extended the shared generics.
@setup_workload begin
    FFTW.set_num_threads(1)
    @compile_workload begin
        chebfun(identity)
        chebfun(identity, [-1, 1])
        chebfun(cos, [0.0, 2.0])
    end
end

end
