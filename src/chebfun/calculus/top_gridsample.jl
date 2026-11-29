# Port of the top-level gridsample.m.

"""
    v = gridsample(f, n)
    v = gridsample(f, n, dom)
    v = gridsample(f, n, dom, "trig")

Port of gridsample.m: sample a function at gridpoints.

* `gridsample(F, N)` returns `F(chebpts(N))`.
* `gridsample(F, N, DOM)` returns `F(chebpts(N, DOM))`.
* `gridsample(F, N, DOM, "TRIG")` returns `F(trigpts(N, DOM))` (as in MATLAB,
  any fourth argument selects the trigonometric grid).

`F` may be a CHEBFUN (or any callable object), or a Julia function, which is
evaluated pointwise (a `VecOp` is called on the whole vector of points).

(This code has been written for Aurentz and Trefethen, "Block operators and
spectral discretizations", and is not yet fully compliant with standard
Chebfun coding practices.)
"""
function gridsample(f, n, varargin...)
    nargin = 2 + length(varargin)
    nargin > 4 && cheb_error("CHEBFUN:gridsample:nargin", "Too many input arguments.")

    if nargin == 2
        v = _gridsample_feval(f, chebpts(n))
    end

    if nargin == 3
        v = _gridsample_feval(f, chebpts(n, varargin[1]))
    end

    if nargin == 4
        v = _gridsample_feval(f, trigpts(n, varargin[1]))
    end

    return v
end

# MATLAB `f(x)` for a function handle or a chebfun (DESIGN.md 4: Julia
# functions are evaluated pointwise).
_gridsample_feval(f::Function, x) = applyelem(f, x)
_gridsample_feval(f, x) = f(x)

export gridsample
