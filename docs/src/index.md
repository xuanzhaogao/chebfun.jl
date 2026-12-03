# Chebfun.jl

Chebfun.jl ports [MATLAB Chebfun](https://www.chebfun.org/) to Julia.
A chebfun represents an entire function on a domain using an adaptive
polynomial or trigonometric approximation. The package uses the upstream
algorithms and test tolerances so that operations on these representations
reach the same accuracy.

Use the [getting started guide](getting_started.md) to install the package
and construct your first chebfun. The [user guides](guide/chebfun.md) cover
calculus and approximation on intervals, differential operators, functions on
rectangles, boxes and curved domains, and time integration. See the
[MATLAB differences](matlab_differences.md) for syntax and numerical parity
details and the [API reference](api.md) for signatures.

## Attribution

Chebfun.jl is derived from MATLAB Chebfun, copyright 2017 The Chancellor,
Masters and Scholars of the University of Oxford, and the Chebfun Developers.
The port is distributed under the [BSD 3-Clause license](https://github.com/xuanzhaogao/chebfun.jl/blob/main/LICENSE),
which retains the upstream copyright notice.

For published work, please acknowledge Chebfun and cite T. A. Driscoll,
N. Hale, and L. N. Trefethen (eds.), *Chebfun Guide*, Pafnuty Publications,
Oxford, 2014. [Chebfun Guide](https://www.chebfun.org/docs/guide/)
