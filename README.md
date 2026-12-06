# Chebfun.jl

Chebfun.jl is a faithful Julia port of [MATLAB Chebfun](https://www.chebfun.org/).
It represents functions by adaptive polynomial or trigonometric approximations
and applies the original algorithms for evaluation, calculus, linear algebra,
and differential equations. The port targets MATLAB Chebfun's accuracy and
uses the original tolerances in its ported tests.

## Installation

Julia 1.11 or later is required. From a checkout of the monorepo, run

```julia
using Pkg
Pkg.develop(path="/path/to/chebfun.jl")
```

On Julia 1.11, if you previously installed Chebfun with `Pkg.add(url=...)`,
run the checkout command above in the same environment. This switches the
installation to the checkout so Julia can resolve the local packages under
`lib/`.

## Quick start

```julia
using Chebfun

x = chebfun(identity, [-1, 1])
f = exp(x) .* (x.^2 - 0.25)
roots(f), sum(f), diff(f)(0.5)

# Solve u″ = -2 with u(-1) = u(1) = 0.
N = chebop(u -> diff(u, 2), [-1, 1], "dirichlet")
u = N \ (-2)

g = chebfun2((x, y) -> cos(x * y))
g(0.2, 0.4)

s = spherefun((x, y, z) -> z)
s(0.0, 0.0, 1.0)

S = spinop("AC")
S.tspan = [0.0, 0.04]
u_final = spin(S, 32, 0.01, "plot", "off")
```

Install CairoMakie with `Pkg.add("CairoMakie")` to render Chebfun objects
through the package extension.

```julia
import CairoMakie
CairoMakie.plot(f)
```

## Documentation

Start with the [usage guide](docs/src/usage.md). Common
[MATLAB-to-Julia differences](docs/src/matlab_differences.md) include

- Lowercase constructors such as `chebfun` and CamelCase types such as
  `ChebFun`.
- Pointwise Julia callbacks by default. Use `VecOp` for a callback that
  consumes arrays.
- Multiple outputs selected with `nargout` where needed. Coordinate helpers
  such as `cheb.xy()` return tuples directly.

For bit-for-bit FFT comparisons with MATLAB R2025a, configure
[FFTW 3.3.8 through `FFTW_jll` preferences](docs/src/matlab_differences.md#bit-for-bit-fft-parity-with-matlab).

The test suite contains roughly 12,300 checks. The MATLAB `chebgui` is omitted
by design. See [validation](docs/src/dev/validation.md) for coverage and known
exceptions.

## Development

Run `make init` from the repository root to set up all local environments.
Use `make test` for the numerical suites, `make test COMPONENTS="chebtech1 chebtech2"`
for selected components, `make test-spin` for a standalone package, or
`make test-umbrella` for a quick smoke run. Set `JOBS` to change the default
of four parallel test processes, or select Julia with `make JL="julia +1.11"`.
Use `make coverage` to collect coverage and `make update` to refresh
dependencies within their compatibility bounds. Run `make docs` to build
the documentation, `make serve` to preview it with LiveServer, or `make help`
for the full target list.

## Attribution and citation

Chebfun.jl is MIT-licensed. The license file also retains the original
BSD 3-Clause notice and terms for portions derived from MATLAB Chebfun,
copyright 2017 The Chancellor, Masters and Scholars of the University of
Oxford, and the Chebfun Developers. [LICENSE](LICENSE)

Please acknowledge Chebfun when publishing work that uses the port. Cite
T. A. Driscoll, N. Hale, and L. N. Trefethen (eds.),
*Chebfun Guide*, Pafnuty Publications, Oxford, 2014.
[Chebfun Guide](https://www.chebfun.org/docs/guide/)
