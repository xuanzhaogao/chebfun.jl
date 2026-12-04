# MATLAB comparison harness

This development tool runs paired MATLAB and Julia Chebfun cases and reports
relative infinity-norm differences. The MATLAB snippets execute in one batch
and write JSON results for comparison with the Julia snippets. The tool
requires a licensed MATLAB with `-batch` support and a checkout of
[MATLAB Chebfun](https://github.com/chebfun/chebfun).

From the Julia repository root, set `CHEBFUN_MATLAB` to your MATLAB Chebfun
checkout and make `matlab` available on PATH. Optionally set
`MATLAB_EXECUTABLE` to the path of a different executable.

```sh
export CHEBFUN_MATLAB="$HOME/src/chebfun"
julia --project=dev/matlab_compare -e 'using Pkg; Pkg.resolve(); Pkg.instantiate()'
OPENBLAS_NUM_THREADS=1 julia --project=dev/matlab_compare \
    dev/matlab_compare/run.jl dev/matlab_compare/cases_core.jl --tol=1e-13
```

Supply one or more case files, or omit them to run all `cases_*.jl` files.
Use `--filter=substring` to select cases by name. Each case file defines
`CASES = [(name, matlab_code, julia_code), ...]`, where both snippets assign
a numeric scalar or array to `out`. Use trusted snippets because the
harness evaluates them directly. Outputs are flattened before comparing
values. Include lengths, ranks, or sizes explicitly in cases that check them.

The default tolerance is `1e-13`. The relative error uses
`max(norm(reference, Inf), 1e-300)` as its denominator, so inspect absolute
differences when the expected result is near zero. Unit tests preserve the
tolerances prescribed by their upstream test files.
