# ChebfunCore

MATLAB compatibility, preferences, local polynomial and Fourier technologies, and numerical utilities.

This package is part of the Chebfun.jl monorepo. Use `using Chebfun` to
load the full MATLAB-compatible API.

Run the package tests from the repository root:

```sh
OPENBLAS_NUM_THREADS=1 julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.test("ChebfunCore")'
```

See the [package map](../../docs/src/dev/architecture.md#package-layout)
and [validation guide](../../docs/src/dev/validation.md).
