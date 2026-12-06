JL ?= julia
JULIA_FLAGS ?= --startup-file=no
JOBS ?= 4
COMPONENTS ?=
BENCH_OUT ?= benchmark/results/$@-$(shell date +%Y%m%d-%H%M%S)
SYSIMAGE_ENV ?= @chebfun-sysimage
SYSIMAGE ?= ChebfunSysimage
SYSIMAGE_WORKLOAD ?=
export OPENBLAS_NUM_THREADS ?= 1

JULIA = $(JL) $(JULIA_FLAGS)
PACKAGE_TESTS = test-core test-1d test-operators test-multivariate test-geometries test-spin
ENVIRONMENTS = . $(patsubst %/Project.toml,%,$(wildcard lib/*/Project.toml)) docs

.PHONY: default init precompile update test $(PACKAGE_TESTS) test-umbrella \
        test-plotting coverage init-docs docs figures serve bench bench-quick sysimage clean help

default: init

# Use one Julia session and disable Pkg's automatic precompilation.
define run_pkg
	JULIA_PKG_PRECOMPILE_AUTO=0 $(JULIA) --project=. -e \
		'using Pkg; for env in ARGS; Pkg.activate(env); $(1); end' $(2)
endef

# Match Pkg.instantiate's registry bootstrap before the first Pkg.resolve.
SETUP = (env == first(ARGS)) && Pkg.Registry.download_default_registries(stderr); \
        Pkg.resolve(); Pkg.instantiate(); Pkg.precompile(; already_instantiated=true)
UPDATE = Pkg.update(; update_registry=(env == first(ARGS))); Pkg.precompile(; already_instantiated=true)

init:
	$(call run_pkg,$(SETUP),$(ENVIRONMENTS))

precompile:
	$(call run_pkg,Pkg.precompile(),$(ENVIRONMENTS))

SYSIMAGE_CODE = using PackageCompiler, Libdl; \
                path = abspath(ARGS[1]); isempty(splitext(path)[2]) && (path *= "." * Libdl.dlext); \
                workload = isempty(ARGS[2]) ? String[] : [abspath(ARGS[2])]; \
                create_sysimage(:Chebfun; project=pwd(), sysimage_path=path, precompile_execution_file=workload)

sysimage:
	$(JULIA) --project="$(SYSIMAGE_ENV)" -e '$(SYSIMAGE_CODE)' -- "$(SYSIMAGE)" "$(SYSIMAGE_WORKLOAD)"

update:
	$(call run_pkg,$(UPDATE),$(ENVIRONMENTS))

coverage: COVERAGE_FLAG = --code-coverage="@$(CURDIR)"
test coverage:
	$(JULIA) --project=. test/run_components.jl "$(JOBS)" "$(COMPONENTS)" \
		$(JULIA) --project=. $(COVERAGE_FLAG)

test-core: PACKAGE = ChebfunCore
test-1d: PACKAGE = Chebfun1D
test-operators: PACKAGE = ChebfunOperators
test-multivariate: PACKAGE = ChebfunMultivariate
test-geometries: PACKAGE = ChebfunGeometries
test-spin: PACKAGE = ChebfunSpin
$(PACKAGE_TESTS):
	$(JULIA) --project=lib/$(PACKAGE) -e 'using Pkg; Pkg.test()'

test-umbrella:
	$(JULIA) --project=. test/runtests.jl umbrella

test-plotting:
	DISPLAY= WAYLAND_DISPLAY= $(JULIA) --project=. -e 'using Pkg; Pkg.test(; test_args=["plotting"])'

init-docs:
	$(call run_pkg,$(SETUP),docs)

docs:
	$(JULIA) --project=docs docs/make.jl

figures:
	$(JULIA) --project=docs docs/figures/make_figures.jl

serve:
	$(JULIA) --project=@liveserver -e 'using Pkg; isnothing(Base.find_package("LiveServer")) && Pkg.add("LiveServer")'
	$(JULIA) --project=docs -e 'push!(LOAD_PATH, "@liveserver"); using LiveServer; servedocs()'

bench-quick: BENCH_FLAGS = --quick
bench bench-quick:
	bash benchmark/run.sh "$(BENCH_OUT)" $(BENCH_FLAGS)

# Include HEAD so files staged for removal still count as tracked.
clean:
	@tracked=$$(git ls-files --cached --with-tree=HEAD -- docs/build) && \
		if [ -z "$$tracked" ] && [ ! -L docs ]; then rm -rf -- docs/build; fi
	git ls-files -z --others --with-tree=HEAD -- docs/build '*.cov' '*.jl.mem' \
		':(exclude)benchmark/results' ':(exclude).claude' | xargs -0 rm -f --

help:
	@printf '%s\n' \
		'default, init      Set up and precompile the umbrella, packages, and docs.' \
		'precompile         Precompile those environments.' \
		'sysimage           Build a Chebfun sysimage with PackageCompiler in SYSIMAGE_ENV.' \
		'update             Update dependencies within Project.toml compat and precompile.' \
		'test               Run numerical components in JOBS parallel processes (default 4).' \
		'                   Set COMPONENTS="chebtech1 chebtech2" to run a subset.' \
		'test-umbrella      Run the quick umbrella smoke tests.' \
		'test-plotting      Run the CairoMakie extension tests headlessly.' \
		'test-core          Run the ChebfunCore package tests.' \
		'test-1d            Run the Chebfun1D package tests.' \
		'test-operators     Run the ChebfunOperators package tests.' \
		'test-multivariate  Run the ChebfunMultivariate package tests.' \
		'test-geometries    Run the ChebfunGeometries package tests.' \
		'test-spin          Run the ChebfunSpin package tests.' \
		'coverage           Run the numerical tests with Julia coverage enabled.' \
		'init-docs          Set up and precompile the docs environment.' \
		'docs               Build the documentation in docs/build.' \
		'figures            Regenerate the documentation figures.' \
		'serve              Preview and rebuild the docs with LiveServer.' \
		'bench              Compare against MATLAB (set CHEBFUN_MATLAB_PATH and optionally BENCH_OUT).' \
		'                   Set JULIA_EXECUTABLE to select Julia for the benchmark.' \
		'bench-quick        Run the quick MATLAB comparison with the same options.' \
		'clean              Remove docs output, coverage files, and allocation logs.' \
		'help               List available targets.'
