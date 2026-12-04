using BenchmarkTools, Chebfun, Dates, FFTW, LinearAlgebra, Sockets, SparseArrays

include("common.jl")

const CASE_MODULE = Module(:ChebfunBenchmarks)
Core.eval(CASE_MODULE, :(using Base, Chebfun, LinearAlgebra, SparseArrays))

function make_case(c)
    setup = get(c, "julia_setup", "")
    code = c["julia"]
    probe = get(c, "julia_probe", "")
    source = """
    let
        $setup
        work = () -> begin
            $code
            r
        end
        probe = r -> begin
            $probe
        end
        work, probe
    end
    """
    return Base.include_string(CASE_MODULE, source, "cases.toml:$(c["id"])")
end

function fingerprint(r, mode, probe)
    x, y, z = -0.625, 0.125, 0.6875
    if mode == "custom"
        return Base.invokelatest(probe, r)
    elseif mode == "line" || mode == "line_domain"
        dimension = mode == "line" ? length(r) : length(domain(r)) - 1
        # Shift off the breakpoints of the prescribed 64-, 128- and 256-piece grids.
        offset = 1/256
        return (dimension,), [r(x + offset); r(y + offset); r(z + offset)]
    elseif mode == "surface" || mode == "disk"
        return (rank(r),), [r(x, y), r(y, z), r(z, x)]
    elseif mode == "sphere"
        return (rank(r),), [r(x, z), r(y, 1.25), r(z, 2.0)]
    elseif mode == "volume"
        return rank(r; nargout=3), [r(x, y, z), r(y, z, x), r(z, x, y)]
    elseif mode == "ball"
        return size(r), [r(x, y, z), r(y, z, x), r(z, x, y)]
    elseif mode == "quad"
        nodes, weights = r
        n = length(nodes)
        indices = [1, 1 + (n - 1) ÷ 4, (n + 1) ÷ 2, n]
        return (n, length(weights)), [nodes[indices]; weights[indices]; sum(weights)]
    elseif mode == "array"
        r isa Number && return (1, 1), [r]
        n = length(r)
        n > 0 || error("Empty result")
        indices = [1, 1 + (n - 1) ÷ 4, (n + 1) ÷ 2, n]
        shape = ndims(r) == 1 ? (n, 1) : size(r)
        return shape, n == 1 ? [first(r)] : r[indices]
    end
    error("Unknown fingerprint mode: $mode")
end

function measure(work, sampling)
    # Use one evaluation per sample so a slow case cannot inflate a tuned batch.
    samples, seconds = sampling.max_samples, sampling.seconds
    bench = @benchmarkable $work() evals=1 samples=samples seconds=seconds
    trial = run(bench; warmup=false)
    mid, best = median(trial), minimum(trial)
    return (mid.time * 1e-9, best.time * 1e-9, length(trial), mid.allocs, mid.memory)
end

function run_case(io, c, sampling)
    id, area = c["id"], c["area"]
    first_time = ""
    try
        work, probe = make_case(c)
        GC.gc()
        # Dynamic dispatch keeps compilation of the workload inside this timer.
        first_time = @elapsed result = Base.invokelatest(work)
        mode = get(c, "fingerprint", "array")
        shape, values = fingerprint(result, mode, probe)
        coefficients = mode == "line_domain" ? length(result) : ""
        all(isfinite, values) || error("Nonfinite fingerprint")
        timing = Base.invokelatest(measure, work, sampling)
        write_row(io, (id, area, "ok", first_time, timing..., join(shape, ','),
                       join(real.(values), ','), join(imag.(values), ','), coefficients, ""))
        println("Julia $id")
        flush(stdout)
        return true
    catch err
        err isa InterruptException && rethrow()
        message = sprint(showerror, err)
        write_row(io, (id, area, "error", first_time, "", "", "", "", "", "", "", "", "", message))
        println(stderr, "Julia $id: $message")
        return false
    finally
        flush(io)
    end
end

function linux_cpu()
    try
        rows = split(read(`lscpu -bp=SOCKET,CORE`, String), '\n'; keepempty=false)
        cores = unique(filter(row -> !startswith(row, "#"), rows))
        isempty(cores) && error("No cores reported")
        return length(cores)
    catch
        return "unavailable"
    end
end

function checkout_revision(path)
    ispath(joinpath(path, ".git")) || return "unavailable"
    try
        return readchomp(pipeline(`git -C $path rev-parse --verify HEAD`; stderr=devnull))
    catch err
        err isa InterruptException && rethrow()
        return "unavailable"
    end
end

function main(args)
    out, config, quick = parse_run_args(args)
    sampling = sampling_policy(quick)
    physical_cores = linux_cpu()
    if config == "single"
        Threads.nthreads() == 1 || error("Use Julia --threads=1 for single")
        BLAS.set_num_threads(1)
        FFTW.set_num_threads(1)
    else
        cores = physical_cores isa Int ? physical_cores : Sys.CPU_THREADS
        thread_budget = min(cores, Threads.nthreads())
        BLAS.set_num_threads(thread_budget)
        FFTW.set_num_threads(thread_budget)
    end
    Chebfun.warning_off("CHEBFUN:CHEBFUN:remez")
    write_metadata(joinpath(out, "julia_metadata.tsv"), [
        "configuration" => config, "mode" => (quick ? "quick" : "full"),
        "utc" => Dates.format(now(UTC), dateformat"yyyy-mm-ddTHH:MM:SSZ"),
        "hostname" => gethostname(), "cpu_model" => first(Sys.cpu_info()).model,
        "physical_cores" => physical_cores, "logical_cpus" => Sys.CPU_THREADS,
        "cases_sha256" => case_digest(),
        "version" => VERSION, "chebfun_version" => pkgversion(Chebfun),
        "chebfun_git_revision" => checkout_revision(pkgdir(Chebfun)),
        "min_samples" => sampling.min_samples, "max_samples" => sampling.max_samples,
        "sampling_budget_s" => sampling.seconds,
        "benchmarktools_version" => pkgversion(BenchmarkTools),
        "blas" => BLAS.get_config(), "blas_version" => pkgversion(LinearAlgebra.OpenBLAS_jll),
        "fftw_version" => FFTW.version, "fftw_provider" => FFTW.get_provider(),
        "julia_threads" => Threads.nthreads(), "blas_threads" => BLAS.get_num_threads(),
        "fftw_threads" => FFTW.get_num_threads(),
        "OPENBLAS_NUM_THREADS" => get(ENV, "OPENBLAS_NUM_THREADS", "unset"),
    ])

    cases = load_cases()
    println("Julia $config configuration with $(length(cases)) cases")
    flush(stdout)
    passed = open(joinpath(out, "julia.tsv"), "w") do io
        write_row(io, RESULT_FIELDS)
        flush(io)
        count(c -> run_case(io, c, sampling), cases)
    end
    println("Julia: $passed passed, $(length(cases) - passed) errors")
    return passed == length(cases) ? 0 : 1
end

exit(main(ARGS))
