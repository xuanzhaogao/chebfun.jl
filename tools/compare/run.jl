# MATLAB-vs-Julia comparison harness.
#
#   julia --project=tools/compare tools/compare/run.jl [cases_file.jl ...] [--filter=substr] [--tol=1e-13]
#
# Each cases file defines `CASES = [(name, matlab_code, julia_code), ...]`;
# both codes must assign a numeric scalar/array to `out`.  MATLAB is run once
# (batch) for all cases; results are compared with relative inf-norm error
# err = norm(jl - ml, Inf) / max(norm(ml, Inf), 1e-300) (shapes are flattened).
using JSON, Printf, LinearAlgebra

const CHEBFUN_MATLAB = "/mnt/home/xgao1/project/chebfun_jl/chebfun"

files = filter(a -> !startswith(a, "--"), ARGS)
if isempty(files)
    files = joinpath.(@__DIR__, sort(filter(f -> startswith(f, "cases_") && endswith(f, ".jl"), readdir(@__DIR__))))
end
filt = ""
tol = 1e-13
for a in ARGS
    startswith(a, "--filter=") && (global filt = a[10:end])
    startswith(a, "--tol=") && (global tol = parse(Float64, a[7:end]))
end

cases = Tuple{String,String,String}[]
for f in files
    m = Module()
    Base.include(m, f)
    append!(cases, Base.invokelatest(getfield, m, :CASES))
end
filter!(c -> occursin(filt, c[1]), cases)
println("Running $(length(cases)) cases")

workdir = mktempdir()
outjson = joinpath(workdir, "ref.json")
script = IOBuffer()
println(script, "addpath('$CHEBFUN_MATLAB'); R = struct(); warning('off','all');")
for (k, (name, mcode, _)) in enumerate(cases)
    println(script, "try")
    println(script, "  out = []; ", mcode, ";")
    println(script, "  out = double(out); R.c$k = struct('re', real(out(:).'), 'im', imag(out(:).'), 'sz', size(out), 'err', '');")
    println(script, "catch ME")
    println(script, "  R.c$k = struct('re', [], 'im', [], 'sz', [0 0], 'err', ME.message);")
    println(script, "end")
end
println(script, "fid = fopen('$outjson', 'w'); fprintf(fid, '%s', jsonencode(R)); fclose(fid);")
mfile = joinpath(workdir, "cmpscript.m")
write(mfile, take!(script))
cmd = `bash -lc "module load matlab/R2025a >/dev/null 2>&1; cd $workdir && matlab -batch cmpscript"`
run(pipeline(cmd; stdout = devnull))
R = JSON.parsefile(outjson)

using Chebfun
sandbox = Module(:CompareSandbox)
Core.eval(sandbox, :(using Chebfun, LinearAlgebra))

npass = 0; nfail = 0; nerr = 0
for (k, (name, _, jcode)) in enumerate(cases)
    r = R["c$k"]
    if !isempty(r["err"])
        @printf("%-40s MATLAB ERROR: %s\n", name, r["err"]); global nerr += 1; continue
    end
    re = r["re"] isa AbstractVector ? Float64.(r["re"]) : [Float64(r["re"])]
    im_ = r["im"] isa AbstractVector ? Float64.(r["im"]) : [Float64(r["im"])]
    ml = any(!iszero, im_) ? complex.(re, im_) : re
    jl = try
        Core.eval(sandbox, Meta.parse("begin; " * jcode * "; out; end"))
    catch e
        @printf("%-40s JULIA ERROR: %s\n", name, sprint(showerror, e)[1:min(end, 200)]); global nerr += 1; continue
    end
    jv = vec(collect(Iterators.flatten(jl isa Number ? [jl] : jl)))
    if length(jv) != length(ml)
        @printf("%-40s SIZE MISMATCH: julia %d vs matlab %d\n", name, length(jv), length(ml)); global nfail += 1; continue
    end
    den = max(norm(ml, Inf), 1e-300)
    err = isempty(ml) ? 0.0 : norm(jv .- ml, Inf) / den
    ok = err <= tol || (isnan(err) && all(isnan.(jv) .== isnan.(ml)))
    ok ? (global npass += 1) : (global nfail += 1)
    @printf("%-40s %s  relerr = %.2e\n", name, ok ? "ok  " : "FAIL", err)
end
@printf("\n%d passed, %d failed, %d errors (tol = %.1e)\n", npass, nfail, nerr, tol)
