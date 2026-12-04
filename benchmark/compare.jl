using Printf, Statistics

include("common.jl")

function read_tsv(path, header)
    open(path) do io
        split(readline(io), '\t'; keepempty=true) == collect(header) ||
            error("Unexpected header in $path")
        rows = Dict{String,Dict{String,String}}()
        for (i, line) in enumerate(eachline(io))
            fields = split(line, '\t'; keepempty=true)
            length(fields) == length(header) || error("Malformed row $(i+1) in $path")
            id = first(fields)
            haskey(rows, id) && error("Duplicate row $id in $path")
            rows[id] = Dict(zip(header, fields))
        end
        return rows
    end
end

numbers(text) = parse.(Float64, split(text, ','; keepempty=false))

function samples(row)
    re, im = numbers(row["real"]), numbers(row["imag"])
    length(re) == length(im) || error("Malformed complex fingerprint for $(row["id"])")
    return complex.(re, im)
end

function compare_case(c, jl, ml, min_samples)
    id, area = c["id"], c["area"]
    for row in (jl, ml)
        row === nothing || row["area"] == area || error("Area mismatch for $id")
    end
    field(row, key) = row === nothing ? "" : row[key]
    julia_time, matlab_time = field(jl, "median_s"), field(ml, "median_s")
    julia_samples = tryparse(Int, field(jl, "samples"))
    matlab_samples = tryparse(Int, field(ml, "samples"))
    julia_coefficients, matlab_coefficients = field(jl, "coefficients"), field(ml, "coefficients")
    coefficients_equal = isempty(julia_coefficients) || isempty(matlab_coefficients) ?
                         nothing : julia_coefficients == matlab_coefficients
    ratio, delta, shape_equal = nothing, nothing, nothing
    details = String[]
    verdict = "error"
    timing_status = "unavailable"
    atol, rtol = get(c, "atol", 1e-10), get(c, "rtol", 1e-10)
    if field(jl, "status") == "ok" && field(ml, "status") == "ok"
        jt, mt = parse(Float64, julia_time), parse(Float64, matlab_time)
        isfinite(jt) && isfinite(mt) && jt > 0 && mt > 0 ||
            error("Invalid timing for $id: Julia $jt s, MATLAB $mt s")
        enough_samples = all(n -> n !== nothing && n >= min_samples, (julia_samples, matlab_samples))
        timing_status = enough_samples ? "eligible" : "insufficient samples"
        enough_samples && (ratio = mt / jt)
        jv, mv = samples(jl), samples(ml)
        shape_equal = jl["shape"] == ml["shape"]
        if length(jv) == length(mv) && !isempty(jv)
            differences = abs.(jv .- mv)
            delta = maximum(differences)
            values_agree = all(differences .<= atol .+ rtol .* max.(abs.(jv), abs.(mv)))
            values_agree || push!(details, "Sample values differ")
            verdict = shape_equal && values_agree ? "agree" : "mismatch"
        else
            push!(details, "Different sample counts ($(length(jv)) vs $(length(mv)))")
            verdict = "mismatch"
        end
        shape_equal || push!(details, "Shape differs ($(jl["shape"]) vs $(ml["shape"]))")
    else
        for (label, row) in (("Julia", jl), ("MATLAB", ml))
            if row === nothing
                push!(details, "$label result missing")
            elseif row["status"] != "ok"
                push!(details, "$label: $(row["error"])")
            end
        end
    end
    return (; id, area, verdict, julia_time, matlab_time, ratio, delta, shape_equal,
            julia_samples, matlab_samples, timing_status,
            julia_first=field(jl, "first_s"), matlab_first=field(ml, "first_s"),
            julia_shape=field(jl, "shape"), matlab_shape=field(ml, "shape"),
            julia_coefficients, matlab_coefficients, coefficients_equal,
            atol, rtol, details=join(details, ". "), description=c["description"])
end

format_number(x::Nothing) = "—"
format_number(x::Number) = @sprintf("%.4g", x)
format_number(x::AbstractString) = isempty(x) ? "—" : format_number(parse(Float64, x))

function summary(io, label, results)
    agreed = filter(r -> r.verdict == "agree", results)
    ratios = [r.ratio for r in agreed if r.ratio !== nothing]
    geo = isempty(ratios) ? nothing : exp(mean(log, ratios))
    total = length(results)
    println(io, "| $label | $(length(agreed)) / $total | $(length(ratios)) / $total | $(format_number(geo)) |")
end

function write_markdown(io, results, config, mode, min_samples)
    println(io, "# Chebfun benchmark: $config threads ($mode)\n")
    println(io, "Timings are in seconds. Speedups are MATLAB median divided by Julia median.")
    println(io, "Geometric means include agreeing cases with at least $min_samples warmed timing samples from each engine.\n")
    println(io, "| Area | Agreements | Cases in speedup | Geometric mean speedup |")
    println(io, "| :--- | ---: | ---: | ---: |")
    for area in unique(r.area for r in results)
        summary(io, area, filter(r -> r.area == area, results))
    end
    summary(io, "**Overall**", results)
    println(io, "\n| Case | Area | Julia median | MATLAB median | Speedup | Julia first | MATLAB first | Max abs. difference | Shape equal | Julia / MATLAB coeffs | Coefficients equal | Result | Julia samples | MATLAB samples | Timing status |")
    println(io, "| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | :--- | ---: | :--- | :--- | ---: | ---: | :--- |")
    for r in results
        vals = format_number.((r.julia_time, r.matlab_time, r.ratio, r.julia_first, r.matlab_first, r.delta))
        shape_equal = r.shape_equal === nothing ? "—" : r.shape_equal ? "yes" : "no"
        coefficients = r.coefficients_equal === nothing ?
                       "—" : "$(r.julia_coefficients) / $(r.matlab_coefficients)"
        coefficients_equal = r.coefficients_equal === nothing ? "—" : r.coefficients_equal ? "yes" : "no"
        println(io, "| $(r.id) | $(r.area) | ", join(vals, " | "),
                " | $shape_equal | $coefficients | $coefficients_equal | $(r.verdict) | ",
                format_number(r.julia_samples), " | ", format_number(r.matlab_samples),
                " | $(r.timing_status) |")
    end
    issues = filter(r -> !isempty(r.details), results)
    if !isempty(issues)
        println(io, "\n## Disagreements and errors\n")
        for r in issues
            println(io, "- `", r.id, "` — ", r.details)
        end
    end
end

function csv_cell(value)
    value === nothing && return ""
    return "\"" * replace(string(value), "\"" => "\"\"") * "\""
end

function write_csv(io, results)
    println(io, "case,area,julia_median_s,matlab_median_s,matlab_over_julia,julia_first_s,matlab_first_s,max_abs_difference,shape_equal,julia_shape,matlab_shape,julia_coefficients,matlab_coefficients,coefficients_equal,status,atol,rtol,description,details,julia_samples,matlab_samples,timing_status")
    for r in results
        fields = (r.id, r.area, r.julia_time, r.matlab_time, r.ratio, r.julia_first, r.matlab_first,
                  r.delta, r.shape_equal, r.julia_shape, r.matlab_shape, r.julia_coefficients,
                  r.matlab_coefficients, r.coefficients_equal, r.verdict, r.atol,
                  r.rtol, r.description, r.details, r.julia_samples, r.matlab_samples,
                  r.timing_status)
        println(io, join(csv_cell.(fields), ','))
    end
end

function compare(dir, cases)
    julia = read_tsv(joinpath(dir, "julia.tsv"), RESULT_FIELDS)
    matlab = read_tsv(joinpath(dir, "matlab.tsv"), RESULT_FIELDS)
    known_ids = Set(c["id"] for c in cases)
    issubset(keys(julia), known_ids) && issubset(keys(matlab), known_ids) ||
        error("Unexpected results in $dir")
    jm = read_tsv(joinpath(dir, "julia_metadata.tsv"), ("key", "value"))
    mm = read_tsv(joinpath(dir, "matlab_metadata.tsv"), ("key", "value"))
    for key in ("configuration", "mode", "cases_sha256")
        jm[key]["value"] == mm[key]["value"] || error("Metadata mismatch for $key in $dir")
    end
    jm["cases_sha256"]["value"] == case_digest() || error("Case list changed since $dir was generated")
    mode = jm["mode"]["value"]
    mode in ("quick", "full") || error("Unknown mode $mode in $dir")
    min_samples = sampling_policy(mode == "quick").min_samples
    results = [compare_case(c, get(julia, c["id"], nothing), get(matlab, c["id"], nothing), min_samples)
               for c in cases]
    open(joinpath(dir, "comparison.md"), "w") do io
        write_markdown(io, results, jm["configuration"]["value"], mode, min_samples)
    end
    open(io -> write_csv(io, results), joinpath(dir, "comparison.csv"), "w")
    passed = count(r -> r.verdict == "agree", results)
    failed = count(r -> r.verdict == "mismatch", results)
    errors = length(results) - passed - failed
    undersampled = count(r -> r.timing_status == "insufficient samples", results)
    println("$dir — $passed passed, $failed failed, $errors errors, $undersampled with insufficient timing samples")
    return failed == 0 && errors == 0
end

isempty(ARGS) && error("Expected one or more configuration result directories")
cases = load_cases()
exit(all([compare(dir, cases) for dir in ARGS]) ? 0 : 1)
