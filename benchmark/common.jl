using SHA, TOML

const CASE_FILE = joinpath(@__DIR__, "cases.toml")
case_digest() = bytes2hex(sha256(read(CASE_FILE)))
const RESULT_FIELDS = (
    "id", "area", "status", "first_s", "median_s", "minimum_s",
    "samples", "allocs", "bytes", "shape", "real", "imag", "coefficients", "error",
)

# The lowest admissible count is independent of the target and wall-time cap.
sampling_policy(quick) = quick ? (min_samples=1, max_samples=2, seconds=15) :
                                (min_samples=5, max_samples=100, seconds=30)

function load_cases()
    cases = TOML.parsefile(CASE_FILE)["case"]
    ids = [c["id"] for c in cases]
    all(id -> occursin(r"^[a-z][a-z0-9_]*$", id), ids) || error("Invalid case ID")
    allunique(ids) || error("Duplicate case IDs")
    for c in cases
        for key in ("area", "description", "julia", "matlab")
            isempty(c[key]) && error("Empty $key in $(c["id"])")
        end
        for key in ("atol", "rtol")
            get(c, key, 0) >= 0 || error("Invalid $key in $(c["id"])")
        end
    end
    return cases
end

tsv_cell(value) = replace(string(value), r"[\t\r\n]+" => " ")
write_row(io, fields) = println(io, join(tsv_cell.(fields), '\t'))

function write_metadata(path, entries)
    open(path, "w") do io
        write_row(io, ("key", "value"))
        for (key, value) in entries
            write_row(io, (key, value))
        end
    end
end

function parse_run_args(args)
    quick = "--quick" in args
    positional = filter(!=("--quick"), args)
    length(positional) == 2 || error("Expected OUTPUT_DIR single|default [--quick]")
    out, config = positional
    config in ("single", "default") || error("Unknown configuration: $config")
    return mkpath(out), config, quick
end
