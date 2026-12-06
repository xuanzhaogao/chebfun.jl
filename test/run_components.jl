const TEST_FILE = joinpath(@__DIR__, "runtests.jl")

# Load the component list without running the tests in this process.
include(TEST_FILE) do expr
    if Meta.isexpr(expr, :const) && Meta.isexpr(only(expr.args), :(=)) &&
            only(expr.args).args[1] === :TEST_COMPONENTS
        return expr
    end
    return nothing
end

jobs = tryparse(Int, ARGS[1])
jobs !== nothing && jobs > 0 || error("JOBS must be a positive integer")
available = filter(!=("plotting"), TEST_COMPONENTS)
requested = split(ARGS[2])
components = isempty(requested) ? available : unique(requested)
for component in components
    component == "plotting" && error("Use make test-plotting for plotting.")
    component in available || error("Unknown numerical test component: $component")
end
julia = Cmd(ARGS[3:end])

passed = mktempdir() do directory
    all_passed = true
    for batch in Iterators.partition(components, jobs)
        results = asyncmap(batch) do component
            open(joinpath(directory, component), "w") do log
                command = ignorestatus(`$julia $TEST_FILE $component`)
                return success(run(pipeline(command; stdout=log, stderr=log)))
            end
        end
        for (component, passed) in zip(batch, results)
            println("\n--- ", component, passed ? " (passed) ---" : " (failed) ---")
            print(read(joinpath(directory, component), String))
            all_passed &= passed
        end
    end
    return all_passed
end
exit(passed ? 0 : 1)
