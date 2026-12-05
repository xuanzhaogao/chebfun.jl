export ExecutionOptions, set_threading!

"""
    ExecutionOptions(; threading=:auto)

Numerical execution policy for one operation. Use `:serial` to force serial
execution even when the process-wide switch permits threading.
"""
struct ExecutionOptions
    threading::Symbol
    function ExecutionOptions(; threading::Symbol = :auto)
        threading in (:auto, :serial) || throw(ArgumentError("expected :auto or :serial"))
        return new(threading)
    end
end

const _THREADING_ENABLED = Threads.Atomic{Bool}(true)

"""
    set_threading!(enabled::Bool)

Set the default task threading policy for future Core calls and return the
previous value. Individual operations can force serial execution.
"""
set_threading!(enabled::Bool) = Threads.atomic_xchg!(_THREADING_ENABLED, enabled)

_execution_threading(options::ExecutionOptions=ExecutionOptions()) =
    options.threading === :auto && _THREADING_ENABLED[]

_execution_budget(options::ExecutionOptions) =
    _execution_threading(options) ? Threads.nthreads(:default) : 1

const _ChebCoordinate = Union{Integer,Float32,Float64,BigFloat,
                             Complex{Float32},Complex{Float64},Complex{BigFloat},
                             Complex{<:Integer}}
