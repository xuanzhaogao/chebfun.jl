# MATLAB-style errors and warnings carrying an identifier.
#
#   error('CHEBFUN:CHEBTECH:foo:bar', 'Message %d.', n)
#       --> cheb_error("CHEBFUN:CHEBTECH:foo:bar", "Message $n.")
#   warning('CHEBFUN:CHEBTECH:foo:bar', 'Message.')
#       --> cheb_warn("CHEBFUN:CHEBTECH:foo:bar", "Message.")
#   warning('off', id) / warning('on', id) --> warning_off(id) / warning_on(id)
#   [msg, id] = lastwarn()                --> msg, id = lastwarn()
#
# Tests checking `verifyError(@() ..., id)` should use
#   @test_throws ChebfunError ...       (or check `err.identifier`).

struct ChebfunError <: Exception
    identifier::String
    message::String
end
ChebfunError(msg::AbstractString) = ChebfunError("", msg)

function Base.showerror(io::IO, e::ChebfunError)
    if isempty(e.identifier)
        print(io, "ChebfunError: ", e.message)
    else
        print(io, "ChebfunError (", e.identifier, "): ", e.message)
    end
end

"""
    cheb_error(id, msg)

Throw a `ChebfunError` with MATLAB identifier `id` and message `msg`.
"""
@noinline cheb_error(id::AbstractString, msg::AbstractString) = throw(ChebfunError(String(id), String(msg)))
@noinline cheb_error(msg::AbstractString) = throw(ChebfunError("", String(msg)))

# ---------------------------------------------------------------- warnings ----

const _WARNING_STATE = Dict{String,Bool}()     # id => enabled?
const _WARNINGS_ALL_ON = Ref(true)
const _LASTWARN = Ref(("", ""))                # (message, identifier)

"""
    cheb_warn(id, msg)

Issue a warning with MATLAB identifier `id` (unless disabled via
`warning_off(id)` or `warning_off("all")`).  The warning is always recorded so
that `lastwarn()` reports it, exactly as MATLAB does for enabled warnings.
"""
function cheb_warn(id::AbstractString, msg::AbstractString)
    if warning_state(id)
        _LASTWARN[] = (String(msg), String(id))
        @warn "$msg  [$id]" maxlog = 1000
    end
    return nothing
end

warning_off(id::AbstractString) = (id == "all" ? (_WARNINGS_ALL_ON[] = false; empty!(_WARNING_STATE)) :
                                   (_WARNING_STATE[String(id)] = false); nothing)
warning_on(id::AbstractString) = (id == "all" ? (_WARNINGS_ALL_ON[] = true; empty!(_WARNING_STATE)) :
                                  (_WARNING_STATE[String(id)] = true); nothing)
"""Return true if warning `id` is currently enabled."""
warning_state(id::AbstractString) =
    _WARNINGS_ALL_ON[] ? get(_WARNING_STATE, String(id), true) : get(_WARNING_STATE, String(id), false)
function warning_set(id::AbstractString, on::Bool)
    on ? warning_on(id) : warning_off(id)
end

"""
    msg, id = lastwarn()
    lastwarn("")          # reset

Mirrors MATLAB `lastwarn`.
"""
lastwarn() = _LASTWARN[]
lastwarn(msg::AbstractString, id::AbstractString = "") = (_LASTWARN[] = (String(msg), String(id)); nothing)

"""
    with_warnings_off(f, ids...)

Run `f()` with the given warning ids (or "all") disabled, restoring afterwards.
"""
function with_warnings_off(f, ids::AbstractString...)
    saved_all = _WARNINGS_ALL_ON[]
    saved = copy(_WARNING_STATE)
    try
        for id in ids
            warning_off(id)
        end
        return f()
    finally
        _WARNINGS_ALL_ON[] = saved_all
        empty!(_WARNING_STATE)
        merge!(_WARNING_STATE, saved)
    end
end
