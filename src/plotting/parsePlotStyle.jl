# Port of @chebfun/parsePlotStyle.m.

# MATLAB strncmpi(s, opt, n) for a scalar option (false for non-strings, and
# when either string is shorter than n).
function _mstrncmpi(s, opt::AbstractString, n::Integer)
    _isstr(s) || return false
    s = _mstr(s)
    (length(s) < n || length(opt) < n) && return false
    return lowercase(first(s, n)) == lowercase(first(opt, n))
end

_iscellarg(x) = x isa Tuple || (x isa AbstractVector && !(eltype(x) <: Number) && !isempty(x))

"""
    lineStyle, pointStyle, jumpStyle, deltaStyle, out = chebfun_parsePlotStyle(varargin...)

Port of `chebfun.parsePlotStyle`: strip the plotting options that apply to
the whole plot from the inputs of PLOT.  Options for the line part
(`'LineStyle'`, `'LineWidth'`) are returned in `lineStyle`, options for the
discrete points (`'Marker'`, `'MarkerSize'`, `'MarkerFaceColor'`,
`'MarkerEdgeColor'`) in `pointStyle`, the `'JumpLine'` and `'DeltaLine'`
options (parsed into name-value pairs) in `jumpStyle` and `deltaStyle`
(`'Color'` goes to the line, point and jump styles), and all other inputs in
`out`.  All outputs are `Vector{Any}`s of MATLAB-style arguments.  (Option
names are matched on their first 5 (line) or 6 (point) characters, as in
MATLAB.)  A MATLAB cell array value (e.g. `'jumpline', {'b--', 'LineWidth',
2}`) is a Julia vector or tuple.
"""
function chebfun_parsePlotStyle(varargin...)
    lineOpts = ("LineStyle", "LineWidth")
    pointOpts = ("Marker", "MarkerSize", "MarkerFaceColor", "MarkerEdgeColor")

    # Initialise:
    lineStyle = Any[]
    pointStyle = Any[]

    # Do JumpLine and DeltaLine first.
    jumpStyle, deltaStyle, varargin = _parsePlotStyle_parseLineStyle(varargin...)

    k = 1  # Look at all remaining arguments.
    while k < length(varargin)
        vk = varargin[k]

        # Using strncmp() here is technically incorrect, but it's easier than
        # writing the code to properly do the name matching, and it's highly
        # unlikely that it will ever actually cause us any problems.
        if any(_mstrncmpi(vk, o, 5) for o in lineOpts)
            # Line option:
            append!(lineStyle, Any[vk, varargin[k+1]])
            deleteat!(varargin, k:k+1)
        elseif any(_mstrncmpi(vk, o, 6) for o in pointOpts)
            # Point option:
            append!(pointStyle, Any[vk, varargin[k+1]])
            deleteat!(varargin, k:k+1)
        elseif _mstrcmpi(vk, "color")
            # Option for all:
            append!(lineStyle, Any[vk, varargin[k+1]])
            append!(pointStyle, Any[vk, varargin[k+1]])
            append!(jumpStyle, Any[vk, varargin[k+1]])
            deleteat!(varargin, k:k+1)
        else
            k = k + 1
        end
    end

    # Assign the remaining arguments to OUT:
    out = varargin
    return lineStyle, pointStyle, jumpStyle, deltaStyle, out
end

# Parse 'jumpline' and 'deltaLine' style for CHEBFUN plot functions.
function _parsePlotStyle_parseLineStyle(varargin...)
    varargin = collect(Any, varargin)
    jumpStyle = Any[]
    deltaStyle = Any[]
    N = length(varargin)
    k = 1
    while k <= N
        # Loop and look for 'jumpline' or 'deltaline':
        if _mstrcmpi(varargin[k], "jumpline")
            # Parse the style string:
            jumpStyle = _parsePlotStyle_parseStyle(varargin[k+1])
            deleteat!(varargin, k:k+1)
            N = N - 2
        elseif _mstrcmpi(varargin[k], "deltaline")
            # Parse the style string:
            deltaStyle = _parsePlotStyle_parseStyle(varargin[k+1])
            deleteat!(varargin, k:k+1)
            N = N - 2
        end
        # (As in MATLAB, the argument following a removed pair is skipped.)
        k = k + 1
    end
    return jumpStyle, deltaStyle, varargin
end

# Parse style string for plotting into a vector of name-value pairs.
function _parsePlotStyle_parseStyle(styleString)
    if _iscellarg(styleString)
        styleCell = collect(Any, styleString)
        styleArgs, isValidStyle = _parsePlotStyle_parseMATLABLineStyle(styleCell[1])
        if isValidStyle
            # Forgive " 'jumpline', {'b--', ...} " by manually inserting styles.
            return Any[styleArgs; styleCell[2:end]]
        else
            return styleCell
        end
    end

    style, _ = _parsePlotStyle_parseMATLABLineStyle(styleString)

    # 'off' overrides everything else.
    if any(_mstrcmpi(styleString, s) for s in ("none", "off", ""))
        style = Any["LineStyle", "none"]
    end
    return style
end

# Validate and break a MATLAB line style into its pieces: returns the vector of
# 'LineStyle', 'Marker' and 'Color' keyword pairs and whether the string was a
# well-formed MATLAB line style.  (As MATLAB's regexp-based code, all matches
# of each kind are appended, but only the first one is removed from the string.)
function _parsePlotStyle_parseMATLABLineStyle(str)
    styleArgs = Any[]
    _isstr(str) || return styleArgs, false
    str = _mstr(str)

    # Line style.  (This MUST be done first for '-.' to be parsed correctly.)
    str, line = _parsePlotStyle_regexpcut(str, r"--|-\.|-|:")
    if !isempty(line)
        append!(styleArgs, Any["LineStyle"; line])
    end

    # Marker style.
    str, marker = _parsePlotStyle_regexpcut(str, r"[.ox+*sdv^<>ph]")
    if !isempty(marker)
        append!(styleArgs, Any["Marker"; marker])
    end

    # Point style.
    str, color = _parsePlotStyle_regexpcut(str, r"[bgrcmykw]")
    if !isempty(color)
        append!(styleArgs, Any["Color"; color])
    end

    isValidStyle = isempty(str)
    return styleArgs, isValidStyle
end

# [indS, indE, ~, match] = regexp(str, pat); str(indS:indE) = [] (MATLAB's
# colon with vector operands uses their first elements).
function _parsePlotStyle_regexpcut(str::String, pat::Regex)
    ms = collect(eachmatch(pat, str))
    isempty(ms) && return str, String[]
    m1 = ms[1]
    indS = m1.offset
    indE = m1.offset + ncodeunits(m1.match) - 1
    str = str[1:prevind(str, indS)] * str[nextind(str, indE):end]
    return str, String[m.match for m in ms]
end
