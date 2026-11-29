# Display of @chebfun objects: display.m, disp.m, dispData.m.
#
# MATLAB's DISPLAY(F) prints "F =" followed by DISP(F).  In Julia the REPL
# display (`show(io, MIME"text/plain"(), f)`) prints the DISP text; `disp(f)`
# prints it to stdout.  The output follows MATLAB's "format compact" (no
# extra blank lines).  The two-argument `show(io, f)` (used e.g. inside
# arrays) prints a one-line summary.

"""
    disp(f)
    disp(io, f)

Port of @chebfun/disp.m: print the CHEBFUN `f` (domain, length and endpoint
values of each piece, vertical scale, delta functions, exponents), as MATLAB
does in "format compact".  Array-valued CHEBFUNs are shown column by column.
Note that the vertical scale displayed is `vscale(f, "sup")`.
"""
disp(f::AbstractChebfun) = disp(stdout, f)
disp(io::IO, f::AbstractChebfun) = print(io, _disp_string(f))

function _disp_string(f::AbstractChebfun)
    # Trivial case: (empty chebfun)
    if isempty(f)
        return "   empty chebfun\n"
    end
    # Convert array-valued CHEBFUN to a quasimatrix for unified output.
    if numColumns(f) > 1 && numel(f) == 1
        f = cheb2quasi(f)
    end
    # Transpose information:
    columnString = _quasimatrix_col(f, 1).isTransposed ? "row" : "column"
    if numel(f) == 1
        # Call the column display subfunction:
        return _disp_colDisp(f, columnString)
    end
    s = ""
    for k in 1:numel(f)
        # Call the column display subfunction:
        s *= _disp_colDisp(f.columns[k], columnString * string(k))
    end
    return s
end

function _disp_colDisp(f::ChebFun, columnString)
    # Initialise s for this column:
    s = "   chebfun "
    # Number of pieces (i.e., funs) information:
    numFuns = length(f.funs)
    if numFuns > 1
        s *= columnString * " (" * string(numFuns) * " smooth pieces)"
    else
        s *= columnString * " (1 smooth piece)"
    end
    # Extra information:
    extraItem, extraData = dispData(f)
    # Loop through each of the funs to display the following information:
    s *= @sprintf("\n       interval       length     endpoint values %s\n", extraItem)
    len = zeros(Int, numFuns)
    for j in 1:numFuns
        len[j] = length(f.funs[j])
        ed = extraData[j] === nothing ? "" : extraData[j]
        if !isreal(f.funs[j])
            # For complex-valued funs, we don't display the values.
            s *= @sprintf("[%8.2g,%8.2g]   %6d     complex values %s\n",
                          f.domain[j], f.domain[j+1], len[j], ed)
        else
            # Grab values at endpoints:
            endvals = Float64[real(first(get(f.funs[j], :lval))),
                              real(first(get(f.funs[j], :rval)))]
            # Tweak the endpoint values: (This prevents -0 and +0)
            if !any(isnan, endvals)
                endvals[endvals .== 0] .= 0.0
            end
            # Print information to screen:
            s *= @sprintf("[%8.2g,%8.2g]   %6d  %8.2g %8.2g %s\n",
                          f.domain[j], f.domain[j+1], len[j], endvals[1], endvals[2], ed)
        end
    end
    # Display vscale:
    s *= @sprintf("vertical scale = %3.2g ", vscale(f, "sup"))
    # Display total length for piecewise chebfuns:
    if numFuns > 1
        s *= @sprintf("   Total length = %d", sum(len))
    end

    # Display for delta functions:  (MATLAB calls get(f, 'deltas'), which is
    # empty for a CHEBFUN without DELTAFUNs.)
    out = isdelta(f) ? get(f, "deltas") : zeros(0, 0)
    if !isempty(out)
        deltaLoc = out[1, :]
        deltaMag = out[2:end, :]
        s *= "\nDelta functions:\n"
        m = size(deltaMag, 1)
        n = size(deltaMag, 2)
        for i in 1:m
            for j in 1:n
                s *= @sprintf("%8.2g", real(deltaMag[i, j]))
            end
            s *= "\n"
        end
        s *= "Locations:\n"
        for v in deltaLoc
            s *= @sprintf("%8.2g", real(v))
        end
    end
    s *= "\n"
    return s
end

"""
    name, data = dispData(f)

Port of @chebfun/dispData.m: extra information about the FUNs of the CHEBFUN
`f` used by DISP.  `name` is the extra column header and `data[j]` the extra
text for FUN `j` (`nothing` if there is none).  So far the only extra
information is the endpoint exponents (or the name of the first extra item
of the FUNs, e.g. "trig" or "deltas").
"""
function dispData(f::ChebFun)
    # Number of pieces (i.e., funs) information:
    numFuns = length(f.funs)
    # Collect information about the exponents:
    exps = zeros(numFuns, 2)
    infoJ = nothing
    # Loop over each FUN:
    for j in 1:numFuns
        infoJ = dispData(f.funs[j])
        if infoJ !== nothing && !isempty(infoJ)
            for infoJK in infoJ
                if lowercase(String(infoJK.name)) == "exponents"
                    exps[j, :] = vec(collect(infoJK.data))
                end
            end
        end
    end
    # Organize the output which will be passed to DISPLAY:
    name = " "
    data = Vector{Any}(nothing, numFuns)
    # So far, the only extra information is exponents:
    if any(exps .!= 0)
        name = "  endpoint exponents"
        for j in 1:numFuns
            data[j] = "        " * "[" * strip(@sprintf("%2.2g", exps[j, 1])) * "      " *
                      strip(@sprintf("%2.2g", exps[j, 2])) * "]" * "  "
        end
    elseif infoJ !== nothing && !isempty(infoJ)
        name = String(infoJ[1].name)
    end
    return name, data
end

function Base.show(io::IO, ::MIME"text/plain", f::AbstractChebfun)
    print(io, chomp(_disp_string(f)))
end

function Base.show(io::IO, f::ChebFun)
    if isempty(f)
        print(io, "empty chebfun")
        return
    end
    s = f.isTransposed ? "row" : "column"
    m = numColumns(f)
    cols = m > 1 ? " ($m columns)" : ""
    nf = length(f.funs)
    pieces = nf > 1 ? "$nf smooth pieces" : "1 smooth piece"
    @printf(io, "chebfun %s%s on [%g, %g] (%s, length %d)", s, cols, f.domain[1],
            f.domain[end], pieces, length(f))
end

function Base.show(io::IO, F::Quasimatrix)
    s = _quasimatrix_col(F, 1).isTransposed ? "row" : "column"
    d = _quasimatrix_col(F, 1).domain
    @printf(io, "%s quasimatrix (%d columns) on [%g, %g]", s, numel(F), d[1], d[end])
end
