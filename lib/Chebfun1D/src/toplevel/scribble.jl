"""
    f = scribble(s)   /   scribble(s, dom)

Port of scribble.m: a complex-valued CHEBFUN writing the text `s` (letters in
upper case, numerals, punctuation and some symbols), parameterised on `[-1, 1]`
(or `dom`), with range in the box `[-1, 1] x [0, 1]` of the complex plane.
One linear piece per pen stroke.  Unsupported characters are skipped with the
warning `CHEBFUN:scribble:unknownChar`.

Example: `f = scribble("The quick brown fox"); CairoMakie.plot(f)` (with CairoMakie.jl).
"""
function scribble(s::AbstractString, dom = nothing)
    chars = collect(s)
    lengthS = length(chars)
    fData = Any[]
    ns = 0  # Store the total number of strokes.

    # Pen strokes through the complex points v (shifted to character j).
    function c(v, j)
        v = ComplexF64.(collect(v))
        cv = Any[]
        for l in 2:length(v)
            # Shift:
            stroke = (v[l-1:l] .+ (j - 1)) .* 2 ./ lengthS .- 1
            # Grab the x- and y-coordinates:
            sr = real.(stroke)
            si = imag.(stroke)
            # Construct the function handle (capturing the current ns):
            ns0 = ns
            push!(cv, t -> (t - ns0) * (sr[2] - sr[1]) + sr[1] +
                           im * ((t - ns0) * (si[2] - si[1]) + si[1]))
            # Count the total number of the strokes:
            ns = ns + 1
        end
        return cv
    end

    for j in 1:lengthS
        ch = uppercase(chars[j])
        t = if ch == 'A'
            c([0, .4+1im, .8, .6+.5im, .2+.5im], j)
        elseif ch == 'B'
            c([0, 1im, .8+.9im, .8+.6im, .5im, .8+.4im, .8+.1im, 0], j)
        elseif ch == 'C'
            c([.8+1im, .8im, .2im, .8], j)
        elseif ch == 'D'
            c([0, .8+.1im, .8+.9im, 1im, 0], j)
        elseif ch == 'E'
            c([.8+1im, 1im, .5im, .5im+.7, .5im, 0, .8], j)
        elseif ch == 'F'
            c([.8+1im, 1im, .5im, .5im+.7, .5im, 0], j)
        elseif ch == 'G'
            c([.8+1im, .8im, .2im, .6, .6+.5im, .4+.5im, .8+.5im], j)
        elseif ch == 'H'
            c([0, 1im, .5im, .5im+.8, .8+1im, .8], j)
        elseif ch == 'I'
            c([0, .8, .4, .4+1im, 1im, .8+1im], j)
        elseif ch == 'J'
            c([0, .4, .4+1im, 1im, .8+1im], j)
        elseif ch == 'K'
            c([0, 1im, .5im, .8+1im, .5im, .8], j)
        elseif ch == 'L'
            c([1im, 0, .8], j)
        elseif ch == 'M'
            c([0, .1+1im, .4, .7+1im, .8], j)
        elseif ch == 'N'
            c([0, 1im, .8, .8+1im], j)
        elseif ch == 'O'
            c([0, 1im, .8+1im, .8, 0], j)
        elseif ch == 'Q'
            c([0, 1im, .8+1im, .8, .6+.2im, .9-.1im, .8, 0], j)
        elseif ch == 'P'
            c([0, 1im, .8+1im, .8+.5im, .5im], j)
        elseif ch == 'R'
            c([0, 1im, .8+1im, .8+.6im, .5im, .8], j)
        elseif ch == 'S'
            c([.8+1im, .9im, .6im, .8+.4im, .8+.1im, 0], j)
        elseif ch == 'T'
            c([.4, .4+1im, 1im, .8+1im], j)
        elseif ch == 'U'
            c([1im, .1, .7, .8+1im], j)
        elseif ch == 'V'
            c([1im, .4, .8+1im], j)
        elseif ch == 'W'
            c([1im, .2, .4+1im, .6, .8+1im], j)
        elseif ch == 'X'
            c([1im, .8, .4+.5im, .8+1im, 0], j)
        elseif ch == 'Y'
            c([1im, .4+.5im, .8+1im, .4+.5im, .4], j)
        elseif ch == 'Z'
            c([1im, .8+1im, 0, .8], j)
            # Numerals
        elseif ch == '0'
            c([0, 1im, .8+1im, 0, .8, .8+1im], j)
        elseif ch == '1'
            c([0, .8, .4, .4+1im, .1+.8im], j)
        elseif ch == '2'
            c([.8, 0, .5im, .8+.5im, .8+1im, 1im], j)
        elseif ch == '3'
            c([1im, .8+1im, .8+.5im, .1+.5im, .8+.5im, .8, 0], j)
        elseif ch == '4'
            c([1im, .5im, .8+.5im, .8+1im, .8], j)
        elseif ch == '5'
            c([.8+1im, 1im, .5im, .8+.5im, .8, 0], j)
        elseif ch == '6'
            c([.8+1im, 1im, 0, .8, .8+.5im, .5im], j)
        elseif ch == '7'
            c([1im, .8+1im, .2], j)
        elseif ch == '8'
            c([1im, .8+1im, .8, 0, .5im, 1im, .5im, .8+.5im], j)
        elseif ch == '9'
            c([.8, .8+1im, 1im, .5im, .8+.5im], j)
            # Punctuation
        elseif ch == '.'
            c([0, .05, .05+.05im, .05im, 0], j)
        elseif ch == ','
            c([-0.1-.15im, -.05-.15im, .1+.05im, .05+.05im, -.1-.15im], j)
        elseif ch == ';'
            [c([-0.1-.15im, -.05-.15im, .1+.05im, .05+.05im, -.1-.15im] .+ (.375+.3im), j);
             c([.05, .1, .1+.05im, .05+.05im, .05] .+ (.375+.7im), j)]
        elseif ch == ':'
            [c([0, .05, .05+.05im, .05im, 0] .+ (.375+.3im), j);
             c([0, .05, .05+.05im, .05im, 0] .+ (.375+.7im), j)]
        elseif ch == '?'
            [c([.6im, 1im, .8+1im, .8+.5im, .4+.5im, .4+.2im], j);
             c([.35, .45, .45+.05im, .35+.05im, .35], j)]
        elseif ch == '!'
            [c([.4+1im, .4+.2im], j); c([.35, .45, .45+.05im, .35+.05im, .35], j)]
        elseif ch == '\''
            c([.3+.7im, .4+1im], j)
        elseif ch == '"'
            [c([.33+.8im, .33+1im], j); c([.66+.8im, .66+1im], j)]
        elseif ch == '`'
            c([.5+.7im, .4+1im], j)
        elseif ch == '_'
            c([-.1, .9], j)
        elseif ch == ' '
            Any[]  # Space
            # Parentheses
        elseif ch == ')'
            c([.3+1im, .4+.9im, .5+.75im, .5+.25im, .4+.1im, .3], j)
        elseif ch == '('
            c([.5+1im, .4+.9im, .3+.75im, .3+.25im, .4+.1im, .5], j)
        elseif ch == '['
            c([.5, .3, .3+1im, .5+1im], j)
        elseif ch == ']'
            c([.3, .5, .5+1im, .3+1im], j)
        elseif ch == '{'
            c([.5, .4+.1im, .4+.4im, .3+.5im, .4+.6im, .4+.9im, .5+1im], j)
        elseif ch == '}'
            c([.3, .4+.1im, .4+.4im, .5+.5im, .4+.6im, .4+.9im, .3+1im], j)
            # Symbols (math)
        elseif ch == '-'
            c([.1+.5im, .7+.5im], j)
        elseif ch == '+'
            c([.5im, .8+.5im, .4+.5im, .4+.9im, .4+.1im], j)
        elseif ch == '*'
            [c([.4+.7im, .4+.9im], j); c([.32+.73im, .48+.87im], j);
             c([.48+.73im, .32+.87im], j)]
        elseif ch == '/'
            c([.2, .6+1im], j)
        elseif ch == '^'
            c([.2+.7im, .4+1im, .6+.7im], j)
        elseif ch == '='
            [c([.1+.4im, .7+.4im], j); c([.1+.6im, .7+.6im], j)]
        elseif ch == '<'
            c([.6+.3im, .2+.5im, .6+.7im], j)
        elseif ch == '>'
            c([.2+.3im, .6+.5im, .2+.7im], j)
            # Symbols (other)
        elseif ch == '\\'
            c([.6, .2+1im], j)
        elseif ch == '|'
            c([.4, .4+1im], j)
        elseif ch == '%'
            [c([.1, .7+1im], j); c(3 .* [0, .05, .05+.05im, .05im, 0] .+ (.2+.85im), j);
             c(3 .* [0, .05, .05+.05im, .05im, 0] .+ (.5+.05im), j)]
        elseif ch == '#'
            [c([.3+.1im, .3+.9im], j); c([.5+.1im, .5+.9im], j); c([.2+.3im, .6+.3im], j);
             c([.2+.7im, .6+.7im], j)]
        elseif ch == '~'
            c([.2+.45im, .3+.55im, .5+.45im, .6+.55im], j)
        elseif ch == '@'
            c([.8, 0, 1im, .8+1im, .8+.25im, .2+.25im, .2+.75im, .6+.75im, .6+.25im], j)
        elseif ch == '$'
            [c([.8+1im, .9im, .6im, .8+.4im, .8+.1im, 0], j); c([.4, .4+1im], j)]
        elseif ch == '£' || ch == '�'
            c([.8+1im, .3+1im, .2+.5im, .5+.5im, .5im, .2+.5im, .2, 0.1, .8], j)
        elseif ch == '&'
            c([.8, .7im, 1im, .7+1im, .7+.7im, .3im, 0, .4, .8+.27im], j)
        else
            cheb_warn("CHEBFUN:scribble:unknownChar",
                      "\"$(chars[j])\" is not supported by scribble. (But please feel " *
                      "free write it and email it to help@chebfun.org)")
            Any[]
        end
        if !isempty(t)
            append!(fData, t)
        end
    end

    # Construct the CHEBFUN representation of the text:
    f = chebfun(fData, collect(0.0:ns))

    # Rescale the ends to [-1 1] (or a given domain):
    if dom === nothing
        dom = [-1, 1]
    end
    f = newDomain(f, dom)
    return f
end
