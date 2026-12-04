# Port of @stringParser: stringParser.m, str2anon.m, lexer.m, parser.m,
# tree2prefix.m, pref2inf.m, parSimp.m, splitTree.m, splitTreeEIG.m,
# splitTreePDE.m.
#
# The STRINGPARSER class converts a string on 'natural syntax' format (as
# typed in the fields of CHEBGUI, or passed to CHEBOP: "u'' + sin(u) = x")
# to a MATLAB anonymous function string ("@(x,u) diff(u,2)+sin(u)-x").  It is
# never instantiated: its static methods are the functions `stringParser_*`.
#
# MATLAB's VECTORIZE and SYMVAR built-ins are reimplemented from their
# documented behaviour (checked against MATLAB R2025a).  MATLAB then EVALs the
# anonymous function string; in Julia, `stringParser_anon2fun` interprets it
# (see the end of this file).

# ------------------------------------------------------------ constructor --
"""
    stringParser()

Port of the (trivial) STRINGPARSER constructor: objects of this class are
never used; see `stringParser_str2anon`.
"""
stringParser(varargin...) = nothing

# ------------------------------------------------ MATLAB built-in helpers --
"""
    _stringParser_vectorize(s)

MATLAB `vectorize(s)` for a string: insert a `.` before any `*`, `/` or `^`
not already preceded by a `.`.
"""
function _stringParser_vectorize(s::AbstractString)
    c = collect(s)
    out = Char[]
    for (k, ch) in enumerate(c)
        if ch in ('*', '/', '^') && !(k > 1 && c[k-1] == '.')
            push!(out, '.')
        end
        push!(out, ch)
    end
    return String(out)
end

"""
    _stringParser_symvar(s)

MATLAB `symvar(s)`: the identifiers in the expression `s` other than `i`,
`j`, `pi`, `inf`, `nan` and `eps` (fields after a `.` and the letters of
numeric literals such as `1e-2` or `2i` are not identifiers), sorted
alphabetically and unique.
"""
function _stringParser_symvar(s::AbstractString)
    c = collect(s)
    n = length(c)
    names = String[]
    k = 1
    while k <= n
        ch = c[k]
        if isdigit(ch) || (ch == '.' && k < n && isdigit(c[k+1]))
            # A numeric literal (with exponent and imaginary unit).
            m = match(r"^([0-9]*\.?[0-9]*)([eE][+-]?[0-9]+)?[ij]?", String(c[k:end]))
            k += max(length(m.match), 1)
        elseif ('a' <= ch <= 'z') || ('A' <= ch <= 'Z')
            j = k
            while j < n && (isletter(c[j+1]) || isdigit(c[j+1]) || c[j+1] == '_')
                j += 1
            end
            name = String(c[k:j])
            # Fields (after a '.') are not variables.
            if !(k > 1 && c[k-1] == '.') &&
               !(name in ("i", "j", "pi", "inf", "Inf", "nan", "NaN", "eps"))
                push!(names, name)
            end
            k = j + 1
        else
            k += 1
        end
    end
    return sort(unique(names))
end

# ------------------------------------------------------------------ lexer --
const _STRINGPARSER_STRFUN1 = ["sin", "cos", "tan", "cot", "sec", "csc",
    "sinh", "cosh", "tanh", "coth", "sech", "csch",
    "asin", "acos", "atan", "acot", "asec", "acsc",
    "asinh", "acosh", "atanh", "acoth", "asech", "acsch",
    "hypot",
    "asind", "acosd", "atand", "acotd", "asecd", "acscd", "sind", "cosd",
    "tand", "cotd", "secd", "cscd",
    "sqrt", "exp", "expm1", "heaviside", "log", "log10", "log2", "log1p",
    "realsqrt", "reallog",
    "abs", "sign", "var", "std",
    "erf", "erfc", "erfcx", "erfinv", "erfcinv"]
const _STRINGPARSER_STRFUN2 = ["airy", "besselj", "cumsum", "diff", "power", "mean",
    "eq", "ne", "ge", "gt", "le", "lt", "jump"]
const _STRINGPARSER_STRFUN3 = ["feval", "fred", "volt", "sum", "integral"]
const _STRINGPARSER_STRARG = ["left", "right", "onevar", "start", "end"]

# The type of the current token (MATLAB subfunction myFindType of lexer.m).
function _stringParser_findType(c::Char, prevtype)
    if isdigit(c)
        return "num"
    elseif (prevtype == "operator" || prevtype == "unary") && (c == '+' || c == '-')
        # We want to treat unary operators especially
        return "unary"
    elseif ('A' <= c <= 'Z') || ('a' <= c <= 'z') || c == '_'
        return "char"
    elseif c == '.'
        # We need to be able to distinguish between doubles and operators
        return "point"
    elseif c in ('=', '+', '-', '*', '/', '.', '^', '(', ')', '>', '<', '~')
        return "operator"
    elseif c == '\''
        return "deriv"
    elseif c == ','
        return "comma"
    else
        return "error"
    end
end

# MATLAB regexp(str, regex, 'match', 'start', 'end'), first match.
function _stringParser_firstmatch(re, s::Vector{Char})
    m = match(re, String(s))
    m === nothing && return nothing
    return m.match, m.offset, m.offset + length(m.match) - 1
end

"""
    out, varNames, pdeVarNames, eigVarNames, indVarNames = _stringParser_lexer(str, problemType)

Port of the private static method stringParser.lexer: lexical analysis of
the string `str` (problemType "bvp", "ivp", "eig" or "pde").  `out` is a
vector of (token, label) pairs ending with `("", "\$")`; `varNames` the
dependent variables, `pdeVarNames` the variables with a time subscript
(u_t), `eigVarNames` the eigenvalue parameters (l, lam, lambda) and
`indVarNames` the names of the independent variables (r, t or x; and the
time variable for PDEs).
"""
function _stringParser_lexer(str, problemType)
    out = Tuple{String,String}[]
    # Remove all whitespace
    str = replace(String(str), " " => "")
    # Remove trailing commas
    if !isempty(str) && str[end] == ','
        str = str[1:end-1]
    end
    # Change quotes (") to two apostrophes ('')
    str = replace(str, "\"" => "''")
    # Change backticks (`) to two apostrophes ('')
    str = replace(str, "`" => "'")
    # Change two minuses to one +, etc
    s = collect(str)
    k = 1
    while k < length(s) - 1
        if s[k] == '-'
            if s[k+1] == '-'
                s[k] = '+'
                deleteat!(s, k + 1)
            elseif s[k+1] == '+'
                deleteat!(s, k + 1)
            else
                k += 1
            end
        elseif s[k] == '+'
            if s[k+1] == '-'
                s[k] = '-'
                deleteat!(s, k + 1)
            elseif s[k+1] == '+'
                deleteat!(s, k + 1)
            else
                k += 1
            end
        else
            k += 1
        end
    end
    # Vectorize the string
    str = _stringParser_vectorize(String(s))

    # Obtain the name of possible variables (temporarily replacing
    # parentheses, as u would not be a variable in u(1)):
    excludedNames = vcat(_STRINGPARSER_STRFUN1, _STRINGPARSER_STRFUN2, _STRINGPARSER_STRFUN3,
                         _STRINGPARSER_STRARG, ["true", "false"])
    strtmp = replace(str, "(" => "+", ")" => "+", "'" => "")
    varNames = filter(v -> !(v in excludedNames), _stringParser_symvar(strtmp))
    varNames = sort(unique(varNames))

    # Potential pdeVarNames and lambda variables
    pdeVarNames = String[]
    eigVarNames = String[]
    indVarNames = ["", ""]
    pdeSubScript = ""

    # r, x and t are reserved for independent variables
    xExists = "x" in varNames
    tExists = "t" in varNames
    rExists = "r" in varNames
    filter!(v -> !(v in ("x", "t", "r")), varNames)

    # Add $ to the end of the string to mark its end
    s = collect(str * "\$")
    # In order to spot unary operators we need the type of the previous token.
    prevType = "operator"
    while !(length(s) == 1 && s[1] == '$')
        char1 = s[1]
        type = _stringParser_findType(char1, prevType)
        exprEnd = 1
        if type == "num"
            # Obtain the numbers continuously, their start and end positions.
            m, _, e = _stringParser_firstmatch(
                r"[\+\-]?(([0-9]+(\.[0-9]*)?|\.[0-9]+)([eE][\+\-]?[0-9]+)?[ij]?)", s)
            nextnum = m
            exprEnd = e
            nextChar = s[e+1]
            # 2*3 becomes 2.*3 as we vectorize, but the . is a part of the
            # operator, not of the number.
            if nextnum[end] == '.' && nextChar in ('+', '-', '*', '/', '^')
                nextnum = nextnum[1:end-1]
                exprEnd = e - 1
            end
            # Combine 1i, 1.32i etc. into one token.
            if nextChar == 'i' || nextChar == 'j'
                nextnum = nextnum * nextChar
                exprEnd = e + 1
            end
            push!(out, (nextnum, "NUM"))
        elseif type == "unary"
            exprEnd = 1
            if char1 == '+'
                push!(out, (string(char1), "UN+"))
            elseif char1 == '-'
                push!(out, (string(char1), "UN-"))
            end
        elseif type == "point"
            # Check the next symbol: an operator (e.g. .*) or a double (.1)?
            char2 = s[2]
            type2 = _stringParser_findType(char2, prevType)
            if type2 == "num"       # We have a floating point number
                m, _, e = _stringParser_firstmatch(r"[0-9]+([eE][\+\-]?[0-9]+)?[ij]?", s)
                nextnum = "." * m
                exprEnd = e
                push!(out, (nextnum, "NUM"))
            elseif type2 == "operator"   # We have a pointwise operator
                exprEnd = 2
                if char2 == '+'
                    push!(out, (".+", "OP+"))
                elseif char2 == '-'
                    push!(out, (".-", "OP-"))
                elseif char2 == '*'
                    push!(out, (".*", "OP*"))
                elseif char2 == '/'
                    push!(out, ("./", "OP/"))
                elseif char2 == '^'
                    push!(out, (".^", "OP^"))
                end
            end
        elseif type == "operator"
            # *, / and ^ never reach this far as the string is vectorized.
            exprEnd = 1
            char2 = s[2]
            if char1 == '+'
                push!(out, ("+", "OP+"))
            elseif char1 == '-'
                push!(out, ("-", "OP-"))
            elseif char1 == '('
                push!(out, ("(", "LPAR"))
            elseif char1 == ')'
                push!(out, (")", "RPAR"))
            elseif char1 == '='
                if char2 == '='
                    exprEnd = 2
                    push!(out, ("==", "OP=="))
                else
                    push!(out, ("=", "OP="))
                end
            elseif char1 == '>'
                if char2 == '='
                    exprEnd = 2
                    push!(out, (">=", "OP>="))
                else
                    push!(out, (">", "OP>"))
                end
            elseif char1 == '<'
                if char2 == '='
                    exprEnd = 2
                    push!(out, ("<=", "OP<="))
                else
                    push!(out, ("<", "OP<"))
                end
            elseif char1 == '~'
                if char2 == '='
                    exprEnd = 2
                    push!(out, ("~=", "OP~="))
                else
                    cheb_error("CHEBFUN:STRINGPARSER:lexer:UnsupportedOperator",
                               "Unsupported operator ~.")
                end
            end
        elseif type == "deriv"
            # The derivative symbol '
            m, st, e = _stringParser_firstmatch(r"'+", s)
            exprEnd = e
            order = e - st + 1
            push!(out, (m, "DER$(order)"))
        elseif type == "char"
            m, _, e = _stringParser_firstmatch(r"[a-zA-Z_][a-zA-Z_0-9]*", s)
            nextString = m
            exprEnd = e
            if nextString == "pi"
                # pi is treated as a number
                push!(out, (nextString, "NUM"))
            elseif lowercase(String(problemType)) == "eig" && nextString in ("l", "lam", "lambda")
                # l, lam and lambda for e-value problems
                push!(out, (nextString, "LAMBDA"))
                # Remove the lambda from the list of variables.
                filter!(v -> v != nextString, varNames)
                push!(eigVarNames, nextString)
            elseif nextString in varNames
                # Variables with a time derivative attached are treated
                # separately.
                if !occursin('_', nextString)
                    push!(out, (nextString, "VAR"))
                else
                    push!(out, (nextString, "PDEVAR"))
                    filter!(v -> v != nextString, varNames)
                    push!(pdeVarNames, nextString)
                    undersLoc = findfirst('_', nextString)
                    pdeSubScript = nextString[undersLoc+1:end]
                end
            elseif nextString in _STRINGPARSER_STRFUN1
                push!(out, (nextString, "FUNC1"))
            elseif nextString in _STRINGPARSER_STRARG
                # 'left' or 'right', which are args for FEVAL.
                push!(out, ("'" * nextString * "'", "STR"))
            elseif nextString in _STRINGPARSER_STRFUN2
                push!(out, (nextString, "FUNC2"))
            elseif nextString in _STRINGPARSER_STRFUN3
                push!(out, (nextString, "FUNC3"))
            else
                # Not a function nor the variable we differentiate with
                # respect to: treated as a number.
                push!(out, (nextString, "INDVAR"))
            end
        elseif type == "comma"
            push!(out, (string(char1), "COMMA"))
        elseif type == "error"
            cheb_error("CHEBFUN:STRINGPARSER:lexer:unknownType",
                       "Invalid token '$(char1)' in input.\nChebgui does not support " *
                       "'$(char1)' in its input fields.")
        end
        prevType = type
        # Special case if we have ) as we DON'T want unary operators then
        if char1 == ')'
            prevType = "char"
        end
        # Throw away from string what we have already scanned
        deleteat!(s, 1:exprEnd)
    end
    push!(out, ("", "\$"))

    # Check whether we have too many independent variables.
    if lowercase(String(problemType)) == "pde" && (rExists + tExists + xExists) > 2
        cheb_error("CHEBFUN:STRINGPARSER:lexer:tooManyIndVars",
                   "Too many independent variables in input.")
    elseif (rExists + tExists + xExists) > 1   # (also for PDEs, as in MATLAB)
        cheb_error("CHEBFUN:STRINGPARSER:lexer:tooManyIndVars",
                   "Too many independent variables in input.")
    end
    if rExists
        indVarNames[1] = "r"
    elseif tExists
        indVarNames[1] = "t"
    elseif xExists
        indVarNames[1] = "x"
    end
    indVarNames[2] = String(problemType) == "pde" ? pdeSubScript : ""
    return out, varNames, pdeVarNames, eigVarNames, indVarNames
end

# ----------------------------------------------------------------- parser --
# Syntax trees are MStructs with fields `center` (a (symbol, label) pair),
# `pdeflag`, and `left`, `right`, `arg` (subtrees).  As MATLAB struct arrays
# on the parser stack share their fields, a field missing in a tree pushed
# onto a non-empty stack is added with value `nothing` (MATLAB []).
mutable struct _StringParserState
    NEXT::String
    COUNTER::Int
    LEX::Vector{Tuple{String,String}}
    STACK::Vector{MStruct}
end

_stringParser_reportError(id, msg) = cheb_error("CHEBFUN:" * id, msg)

function _stringParser_advance(P)
    P.COUNTER += 1
    P.NEXT = P.LEX[P.COUNTER][2]
    return nothing
end

function _stringParser_match(P, label)
    m = (label == P.NEXT)
    # If we found a match and are not at the end of output, advance.
    if m && label != "\$"
        _stringParser_advance(P)
    end
    return m
end

function _stringParser_push(P, new::MStruct)
    if isempty(P.STACK)
        P.STACK = MStruct[new]
    else
        # Ensure number of fields matches (MATLAB mergeFields)
        new = copy(new)
        fa = fieldnames_m(P.STACK[1])
        fb = fieldnames_m(new)
        for f in fa
            isfield(new, f) || setproperty!(new, f, nothing)
        end
        for f in fb
            if !isfield(P.STACK[1], f)
                for s in P.STACK
                    setproperty!(s, f, nothing)
                end
            end
        end
        push!(P.STACK, new)
    end
    return nothing
end

function _stringParser_pop(P)
    # Throw a sensible error if we have an empty stack
    if isempty(P.STACK)
        _stringParser_reportError("Parse:end", "Syntax error in input expression (Empty stack)")
    end
    return pop!(P.STACK)
end

_stringParser_node(pairs...) = MStruct(pairs...)

"""
    parseOut = _stringParser_parser(lexIn)

Port of the private static method stringParser.parser: an LL(1) parser for
the tokens produced by the lexer; returns the syntax tree.  The grammar:

    ExpA  -> ExpA COMMA Exp0 | Exp0
    Exp0  -> Exp0 OP= Exp05 | Exp05
    Exp05 -> Exp05 OPREL Exp1 | Exp1          (OPREL: > >= < <=)
    Exp1  -> Exp1 OP+ Exp2 | Exp1 OP- Exp2 | Exp2
    Exp2  -> Exp2 OP* Exp3 | Exp2 OP/ Exp3 | Exp3
    Exp3  -> Exp3 OP^ Exp4 | Exp4
    Exp4  -> UN+ Exp4 | UN- Exp4 | Exp5
    Exp5  -> NUM | INDVAR | PDEVAR | LAMBDA | VAR | VAR ExpDer
           | VAR LPAR ExpList RPAR | VAR ExpDer LPAR ExpList RPAR
           | FUNC1 LPAR Exp1 RPAR | FUNC2 LPAR Exp1 COMMA Exp1 RPAR
           | FUNC3 LPAR Exp1 COMMA Exp1 COMMA Exp1 RPAR | LPAR Exp1 RPAR
    ExpDer -> DER | (empty)
    ExpList -> Exp1 | Exp1 COMMA STR
"""
function _stringParser_parser(lexIn)
    P = _StringParserState(lexIn[1][2], 1, lexIn, MStruct[])
    # Our expression can only start with certain labels.
    validTypes = ("NUM", "VAR", "INDVAR", "PDEVAR", "LAMBDA",
                  "FUNC1", "FUNC2", "FUNC3", "UN-", "UN+", "LPAR")
    if P.NEXT in validTypes
        # Enter the recursion and check for successful termination.
        _stringParser_parseExpA(P)
        success = _stringParser_match(P, "\$")
        if !success
            _stringParser_reportError("Parse:end", "Input expression ended in unexpected manner.")
        end
    else
        _stringParser_reportError("Parse:start", "Input field started with unaccepted symbol.")
    end
    # Return the stored stack
    return length(P.STACK) == 1 ? P.STACK[1] : P.STACK
end

function _stringParser_parseExpA(P)
    _stringParser_parseExp0(P)
    _stringParser_parseExpApr(P)
end
function _stringParser_parseExp0(P)
    _stringParser_parseExp05(P)
    _stringParser_parseExp0pr(P)
end
function _stringParser_parseExp05(P)
    _stringParser_parseExp1(P)
    _stringParser_parseExp05pr(P)
end
function _stringParser_parseExp1(P)
    _stringParser_parseExp2(P)
    _stringParser_parseExp1pr(P)
end
function _stringParser_parseExp2(P)
    _stringParser_parseExp3(P)
    _stringParser_parseExp2pr(P)
end
function _stringParser_parseExp3(P)
    _stringParser_parseExp4(P)
    _stringParser_parseExp3pr(P)
end
_stringParser_parseExp4(P) = _stringParser_parseExp5(P)

_stringParser_tok(P) = P.LEX[P.COUNTER][1]
_stringParser_pde(t) = t.pdeflag != 0

function _stringParser_parseExp5(P)
    NEXT = P.NEXT
    if NEXT == "VAR"
        # A dependent variable: push it, then parse derivatives and argument
        # lists (u', u(3), u(3,left), u'(3)).
        tempLeaf = _stringParser_node(:center => (_stringParser_tok(P), NEXT), :pdeflag => 0)
        _stringParser_push(P, tempLeaf)
        _stringParser_advance(P)
        _stringParser_parseExpDer(P)
        _stringParser_parseExpList(P)
    elseif NEXT in ("NUM", "INDVAR", "LAMBDA", "STR")
        newLeaf = _stringParser_node(:center => (_stringParser_tok(P), NEXT), :pdeflag => 0)
        _stringParser_push(P, newLeaf)
        _stringParser_advance(P)
    elseif NEXT == "PDEVAR"
        newLeaf = _stringParser_node(:center => (_stringParser_tok(P), NEXT), :pdeflag => 1)
        _stringParser_push(P, newLeaf)
        _stringParser_advance(P)
    elseif NEXT == "FUNC1"      # Functions which take one argument
        _stringParser_parseFunction1(P)
    elseif NEXT == "FUNC2"      # Functions which take two arguments
        _stringParser_parseFunction2(P)
    elseif NEXT == "FUNC3"      # Functions which take three arguments
        _stringParser_parseFunction3(P)
    elseif NEXT == "LPAR"
        _stringParser_advance(P)
        _stringParser_parseExp05(P)
        # Check if NEXT symbol is ')' as it should be.
        m = _stringParser_match(P, "RPAR")
        if !m
            _stringParser_reportError("Parse:parenths", "Parenthesis imbalance in input fields.")
        end
    elseif NEXT in ("UN-", "UN+", "OP-", "OP+")
        # If + or - reaches this far, we have an unary operator.
        newCenterNode = (_stringParser_tok(P), "UN" * NEXT[3:3])
        _stringParser_advance(P)
        _stringParser_parseExp4(P)
        rightArg = _stringParser_pop(P)
        pdeflag = rightArg.pdeflag
        newTree = _stringParser_node(:center => newCenterNode, :right => rightArg,
                                     :pdeflag => pdeflag)
        _stringParser_push(P, newTree)
    else
        _stringParser_reportError("Parse:terminal", "Unrecognized character in input field:" * NEXT)
    end
end

function _stringParser_parseFunction1(P)
    functionName = _stringParser_tok(P)
    _stringParser_advance(P)
    if _stringParser_match(P, "LPAR")
        _stringParser_parseExp1(P)
        if _stringParser_match(P, "COMMA")
            _stringParser_reportError("Parse:func1",
                "Method '" * functionName * "' only takes one input argument.")
        elseif !_stringParser_match(P, "RPAR")
            _stringParser_reportError("Parse:parenths", "Parenthesis imbalance in input fields.")
        end
        rightArg = _stringParser_pop(P)
        if _stringParser_pde(rightArg)
            cheb_error("CHEBFUN:STRINGPARSER:parser:PDE", "Cannot use time derivative as function arguments.")
        end
        newTree = _stringParser_node(:center => (functionName, "FUNC1"), :right => rightArg,
                                     :pdeflag => 0)
        _stringParser_push(P, newTree)
    else
        _stringParser_reportError("Parse:parenths", "Need parenthesis when using functions in input fields.")
    end
end

function _stringParser_parseFunction2(P)
    # Function which allow one or two arguments
    oneArgAllowed = ("diff", "cumsum", "airy", "mean")
    functionName = _stringParser_tok(P)
    _stringParser_advance(P)
    # Here we need ( as the next symbol
    if P.NEXT == "LPAR"
        _stringParser_advance(P)
        _stringParser_parseExp1(P)
        firstArg = _stringParser_pop(P)
        if _stringParser_pde(firstArg)
            cheb_error("CHEBFUN:STRINGPARSER:parser:PDE", "Cannot use time derivative as function arguments.")
        end
        # Check whether we have a comma, if so, continue as normal
        if _stringParser_match(P, "COMMA")
            _stringParser_parseExp1(P)
            m = _stringParser_match(P, "RPAR")
            if !m
                _stringParser_reportError("Parse:parenths", "Parenthesis imbalance in input fields.")
            end
            secondArg = _stringParser_pop(P)
            if _stringParser_pde(secondArg)
                cheb_error("CHEBFUN:STRINGPARSER:parser:PDE", "Cannot use time derivative as function arguments.")
            end
            newTree = _stringParser_node(:left => firstArg, :center => (functionName, "FUNC2"),
                                         :right => secondArg, :pdeflag => 0)
            _stringParser_push(P, newTree)
        elseif _stringParser_match(P, "RPAR")
            if functionName in oneArgAllowed
                # Only one argument: convert the function to type FUNC1.
                newTree = _stringParser_node(:center => (functionName, "FUNC1"),
                                             :right => firstArg, :pdeflag => 0)
                _stringParser_push(P, newTree)
            else
                _stringParser_reportError("Parse:func2",
                    "Method '" * functionName * "' requires two input arguments.")
            end
        else
            _stringParser_reportError("Parse:parenths", "Parenthesis imbalance in input fields.")
        end
    else
        _stringParser_reportError("Parse:parenths", "Need parenthesis when using functions in input fields.")
    end
end

function _stringParser_parseFunction3(P)
    oneArgAllowed = ("sum", "integral")
    twoArgAllowed = ("feval", "fred", "volt")
    functionName = _stringParser_tok(P)
    _stringParser_advance(P)
    # Here we need ( as the next symbol
    if P.NEXT == "LPAR"
        _stringParser_advance(P)
        _stringParser_parseExp1(P)
        firstArg = _stringParser_pop(P)
        if _stringParser_pde(firstArg)
            cheb_error("CHEBFUN:STRINGPARSER:parser:PDE", "Cannot use time derivative as function arguments.")
        end
        # Check whether we have a comma, if so, continue as normal
        if _stringParser_match(P, "COMMA")
            _stringParser_parseExp1(P)
            secondArg = _stringParser_pop(P)
            if _stringParser_pde(secondArg)
                cheb_error("CHEBFUN:STRINGPARSER:parser:PDE", "Cannot use time derivative as function arguments.")
            end
            if _stringParser_match(P, "COMMA")      # and again
                _stringParser_parseExp1(P)
                thirdArg = _stringParser_pop(P)
                newTree = _stringParser_node(:left => firstArg, :center => (functionName, "FUNC3"),
                                             :right => secondArg, :arg => thirdArg, :pdeflag => 0)
                if !_stringParser_match(P, "RPAR")   # Check the final parenthesis
                    _stringParser_reportError("Parse:parenths", "Parenthesis imbalance in input fields.")
                end
            elseif _stringParser_match(P, "RPAR") && functionName in twoArgAllowed
                # This was actually a two argument function in disguise
                newTree = _stringParser_node(:left => firstArg, :center => (functionName, "FUNC2"),
                                             :right => secondArg, :pdeflag => 0)
            else
                _stringParser_reportError("Parse:parenths", "Parenthesis imbalance in input fields.")
            end
            _stringParser_push(P, newTree)
        elseif _stringParser_match(P, "RPAR")
            if functionName in oneArgAllowed
                newTree = _stringParser_node(:center => (functionName, "FUNC1"),
                                             :right => firstArg, :pdeflag => 0)
                _stringParser_push(P, newTree)
            else
                _stringParser_reportError("Parse:func2",
                    "Method '" * functionName * "' requires two input arguments.")
            end
        else
            _stringParser_reportError("Parse:parenths", "Parenthesis imbalance in input fields.")
        end
    else
        _stringParser_reportError("Parse:parenths", "Need parenthesis when using functions in input fields.")
    end
end

function _stringParser_parseExp1pr(P)
    if P.NEXT == "OP+" || P.NEXT == "OP-"
        sym = P.NEXT == "OP+" ? ("+", "OP+") : ("-", "OP-")
        _stringParser_advance(P)
        leftArg = _stringParser_pop(P)
        _stringParser_parseExp2(P)
        rightArg = _stringParser_pop(P)
        pdeflag = _stringParser_pde(leftArg) || _stringParser_pde(rightArg)
        newTree = _stringParser_node(:left => leftArg, :center => sym, :right => rightArg,
                                     :pdeflag => pdeflag)
        _stringParser_push(P, newTree)
        _stringParser_parseExp1pr(P)
    end
    # Otherwise do nothing.
end

function _stringParser_parseExp2pr(P)
    if P.NEXT == "OP*" || P.NEXT == "OP/"
        isTimes = P.NEXT == "OP*"
        leftArg = _stringParser_pop(P)   # Pop from the stack the left argument
        _stringParser_advance(P)         # Advance in the input
        _stringParser_parseExp3(P)
        rightArg = _stringParser_pop(P)  # Pop from the stack the right argument
        # Check whether we have _ variables
        if _stringParser_pde(leftArg) || _stringParser_pde(rightArg)
            cheb_error("CHEBFUN:STRINGPARSER:parser:PDE",
                       isTimes ? "Cannot multiply time derivative" : "Cannot divide with time derivatives")
        end
        newTree = _stringParser_node(:left => leftArg,
                                     :center => isTimes ? (".*", "OP*") : ("./", "OP/"),
                                     :right => rightArg, :pdeflag => 0)
        _stringParser_push(P, newTree)
        _stringParser_parseExp2pr(P)
    end
end

function _stringParser_parseExp3pr(P)
    if P.NEXT == "OP^"
        leftArg = _stringParser_pop(P)
        _stringParser_advance(P)
        _stringParser_parseExp4(P)
        rightArg = _stringParser_pop(P)
        if _stringParser_pde(leftArg) || _stringParser_pde(rightArg)
            cheb_error("CHEBFUN:STRINGPARSER:parser:PDE", "Cannot take powers with time derivative")
        end
        newTree = _stringParser_node(:left => leftArg, :center => (".^", "OP^"),
                                     :right => rightArg, :pdeflag => 0)
        _stringParser_push(P, newTree)
        _stringParser_parseExp3pr(P)
    elseif occursin("DER", P.NEXT)
        leftArg = _stringParser_pop(P)
        if _stringParser_pde(leftArg)
            cheb_error("CHEBFUN:STRINGPARSER:parser:PDE", "Cannot differentiate time derivative")
        end
        newTree = _stringParser_node(:center => ("D", P.NEXT), :right => leftArg, :pdeflag => 0)
        _stringParser_push(P, newTree)
        _stringParser_advance(P)
        _stringParser_parseExp3pr(P)
    end
end

# ' denoting derivatives on the dependent variables.
function _stringParser_parseExpDer(P)
    if occursin("DER", P.NEXT)
        leftArg = _stringParser_pop(P)
        if _stringParser_pde(leftArg)
            cheb_error("CHEBFUN:STRINGPARSER:parser:PDE", "Cannot differentiate time derivative")
        end
        newTree = _stringParser_node(:center => ("D", P.NEXT), :right => leftArg, :pdeflag => 0)
        _stringParser_push(P, newTree)
        _stringParser_advance(P)
    end
end

# Potential arguments to the dependent variables, e.g. u(3,left).
function _stringParser_parseExpList(P)
    if _stringParser_match(P, "LPAR")   # A u(3) or u(3,left) situation
        _stringParser_parseExp1(P)
        if _stringParser_match(P, "RPAR")
            # Only one argument in u(...): a feval of type FUNC2.
            secondArg = _stringParser_pop(P)
            firstArg = _stringParser_pop(P)
            newTree = _stringParser_node(:left => firstArg, :center => ("feval", "FUNC2"),
                                         :right => secondArg, :pdeflag => 0)
            _stringParser_push(P, newTree)
        elseif _stringParser_match(P, "COMMA")
            # Two arguments in u(...): a feval of type FUNC3, the second
            # argument must be an allowed option.
            if P.NEXT == "STR"
                optLeaf = _stringParser_node(:center => (_stringParser_tok(P), P.NEXT), :pdeflag => 0)
                _stringParser_advance(P)
                if _stringParser_match(P, "RPAR")
                    secondArg = _stringParser_pop(P)
                    firstArg = _stringParser_pop(P)
                    thirdArg = optLeaf
                    newTree = _stringParser_node(:left => firstArg, :center => ("feval", "FUNC3"),
                                                 :right => secondArg, :arg => thirdArg, :pdeflag => 0)
                    _stringParser_push(P, newTree)
                else
                    _stringParser_reportError("Parse:parenths", "Parenthesis imbalance in input fields.")
                end
            else
                _stringParser_reportError("Parse:secondArg",
                                          "Invalid second argument to u(0,...) type of expression.")
            end
        else
            _stringParser_reportError("Parse:parenths", "Parenthesis imbalance in input fields.")
        end
    end
end

function _stringParser_parseExp0pr(P)
    if P.NEXT == "OP="
        leftArg = _stringParser_pop(P)
        _stringParser_advance(P)
        _stringParser_parseExp05(P)
        rightArg = _stringParser_pop(P)
        pdeflag = _stringParser_pde(leftArg) || _stringParser_pde(rightArg)
        newTree = _stringParser_node(:left => leftArg, :center => ("=", "OP="), :right => rightArg,
                                     :pdeflag => pdeflag)
        _stringParser_push(P, newTree)
    end
end

function _stringParser_parseExpApr(P)
    if P.NEXT == "COMMA"
        _stringParser_advance(P)
        leftArg = _stringParser_pop(P)
        _stringParser_parseExpA(P)
        rightArg = _stringParser_pop(P)
        pdeflag = _stringParser_pde(leftArg) || _stringParser_pde(rightArg)
        newTree = _stringParser_node(:left => leftArg, :center => (",", "COMMA"), :right => rightArg,
                                     :pdeflag => pdeflag)
        _stringParser_push(P, newTree)
    end
end

function _stringParser_parseExp05pr(P)
    if P.NEXT in ("OP>", "OP>=", "OP<", "OP<=")
        tempOpType = P.NEXT
        tempOpLabel = tempOpType[3:end]
        _stringParser_advance(P)
        leftArg = _stringParser_pop(P)
        _stringParser_parseExp1(P)
        rightArg = _stringParser_pop(P)
        pdeflag = _stringParser_pde(leftArg) || _stringParser_pde(rightArg)
        newTree = _stringParser_node(:left => leftArg, :center => (tempOpLabel, tempOpType),
                                     :right => rightArg, :pdeflag => pdeflag)
        _stringParser_push(P, newTree)
    end
end

# ----------------------------------------------------------- tree2prefix --
"""
    prefixOut = _stringParser_tree2prefix(syntaxTree)

Port of the private static method stringParser.tree2prefix: convert a
syntax tree to prefix form (a vector of (symbol, label) pairs).
"""
function _stringParser_tree2prefix(syntaxTree)
    if syntaxTree isa AbstractVector
        return [_stringParser_tree2prefix(t) for t in syntaxTree]
    end
    nextSymbol, nextType = syntaxTree.center
    if nextType in ("OP+", "OP-", "OP*", "OP/", "OP^", "OP=", "OP>", "OP>=", "OP<", "OP<=", "COMMA")
        return vcat([(nextSymbol, nextType)], _stringParser_tree2prefix(syntaxTree.left),
                    _stringParser_tree2prefix(syntaxTree.right))
    elseif nextType == "UN+"
        return vcat([("+", "UN+")], _stringParser_tree2prefix(syntaxTree.right))
    elseif nextType == "UN-"
        return vcat([("-", "UN-")], _stringParser_tree2prefix(syntaxTree.right))
    elseif nextType in ("NUM", "VAR", "INDVAR", "PDEVAR", "LAMBDA", "STR")
        return [(nextSymbol, nextType)]
    elseif nextType == "FUNC1"
        return vcat([(nextSymbol, "FUNC1")], _stringParser_tree2prefix(syntaxTree.right))
    elseif nextType == "FUNC2"
        return vcat([(nextSymbol, "FUNC2")], _stringParser_tree2prefix(syntaxTree.left),
                    _stringParser_tree2prefix(syntaxTree.right))
    elseif nextType == "FUNC3"
        return vcat([(nextSymbol, "FUNC3")], _stringParser_tree2prefix(syntaxTree.left),
                    _stringParser_tree2prefix(syntaxTree.right),
                    _stringParser_tree2prefix(syntaxTree.arg))
    else
        # Only possible token left is a derivative
        return vcat([(nextSymbol, nextType)], _stringParser_tree2prefix(syntaxTree.right))
    end
end

# ------------------------------------------------------------- splitTree --
"""
    treeOut = _stringParser_splitTree(treeIn)

Port of the private static method stringParser.splitTree: split expressions
separated by commas into individual syntax trees, and convert a `=` at the
top of a tree into a `-`.
"""
function _stringParser_splitTree(treeIn)
    treeOut = copy(treeIn)
    treeCenter = treeIn.center
    if treeCenter[2] == "COMMA"
        treeOut.left = _stringParser_splitTree(treeOut.left)
        treeOut.right = _stringParser_splitTree(treeOut.right)
    elseif treeCenter[2] == "OP="
        treeOut.center = ("-", "OP-")
    end
    return treeOut
end

"""
    newTree, pdeSign = _stringParser_splitTreePDE(treeIn)

Port of the private static method stringParser.splitTreePDE: remove the
time derivative (u_t) from a PDE syntax tree; `pdeSign` is -1 if the time
derivative appeared with a negative sign (or on the right-hand side).
"""
function _stringParser_splitTreePDE(treeIn)
    newTree, _, pdeSign = _stringParser_findPDE(treeIn, 1)
    newTree = _stringParser_splitTree(newTree)
    return newTree, pdeSign
end

function _stringParser_findPDE(treeIn, pdeSign)
    newTree = copy(treeIn)
    leftEmpty = true
    rightEmpty = true
    pdeTree = nothing
    pdeTreeLeft = nothing
    pdeTreeRight = nothing
    treeCenter = treeIn.center
    if isfield(treeIn, :left)
        newLeft, pdeTreeLeft, pdeSign = _stringParser_findPDE(treeIn.left, pdeSign)
        newTree.left = newLeft
        leftEmpty = false
    end
    if isfield(treeIn, :right)
        newRight, pdeTreeRight, pdeSign = _stringParser_findPDE(treeIn.right, pdeSign)
        newTree.right = newRight
        rightEmpty = false
    end
    if pdeTreeLeft !== nothing
        if treeCenter[2] == "OP*"
            pdeTree = treeIn
        else
            pdeTree = pdeTreeLeft
        end
    end
    if pdeTreeRight !== nothing
        # (MATLAB compares the whole center cell with 'OP*' here, which is
        # never true.)
        if treeCenter[2] == "OP="
            println("PDE on right")
            pdeSign = -1 * pdeSign
            pdeTree = pdeTreeRight
        elseif treeCenter[2] == "OP-" || treeCenter[2] == "UN-"
            pdeSign = -1 * pdeSign
            pdeTree = pdeTreeRight
        else
            pdeTree = pdeTreeRight
        end
    end
    if leftEmpty && rightEmpty
        if treeCenter[2] == "PDEVAR"
            pdeTree = newTree
            newTree = MStruct(:center => ("0", "NUM"))
        end
    end
    return newTree, pdeTree, pdeSign
end

"""
    newTree, lambdaTree, lambdaSign = _stringParser_splitTreeEIG(treeIn)

Port of the private static method stringParser.splitTreeEIG: split the
syntax tree of a generalized eigenvalue problem into the part without the
eigenvalue parameter (NEWTREE) and the factor multiplying it (LAMBDATREE).
"""
function _stringParser_splitTreeEIG(treeIn)
    newTree, lambdaTree, lambdaSign, lambdaFactors = _stringParser_findLambda(treeIn, 1)
    lambdaFactors < 2 || cheb_error("CHEBFUN:STRINGPARSER:splitTreeEIG:factors",
        "Only one factor where lambda appears is supported.\nFor example,\n" *
        "       lambda*u*x    and    lambda*(u+ u')*2\n" *
        "are not supported and should be rewritten as\n" *
        "       lambda*(u*x)  and    lambda*((u+ u')*2),\nrespectively.")
    newTree = _stringParser_splitTree(newTree)
    return newTree, lambdaTree, lambdaSign
end

function _stringParser_findLambda(treeIn, lambdaSign)
    newTree = copy(treeIn)
    leftEmpty = true
    rightEmpty = true
    lambdaFactorsLeft = 0
    lambdaFactorsRight = 0
    lambdaTree = nothing
    lambdaTreeLeft = nothing
    lambdaTreeRight = nothing
    treeCenter = treeIn.center
    if isfield(treeIn, :left)
        newLeft, lambdaTreeLeft, lambdaSign, lambdaFactorsLeft =
            _stringParser_findLambda(treeIn.left, lambdaSign)
        newTree.left = newLeft
        leftEmpty = false
    end
    if isfield(treeIn, :right)
        newRight, lambdaTreeRight, lambdaSign, lambdaFactorsRight =
            _stringParser_findLambda(treeIn.right, lambdaSign)
        newTree.right = newRight
        rightEmpty = false
    end
    lambdaFactors = lambdaFactorsLeft + lambdaFactorsRight
    if lambdaTreeLeft !== nothing
        if treeCenter[2] == "OP*"
            lambdaTree = treeIn
        elseif treeCenter[2] == "OP="
            lambdaSign = -1 * lambdaSign
            lambdaTree = lambdaTreeLeft
        else
            lambdaTree = lambdaTreeLeft
        end
        lambdaFactors += (treeCenter[2] in ("OP*", "OP/"))
    end
    if lambdaTreeRight !== nothing
        if treeCenter[2] == "OP*"
            lambdaTree = treeIn
        elseif treeCenter[2] == "UN-" || treeCenter[2] == "OP-"
            lambdaTree = MStruct(:center => ("-", "UN-"), :right => lambdaTreeRight)
        else
            lambdaTree = lambdaTreeRight
        end
        lambdaFactors += (treeCenter[2] in ("OP*", "OP/"))
    end
    if leftEmpty && rightEmpty
        if treeCenter[2] == "LAMBDA"
            lambdaTree = newTree
            newTree = MStruct(:center => ("0", "NUM"))
        end
    end
    return newTree, lambdaTree, lambdaSign, lambdaFactors
end

# -------------------------------------------------------------- pref2inf --
"""
    infixOut, notaVAR = _stringParser_pref2inf(prefixIn)

Port of the private static method stringParser.pref2inf: convert an
expression on prefix form to infix form (a string); `notaVAR` lists the
variables that are in fact integration variables of FRED/VOLT kernels.
"""
function _stringParser_pref2inf(prefixIn)
    prefCounter = Ref(1)
    NOTAVAROUT = String[]
    infixOut = _stringParser_getInfix(prefixIn, prefCounter, NOTAVAROUT)
    notaVAR = NOTAVAROUT
    # Change two minuses to one +, etc; loop until the length doesn't change
    # anymore.
    s = collect(infixOut)
    newlen = length(s)
    len = -1
    while newlen != len
        len = newlen
        k = 1
        while k < length(s) - 1
            if s[k] == '-'
                if s[k+1] == '-'
                    s[k] = '+'
                    deleteat!(s, k + 1)
                elseif s[k+1] == '+'
                    deleteat!(s, k + 1)
                else
                    k += 1
                end
            elseif s[k] == '+'
                if s[k+1] == '-'
                    s[k] = '-'
                    deleteat!(s, k + 1)
                elseif s[k+1] == '+'
                    deleteat!(s, k + 1)
                else
                    k += 1
                end
            else
                k += 1
            end
        end
        newlen = length(s)
    end
    return String(s), notaVAR
end

function _stringParser_getInfix(prefixIn, prefCounter, NOTAVAROUT)
    nextSym, next = prefixIn[prefCounter[]]
    getInfix() = _stringParser_getInfix(prefixIn, prefCounter, NOTAVAROUT)
    if startswith(next, "OP")
        prefCounter[] += 1
        exp1 = getInfix()
        exp2 = getInfix()
        if next == "OP="
            return exp1 * "=" * exp2
        elseif next == "OP+"
            if exp1 == "0" && exp2 == "0"
                return ""
            elseif exp1 == "0"
                return exp2
            elseif exp2 == "0"
                return exp1
            else
                return "(" * exp1 * "+" * exp2 * ")"
            end
        elseif next == "OP-"
            if exp1 == "0" && exp2 == "0"
                return ""
            elseif exp1 == "0"
                return "-" * exp2
            elseif exp2 == "0"
                return exp1
            else
                return "(" * exp1 * "-" * exp2 * ")"
            end
        elseif next == "OP*"
            if exp1 == "1" && exp2 == "1"
                return "1"
            elseif exp1 == "1"
                return exp2
            elseif exp2 == "1"
                return exp1
            elseif exp1 == "-1"
                return "-" * exp2
            elseif exp2 == "-1"
                return "-" * exp1
            elseif exp1 == "0" || exp2 == "0"
                return "0"
            elseif exp1 == "-0" || exp2 == "-0"
                return "0"
            else
                return "(" * exp1 * ".*" * exp2 * ")"
            end
        elseif next == "OP/"
            if exp2 == "1"
                return exp1
            else
                return "(" * exp1 * "./" * exp2 * ")"
            end
        elseif next == "OP^"
            return exp1 * ".^(" * exp2 * ")"
        elseif next in ("OP>", "OP>=", "OP<", "OP<=")
            return "(" * exp1 * next[3:end] * exp2 * ")"
        else
            # (MATLAB leaves infixOut unassigned, e.g. for OP==.)
            cheb_error("MATLAB:unassignedOutputs", "Output argument infixOut not assigned.")
        end
    elseif next == "FUNC1"
        nextFun = nextSym
        prefCounter[] += 1
        funcArg = getInfix()
        return nextFun * "(" * funcArg * ")"
    elseif next == "FUNC2"
        nextFun = nextSym
        prefCounter[] += 1
        funcArg1 = getInfix()
        funcArg2 = getInfix()
        if (nextFun == "diff" || nextFun == "cumsum") && funcArg2 == "1"
            return nextFun * "(" * funcArg1 * ")"
        elseif nextFun in ("fred", "volt")
            _, yFredVar, _, _, xFredVar = _stringParser_lexer(funcArg1, "bvp")
            anonStr = "@(" * xFredVar[1] * "," * yFredVar[1] * ")"
            append!(NOTAVAROUT, yFredVar)
            return nextFun * "(" * anonStr * funcArg1 * "," * funcArg2 * ")"
        else
            return nextFun * "(" * funcArg1 * "," * funcArg2 * ")"
        end
    elseif next == "FUNC3"
        nextFun = nextSym
        prefCounter[] += 1
        funcArg1 = getInfix()
        funcArg2 = getInfix()
        funcArg3 = getInfix()
        return nextFun * "(" * funcArg1 * "," * funcArg2 * "," * funcArg3 * ")"
    elseif length(next) >= 1 && next[1:end-1] == "DER"
        prefCounter[] += 1
        derivArg = getInfix()
        derivOrder = next[4:end]
        if derivOrder != "1"
            return "diff(" * derivArg * "," * derivOrder * ")"
        else
            return "diff(" * derivArg * ")"
        end
    elseif startswith(next, "UN")
        nextUnary = nextSym
        prefCounter[] += 1
        unaryArg = getInfix()
        if nextUnary == "-"
            return nextUnary * unaryArg
        else
            return unaryArg
        end
    elseif startswith("COMMA", next)
        prefCounter[] += 1
        exp1 = getInfix()
        exp2 = getInfix()
        return "(" * exp1 * ";" * exp2 * ")"
    else
        prefCounter[] += 1
        return nextSym
    end
end

# --------------------------------------------------------------- parSimp --
"""
    str = stringParser_parSimp(str)

Port of the hidden static method stringParser.parSimp: get rid of
unnecessary parentheses in infix strings, e.g.
`((0.02.*diff(u,2)+diff(u))+u)` becomes `0.02.*diff(u,2)+diff(u)+u`.
"""
function stringParser_parSimp(str::AbstractString)
    if length(str) < 2
        return String(str)
    end
    str = String(str)
    oldlength = 0
    while length(str) != oldlength
        oldlength = length(str)
        str = _stringParser_parSimpMain(str)
    end
    return str
end

function _stringParser_parSimpMain(strIn::String)
    s = collect(strIn)
    n = length(s)
    # Find all the parentheses and operators.
    leftParLoc = findall(==('('), s)
    rightParLoc = findall(==(')'), s)
    opVec = [(c == '-') + (c == '+') + 2 * ((c == '*') + (c == '/')) + 3 * (c == '^') for c in s]
    opLoc = Float64.(findall(!=(0), opVec))
    charLoc = Float64.(findall(c -> ('A' <= c <= 'Z') || ('a' <= c <= 'z') || isdigit(c) || c == '@', s))
    ltgtLoc = findall(c -> c == '<' || c == '>', s)
    if length(leftParLoc) != length(rightParLoc)
        cheb_error("CHEBFUN:STRINGPARSER:parSimp:parenthSimplify", "Incorrect number of parenthesis.")
    end
    numOfPars = length(leftParLoc)
    pairsLoc = zeros(numOfPars, 2)
    parCounter = 1
    leftStack = Int[]
    for strIndex in 1:n
        if s[strIndex] == '('      # Push to the stack
            push!(leftStack, strIndex)
        elseif s[strIndex] == ')'  # Pop from the stack
            pairsLoc[parCounter, 1] = leftStack[end]
            pairsLoc[parCounter, 2] = strIndex
            pop!(leftStack)
            parCounter += 1
        end
    end
    # Parentheses around < and > are not removed.
    for k in eachindex(ltgtLoc)
        idx = findall((pairsLoc[:, 1] .< ltgtLoc[k]) .& (pairsLoc[:, 2] .> ltgtLoc[k]))
        if !isempty(idx)
            idx2 = argmax(pairsLoc[idx, 1])
            charLoc = sort([charLoc; pairsLoc[idx[idx2], :]])
            pairsLoc = pairsLoc[setdiff(1:size(pairsLoc, 1), idx[idx2]), :]
        end
        numOfPars -= 1
    end
    leftParsLoc = pairsLoc[:, 1]
    rightParsLoc = pairsLoc[:, 2]

    # Remove a leading + and merge adjacent +/- pairs (recursively).
    function removeExtras()
        if s[1] == '+'
            deleteat!(s, 1)
            deleteat!(opVec, 1)
            leftParsLoc .-= 1
            rightParsLoc .-= 1
            opLoc .-= 1
            charLoc .-= 1
        end
        while true
            opVec1 = opVec .== 1
            dOV = .!(Bool[(abs.(diff(opVec1)) .!= 0); true]) .& opVec1
            pm = findfirst(dOV)
            pm === nothing && break
            # If +/- pair exists, remove the first occurrence
            s[pm] = (s[pm] == s[pm+1]) ? '+' : '-'
            deleteat!(s, pm + 1)
            deleteat!(opVec, pm + 1)
            leftParsLoc[leftParsLoc .> pm] .-= 1
            rightParsLoc[rightParsLoc .> pm] .-= 1
            opLoc[opLoc .> pm] .-= 1
            charLoc[charLoc .> pm] .-= 1
        end
        return nothing
    end
    updateLoc(v, pLeft, pRight) = v .- (v .> pLeft) .- (v .> pRight)

    removeExtras()
    for pIndex in 1:numOfPars
        removeExtras()
        pLeft = leftParsLoc[pIndex]
        pRight = rightParsLoc[pIndex]
        lefts = opLoc[opLoc .< pLeft]
        rights = opLoc[opLoc .> pRight]
        nextOpLeft = isempty(lefts) ? nothing : Int(maximum(lefts))
        nextOpRight = isempty(rights) ? nothing : Int(minimum(rights))
        if nextOpLeft == 0
            nextOpLeft = nothing
        end
        if nextOpRight == 0
            nextOpRight = nothing
        end
        # A function call: keep the parentheses.
        if any(charLoc .== pLeft - 1)
            continue
        end
        pL = Int(pLeft)
        pR = Int(pRight)
        mask = zeros(length(s))
        mask[pL+1:pR-1] .= 1
        idx = findall((leftParsLoc .> pLeft) .& (rightParsLoc .< pRight))
        for k in eachindex(idx)
            mask[Int(leftParsLoc[idx[k]]):Int(rightParsLoc[idx[k]])] .= 0
        end
        interiorOpVec = Float64.(opVec) .* mask
        interiorOpVec[interiorOpVec .== 0] .= Inf
        minOpInside = minimum(interiorOpVec[pL:pR])
        if (nextOpLeft === nothing || minOpInside >= opVec[nextOpLeft]) &&
           (nextOpRight === nothing || minOpInside >= opVec[nextOpRight])
            if minOpInside == 1 && nextOpLeft !== nothing && s[pL-1] == '-'
                # A minus in front: flip the signs inside (not those of
                # exponents such as 1e-2).
                interiorPM = interiorOpVec .== 1
                interiorPM[pL+1] = false
                m = (s .== '-') .& interiorPM
                p = (s .== '+') .& interiorPM
                mPos = findall(m)
                pPos = findall(p)
                mThrow = s[mPos .- 1] .== 'e'
                pThrow = s[pPos .- 1] .== 'e'
                m[mPos[mThrow]] .= false
                p[pPos[pThrow]] .= false
                s[m] .= '+'
                s[p] .= '-'
            end
            if minOpInside == 2 && nextOpLeft !== nothing && s[pL-1] == '/'
                continue
            end
            deleteat!(s, pL)
            deleteat!(s, pR - 1)
            deleteat!(opVec, pL)
            deleteat!(opVec, pR - 1)
            leftParsLoc[pIndex] = NaN
            rightParsLoc[pIndex] = NaN
            leftParsLoc = updateLoc(leftParsLoc, pLeft, pRight)
            rightParsLoc = updateLoc(rightParsLoc, pLeft, pRight)
            opLoc = updateLoc(opLoc, pLeft, pRight)
            charLoc = updateLoc(charLoc, pLeft, pRight)
        end
    end
    if !isempty(s) && s[1] == '+'
        deleteat!(s, 1)
    end
    return String(s)
end

# --------------------------------------------------------------- str2anon --
"""
    anFunComplete = stringParser_str2anon(str, problemType[, fieldType])
    anFun, indVarNames, varNames, pdeVarNames, eigVarNames, commaSeparated =
        stringParser_str2anon(str, problemType[, fieldType]; nargout=6)

Port of the static method `stringParser.str2anon`: convert a string on
'natural syntax form' (e.g. `"u'' + sin(x)*u = 1"`) to a MATLAB anonymous
function string (`"@(x,u) diff(u,2)+sin(x).*u-1"`).  `problemType` is
"bvp", "ivp", "eig" or "pde"; `fieldType` (e.g. "INIT", "INITSCALAR")
describes the CHEBGUI field.  For eigenvalue problems with a lambda term,
two strings are returned (the operator and the factor multiplying lambda).
With `nargout > 1`: the anonymous function bodies (without the `@(...)`),
the independent variable names, the dependent variable names, the PDE
variable names (u_t), the eigenvalue parameter names and whether the input
was comma separated.  Use `stringParser_anon2fun` to obtain a function.
"""
function stringParser_str2anon(str, problemType, fieldType = nothing; nargout::Int = 1)
    problemType = String(problemType)
    fieldType = fieldType === nothing ? "" : String(fieldType)
    # Put the original string through the lexer
    lexOut, varNames, pdeVarNames, eigVarNames, indVarNames = _stringParser_lexer(str, problemType)

    # Make sure we have enough variables!
    if isempty(varNames) && fieldType != "INITSCALAR"
        if length(indVarNames) > 1 && !isempty(indVarNames[2])
            s = "Variables '$(indVarNames[1])' and '$(indVarNames[2])' "
        else
            s = "Variable '$(indVarNames[1])' "
        end
        if fieldType != "INIT"
            cheb_error("CHEBFUN:STRINGPARSER:str2anon:depvars",
                       "No dependent variables detected. " * s * "treated as independent.")
        else
            cheb_error("CHEBFUN:STRINGPARSER:str2anon:depvars",
                       "No dependent variables detected in the initial field. Input " *
                       "must be of the form \"u = x, v = 2*x, ...")
        end
    end
    # Check whether we have something like u" = u_t+v_t which we don't allow
    if length(pdeVarNames) > 1
        cheb_error("CHEBFUN:STRINGPARSER:str2anon:pdeVariables",
                   "Only one time derivative per line is allowed")
    end

    # Parse the output from the lexer, looking for syntax errors.
    syntaxTree = _stringParser_parser(lexOut)

    anFunLambda = ""
    if lowercase(problemType) in ("bvp", "ivp")
        syntaxTree = _stringParser_splitTree(syntaxTree)
        prefixOut = _stringParser_tree2prefix(syntaxTree)
    elseif problemType == "pde"
        syntaxTree, pdeSign = _stringParser_splitTreePDE(syntaxTree)
        prefixOut = _stringParser_tree2prefix(syntaxTree)
        # pdeSign tells us whether we need to flip the signs.
        if pdeSign == 1
            prefixOut = vcat([("-", "UN-")], prefixOut)
        end
    elseif problemType == "eig"
        # Convert a potential = at the top of the tree to a -.
        syntaxTree, lambdaTree, lambdaSign = _stringParser_splitTreeEIG(syntaxTree)
        prefixOut = _stringParser_tree2prefix(syntaxTree)
        if lambdaTree !== nothing
            prefixOutLambda = _stringParser_tree2prefix(lambdaTree)
            # If the lambda part is on the LHS, add a - in front.
            if lambdaSign == -1
                prefixOutLambda = vcat([("-", "UN-")], prefixOutLambda)
            end
            # In EIG mode, replace lambda by 1
            if !isempty(eigVarNames)
                prefixOutLambda = [p[2] == "LAMBDA" ? ("1", "NUM") : p for p in prefixOutLambda]
            end
            # Change it to infix form and remove unnecessary parenthesis.
            infixOutLambda, _ = _stringParser_pref2inf(prefixOutLambda)
            anFunLambda = stringParser_parSimp(infixOutLambda)
        end
    end

    # Check whether we have equations divided by commas.
    commaSeparated = any(p -> p[2] == "COMMA", prefixOut)
    # Convert the prefix form to infix form.
    infixOut, notaVAR = _stringParser_pref2inf(prefixOut)
    # Get rid of unnecessary parenthesis.
    anFun = stringParser_parSimp(infixOut)
    # Remove misinterpreted VARs (from Fred, Volt, etc)
    varNames = [v for v in varNames if !(v in notaVAR)]

    # String for independent variable names.
    if isempty(indVarNames[1])
        indVarString = ""
    elseif isempty(indVarNames[2])
        indVarString = indVarNames[1] * ","
    else
        indVarString = indVarNames[1] * "," * indVarNames[2] * ","
    end

    anFunComplete = nothing
    varString = ""
    if !isempty(varNames) && fieldType != "INITSCALAR"
        varString = join(varNames, ",")
        if length(varNames) == 1
            anFunComplete = "@(" * indVarString * varString * ") " * anFun
        else
            anFunComplete = "@(" * indVarString * varString * ") [" * anFun * "]"
        end
    end

    # Also return the lambda part if we are in EIG mode
    if problemType == "eig" && !isempty(anFunLambda)
        anFunLambdaComplete = "@(" * indVarString * varString * ") " * anFunLambda
        anFunComplete = [anFunComplete, anFunLambdaComplete]
        anFun = [anFun, anFunLambda]
    end

    if nargout <= 1
        anFunComplete === nothing && cheb_error("MATLAB:unassignedOutputs",
                                                "Output argument anFunComplete not assigned.")
        return anFunComplete
    end
    return anFun, indVarNames, varNames, pdeVarNames, eigVarNames, commaSeparated
end

# ------------------------------------- evaluation of the anonymous functions --
# MATLAB EVALs the string returned by str2anon.  In Julia, the MATLAB
# expression is translated to Julia syntax, parsed, and interpreted with
# MATLAB semantics (elementwise operators on CHEBFUN-like objects through the
# eager broadcasting of the package; MATLAB-exact scalar functions).

# Translate a MATLAB expression (as produced by str2anon) to Julia syntax.
function _stringParser_matlab2julia(s::AbstractString)
    c = collect(s)
    n = length(c)
    out = IOBuffer()
    k = 1
    while k <= n
        ch = c[k]
        if ch == '\''
            # A MATLAB string literal ('' is a quote).
            j = k + 1
            buf = Char[]
            while j <= n
                if c[j] == '\'' && j < n && c[j+1] == '\''
                    push!(buf, '\'')
                    j += 2
                elseif c[j] == '\''
                    break
                else
                    push!(buf, c[j])
                    j += 1
                end
            end
            print(out, repr(String(buf)))
            k = j + 1
        elseif ch == '@' && k < n && c[k+1] == '('
            # @(x,y) body  ->  (x,y) -> body
            j = findnext(==(')'), c, k + 1)
            print(out, String(c[k+1:j]), " -> ")
            k = j + 1
        elseif isdigit(ch) || (ch == '.' && k < n && isdigit(c[k+1]) &&
                               !(k > 1 && (isletter(c[k-1]) || isdigit(c[k-1]) || c[k-1] == '_')))
            m = match(r"^([0-9]*\.?[0-9]*)([eE][+-]?[0-9]+)?", String(c[k:end]))
            num = m.match
            j = k + length(num)
            # 2.*x is 2 .* x
            if endswith(num, ".") && j <= n && c[j] in ('*', '/', '^', '\\', '\'')
                num = num[1:end-1]
                j -= 1
            end
            if j <= n && (c[j] == 'i' || c[j] == 'j') &&
               !(j < n && (isletter(c[j+1]) || isdigit(c[j+1]) || c[j+1] == '_'))
                print(out, "(", num, "im)")
                j += 1
            else
                print(out, num)
            end
            k = j
        elseif ch == '.' && k < n && c[k+1] in ('*', '/', '^', '\\', '+', '-')
            print(out, " .", c[k+1], " ")
            k += 2
        elseif ch == '~' && k < n && c[k+1] == '='
            print(out, " != ")
            k += 2
        elseif ch == '~'
            print(out, "!")
            k += 1
        elseif ch in ('*', '/', '^', '+', '-', '<', '>', '=', '&', '|')
            print(out, " ", ch, " ")
            k += 1
        else
            print(out, ch)
            k += 1
        end
    end
    str = replace(String(take!(out)), "=  =" => "==", "<  =" => "<=", ">  =" => ">=")
    return str
end

# Does the (Julia) expression string contain a ';' at the top level?
function _stringParser_toplevelsemicolon(s::AbstractString)
    depth = 0
    instr = false
    for ch in s
        if ch == '"'
            instr = !instr
        elseif !instr
            if ch in ('(', '[', '{')
                depth += 1
            elseif ch in (')', ']', '}')
                depth -= 1
            elseif ch == ';' && depth == 0
                return true
            end
        end
    end
    return false
end

const _STRINGPARSER_CONSTANTS = Dict{Symbol,Any}(:pi => pi, :Inf => Inf, :inf => Inf,
    :NaN => NaN, :nan => NaN, :eps => eps(), :im => im, Symbol("true") => true,
    Symbol("false") => false)

# Evaluate the parsed expression with the variables in ENV.
function _stringParser_eval(ex, env::Dict{Symbol,Any})
    if ex isa Symbol
        haskey(env, ex) && return env[ex]
        haskey(_STRINGPARSER_CONSTANTS, ex) && return _STRINGPARSER_CONSTANTS[ex]
        cheb_error("MATLAB:UndefinedFunction", "Undefined function or variable '$(ex)'.")
    elseif ex isa Number || ex isa AbstractString
        return ex
    elseif ex isa QuoteNode
        return ex.value
    elseif ex isa Expr
        h = ex.head
        if h === :->
            # An anonymous function (FRED/VOLT kernels).
            argsEx = ex.args[1]
            names = argsEx isa Symbol ? [argsEx] : Symbol[a for a in argsEx.args]
            body = ex.args[2]
            return _stringParser_mkfun(length(names), function (vals)
                e2 = copy(env)
                for (nm, v) in zip(names, vals)
                    e2[nm] = v
                end
                return _stringParser_eval(body, e2)
            end)
        elseif h === :block
            vals = [_stringParser_eval(a, env) for a in ex.args if !(a isa LineNumberNode)]
            return length(vals) == 1 ? vals[1] : vcat(vals...)
        elseif h === :call
            f = ex.args[1]
            args = Any[_stringParser_eval(a, env) for a in ex.args[2:end]]
            return _stringParser_apply(f, args)
        elseif h === :vect || h === :vcat || h === :hcat || h === :row
            vals = Any[_stringParser_eval(a, env) for a in ex.args]
            return h === :hcat || h === :row ? hcat(vals...) : vcat(vals...)
        elseif h === :comparison
            # a < b < c is not MATLAB; evaluate pairwise left to right.
            v = _stringParser_eval(ex.args[1], env)
            for k in 2:2:length(ex.args)
                v = _stringParser_apply(ex.args[k], Any[v, _stringParser_eval(ex.args[k+1], env)])
            end
            return v
        elseif h === :&& || h === :||
            a = _stringParser_eval(ex.args[1], env)
            b = _stringParser_eval(ex.args[2], env)
            return h === :&& ? broadcast(&, a, b) : broadcast(|, a, b)
        end
    end
    cheb_error("CHEBFUN:STRINGPARSER:eval:unsupported", "Unsupported expression $(ex).")
end

_stringParser_isnum(x) = x isa Number || x isa AbstractArray{<:Number}

# The umbrella supplies the original shared namespace when it is loaded.
const _stringParser_namespace = Ref{Module}(@__MODULE__)

function _stringParser_lookup(name::Symbol)
    for mod in (_stringParser_namespace[], Chebfun1D, ChebfunCore)
        isdefined(mod, name) && return getfield(mod, name)
    end
    cheb_error("MATLAB:UndefinedFunction", "Undefined function '$(name)'.")
end

# Apply a MATLAB operator or function.
function _stringParser_apply(f, args)
    if f in (:+, :.+)
        length(args) == 1 && return args[1]
        return _stringParser_isnum(args[1]) && _stringParser_isnum(args[2]) ?
               args[1] .+ args[2] : args[1] + args[2]
    elseif f in (:-, :.-)
        length(args) == 1 && return -args[1]
        return _stringParser_isnum(args[1]) && _stringParser_isnum(args[2]) ?
               args[1] .- args[2] : args[1] - args[2]
    elseif f === :.*
        return broadcast(*, args[1], args[2])
    elseif f === :./
        return broadcast(/, args[1], args[2])
    elseif f === :.\
        return broadcast(\, args[1], args[2])
    elseif f === :.^
        return _stringParser_isnum(args[1]) && _stringParser_isnum(args[2]) ?
               mpower(args[1], args[2]) : broadcast(^, args[1], args[2])
    elseif f === :*
        return args[1] * args[2]
    elseif f === :/
        return args[1] / args[2]
    elseif f === :^
        return _stringParser_isnum(args[1]) && _stringParser_isnum(args[2]) ?
               mpower(args[1], args[2]) : args[1]^args[2]
    elseif f in (:<, :>, :<=, :>=, :(==), :!=, :.<, :.>, :.<=, :.>=, :.==, :.!=)
        op = Dict(:< => <, :> => >, :<= => <=, :>= => >=, :(==) => ==, :!= => !=,
                  :.< => <, :.> => >, :.<= => <=, :.>= => >=, :.== => ==, :.!= => !=)[f]
        return broadcast(op, args[1], args[2])
    elseif f === :!
        return broadcast(!, args[1])
    elseif f isa Symbol
        fun = _stringParser_lookup(f)
        if length(args) == 1 && _stringParser_isnum(args[1])
            # MATLAB semantics for numbers (e.g. sqrt(-1) is complex).
            return _adchebfun_fun(fun, args[1])
        end
        return fun(args...)
    end
    cheb_error("CHEBFUN:STRINGPARSER:eval:unsupported", "Unsupported operation $(f).")
end

# Functions with a fixed number of arguments (so that nargin works).
for N in 0:9
    argnames = [Symbol("a", i) for i in 1:N]
    @eval _stringParser_mkfun(::Val{$N}, g) = ($(argnames...),) -> g(($(argnames...),))
end
_stringParser_mkfun(n::Integer, g) = _stringParser_mkfun(Val(n), g)

"""
    f = stringParser_anon2fun(anFun)

Turn a MATLAB anonymous function string as returned by
`stringParser_str2anon` (e.g. `"@(x,u) diff(u,2)+sin(x).*u-1"`) into a Julia
function with the same arguments (MATLAB: `eval(anFun)`).  The expression is
evaluated with MATLAB semantics: `.*`, `./`, `.^` are the elementwise
operators of CHEBFUN, ADCHEBFUN and TREEVAR objects, `[a;b]` concatenates.
A vector of strings gives a vector of functions.
"""
function stringParser_anon2fun(anFun::AbstractString)
    str = strip(anFun)
    startswith(str, "@(") || cheb_error("CHEBFUN:STRINGPARSER:anon2fun:notAnon",
                                        "Expected an anonymous function string @(...) ...")
    j = findfirst(')', str)
    names = Symbol[Symbol(strip(a)) for a in split(str[3:j-1], ",") if !isempty(strip(a))]
    body = strip(str[j+1:end])
    jbody = _stringParser_matlab2julia(body)
    if _stringParser_toplevelsemicolon(jbody)
        jbody = "[" * jbody * "]"
    end
    ex = Meta.parse(jbody)
    return _stringParser_mkfun(length(names), function (vals)
        env = Dict{Symbol,Any}()
        for (nm, v) in zip(names, vals)
            env[nm] = v
        end
        return _stringParser_eval(ex, env)
    end)
end
stringParser_anon2fun(anFuns::AbstractVector) = [stringParser_anon2fun(a) for a in anFuns]

"""
    f = stringParser_str2fun(str, problemType="bvp", fieldType=nothing)

`stringParser_anon2fun(stringParser_str2anon(str, problemType, fieldType))`:
the function described by the natural syntax string `str`, as used by
`chebop("u'' + u")` (MATLAB: `op = eval(stringParser.str2anon(op, 'bvp',
'de'))`).
"""
stringParser_str2fun(str, problemType = "bvp", fieldType = nothing) =
    stringParser_anon2fun(stringParser_str2anon(str, problemType, fieldType))
