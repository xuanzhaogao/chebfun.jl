# Ports of the static methods of @treeVar: expandTree.m, splitTree.m,
# tree2infix.m, toAnon.m, toRHS.m, toFirstOrder.m, sortConditions.m,
# printTree.m and plotTree.m.
#
# MATLAB builds the first order reformulation as strings of infix
# expressions (`plus(u(2), times(eq1_var1, sin(u(1))))`) which are turned
# into anonymous functions with EVAL, after the variables (scalars and
# CHEBFUNs) appearing in them have been loaded into the workspace.  The port
# builds the same strings; `_treeVar_toAnon` / `_treeVar_toRHS` parse them
# (they are valid Julia syntax) and return closures that evaluate the parsed
# expression with the variables in VARARRAY, giving the MATLAB functions the
# MATLAB semantics (`plus`, `times`, ... elementwise; `u(k)` indexing;
# `coeffs{k}`; MATLAB-exact scalar elementary functions).

# ------------------------------------------------------------- helpers ----
"""
    _treeVar_nargin(f)

MATLAB `nargin(f)` of a function handle: the number of declared arguments
of `f` (negative if it has a vararg).
"""
function _treeVar_nargin(f)
    n = 0
    va = false
    for m in methods(f)
        k = m.nargs - 1
        if k >= n
            n = k
            va = m.isva
        end
    end
    return va ? -n : n
end

# Elements of the result of evaluating a function with TREEVAR arguments
# (MATLAB TREEVAR arrays are Julia arrays of TreeVars).
_treeVar_elems(r::TreeVar) = TreeVar[r]
_treeVar_elems(r::AbstractArray) = vec(r)
_treeVar_elems(r::Tuple) = r

# MATLAB num2str of a vector of integers (e.g. '1  0  2').
function _treeVar_num2str(v)
    v = vec(collect(v))
    isempty(v) && return ""
    if all(x -> isinteger(x), v)
        vi = Int.(v)
        w = maximum(length(string(abs(x))) for x in vi) + 2 + (any(x -> x < 0, vi) ? 1 : 0)
        s = join(lpad(string(x), w) for x in vi)
        return lstrip(s)
    end
    return join((num2str(x) for x in v), "  ")
end

# ---------------------------------------------------------- expandTree ----
"""
    newTree = _treeVar_expandTree(tree, maxOrder)

Port of the private static method treeVar.expandTree: convert expressions
like `5*(diff(u) + u)` to `5*diff(u) + 5*u`, so that the highest order
derivatives appearing in the equation stand alone (not inside parentheses
where other variables with lower differential order appear).
"""
function _treeVar_expandTree(tree, maxOrder)
    if !_treeVar_isstruct(tree) || tree.height <= 1 || all(tree.diffOrder .< maxOrder) ||
       (!_treeVar_true(tree.hasTerms) && sum(tree.ID) <= 1)
        # We don't need to worry about expanding the tree.
        return tree
    elseif tree.numArgs == 1
        # If we have a unary operator, MATLAB expands the center node
        # recursively with the unqualified call `expandTree(tree.center,
        # maxOrder)`, which fails since EXPANDTREE is a static method (and
        # would drop the unary operator).  Reproduce MATLAB's error:
        cheb_error("MATLAB:UndefinedFunction",
                   "Undefined function 'expandTree' for input arguments of type 'struct'.")
    elseif tree.method in ("plus", "minus")
        # We're at a + or a -, so expand the syntax tree recursively:
        tree = copy(tree)
        tree.left = _treeVar_expandTree(tree.left, maxOrder)
        tree.right = _treeVar_expandTree(tree.right, maxOrder)
        return tree
    end

    # Must be at .*, ./ or .^.
    # If both left and right arguments to the operator are syntax trees, and
    # the highest order derivative appear in any, we must have nonlinearities
    # in the highest order derivative. This is not supported.
    if _treeVar_isstruct(tree.left) && _treeVar_isstruct(tree.right) &&
       any(tree.diffOrder .== maxOrder)
        cheb_error("CHEBFUN:TREEVAR:expandTree:nonlinearity",
                   "Nonlinearity in highest order derivative detected.\nUnable to convert to first order format.")
    end

    # Find out what kind of argument we're dealing with for the left argument
    # of the operator
    leftNumArgs = _treeVar_isstruct(tree.left) ? tree.left.numArgs : 0
    # Find out what kind of argument we're dealing with for the right
    # argument of the operator:
    rightDiffOrder = 0
    if !_treeVar_isstruct(tree.right)
        rightDiffOrder = 0
        rightNumArgs = 0
    else
        rightNumArgs = tree.right.numArgs
    end

    # Split up the left tree depending on how many children it has.
    local leftTree, leftDiffOrder, leftHeight, leftLeft, leftRight
    if leftNumArgs == 0 || (tree.left.method == "diff" && tree.left.height <= 1)
        # A CHEBFUN/scalar left tree, or differentiating one of the basis
        # variables directly. No splitting is needed.
        leftTree = tree.left
        leftDiffOrder = 0 .* tree.diffOrder
        leftHeight = 0
        splitLeft = false
    elseif leftNumArgs == 1
        # Unary operator case: recursively split up the child tree.
        leftTree = _treeVar_expandTree(tree.left, maxOrder)
        leftDiffOrder = leftTree.diffOrder
        leftHeight = leftTree.height
        splitLeft = false
    else
        # Binary operator case: need to split at the current level.
        leftLeft = _treeVar_expandTree(tree.left.left, maxOrder)
        leftRight = _treeVar_expandTree(tree.left.right, maxOrder)
        splitLeft = true
    end

    # Split up the right tree depending on how many children it has.
    local rightTree, rightHeight, rightLeft, rightRight
    if rightNumArgs == 0 || (tree.right.method == "diff" && tree.right.height <= 1)
        rightTree = tree.right
        rightDiffOrder = 0 .* tree.diffOrder
        rightHeight = 0
        splitRight = false
    elseif rightNumArgs == 1
        rightTree = _treeVar_expandTree(tree.right, maxOrder)
        rightDiffOrder = rightTree.diffOrder
        rightHeight = 0
        splitRight = false
    else
        rightLeft = _treeVar_expandTree(tree.right.left, maxOrder)
        rightRight = _treeVar_expandTree(tree.right.right, maxOrder)
        splitRight = true
    end

    # If we had to split either the left tree or the right tree, construct
    # new syntax trees which we'll then glue together below.
    local newLeft, newRight
    if !splitLeft && !splitRight
        # The simple case, no splitting required.
        newLeft = leftTree
        newRight = rightTree
    elseif splitLeft && !splitRight
        # Had to split on the left, not the right.
        newLeft = MStruct(:method => "times", :numArgs => 2,
                          :left => leftLeft, :right => rightTree,
                          :diffOrder => max.(_treeVar_getDifforder(leftLeft), rightDiffOrder),
                          :height => max(_treeVar_getHeight(leftLeft), rightHeight) + 1,
                          :hasTerms => _treeVar_true(_treeVar_getHasTerms(leftLeft)) ||
                                       _treeVar_true(_treeVar_getHasTerms(rightTree)))
        newRight = MStruct(:method => "times", :numArgs => 2,
                           :left => leftRight, :right => rightTree,
                           :diffOrder => max.(_treeVar_getDifforder(leftRight), rightDiffOrder) .+ 1,
                           :height => max(_treeVar_getHeight(leftRight), rightHeight) + 1,
                           :hasTerms => _treeVar_true(_treeVar_getHasTerms(leftRight)) ||
                                        _treeVar_true(_treeVar_getHasTerms(rightTree)))
    elseif !splitLeft && splitRight
        # Had to split on the right, not the left.
        newLeft = MStruct(:method => "times", :numArgs => 2,
                          :left => leftTree, :right => rightLeft,
                          :diffOrder => max.(leftDiffOrder, _treeVar_getDifforder(rightLeft)),
                          :height => max(leftHeight, _treeVar_getHeight(rightLeft)) + 1,
                          :hasTerms => _treeVar_true(_treeVar_getHasTerms(leftTree)) ||
                                       _treeVar_true(_treeVar_getHasTerms(rightLeft)))
        newRight = MStruct(:method => "times", :numArgs => 2,
                           :left => leftTree, :right => rightRight,
                           :diffOrder => max.(leftDiffOrder, _treeVar_getDifforder(rightRight)),
                           :height => max(leftHeight, _treeVar_getHeight(rightRight) + 1),
                           :hasTerms => _treeVar_true(_treeVar_getHasTerms(leftTree)) ||
                                        _treeVar_true(_treeVar_getHasTerms(rightRight)))
    else
        # (Splitting both trees indicates a nonlinearity in the highest order
        # derivative; MATLAB fails here with undefined variables.)
        cheb_error("MATLAB:UndefinedFunction", "Undefined function or variable 'newLeft'.")
    end

    # If the left or right trees still have multiple terms left in them, we
    # need to split them up recursively:
    if _treeVar_isstruct(newLeft) && _treeVar_true(newLeft.hasTerms)
        newLeft = _treeVar_expandTree(newLeft, maxOrder)
    end
    if _treeVar_isstruct(newRight) && _treeVar_true(newRight.hasTerms)
        newRight = _treeVar_expandTree(newRight, maxOrder)
    end

    # Add together the new left and right trees, splitting complete!
    return MStruct(:method => "plus", :numArgs => 2,
                   :left => newLeft, :right => newRight,
                   :diffOrder => max.(newLeft.diffOrder, newRight.diffOrder),
                   :height => max(newLeft.height, newRight.height) + 1,
                   :hasTerms => _treeVar_true(newLeft.hasTerms) || _treeVar_true(newRight.hasTerms))
end

# The diffOrder, height and hasTerms of a child node that may be a CHEBFUN or
# scalar rather than a syntax tree.
_treeVar_getDifforder(t) = _treeVar_isstruct(t) ? t.diffOrder : 0
_treeVar_getHeight(t) = _treeVar_isstruct(t) ? t.height : 0
_treeVar_getHasTerms(t) = _treeVar_isstruct(t) ? t.hasTerms : 0

# ----------------------------------------------------------- splitTree ----
"""
    newTree, derTree = _treeVar_splitTree(tree, maxOrder)

Port of the private static method treeVar.splitTree: split a syntax tree
into the part where the highest order derivative appears (DERTREE, e.g.
`5*diff(u)` in `5*diff(u) + sin(u)`) and the remaining part (NEWTREE,
`sin(u)`).  Empty trees are `nothing`.
"""
function _treeVar_splitTree(tree, maxOrder)
    # Find what variables we have actually computed derivatives of.
    diffVar = maxOrder .> 0
    # If our input is not a syntax tree, we can be certain we don't need to
    # split it.
    if !_treeVar_isstruct(tree)
        return tree, nothing
    end
    # Find the diffOrders in the input tree.
    treeDiffOrder = tree.diffOrder
    # If our tree doesn't have any derivatives of highest order that appear in
    # the problem, we can return the subtree.
    if all(treeDiffOrder[diffVar] .< maxOrder[diffVar])
        return tree, nothing
    end
    # Split the tree recursively, depending on how many inputs the operator
    # takes.
    if tree.numArgs == 1
        if tree.method == "uminus"
            # For a unary minus, convert it to a "-1*" tree and split:
            tempTree = MStruct(:method => "times", :numArgs => 2,
                               :left => -1, :right => tree.center,
                               :diffOrder => tree.diffOrder, :height => tree.height,
                               :ID => tree.ID, :hasTerms => tree.hasTerms)
            return _treeVar_splitTree(tempTree, maxOrder)
        else
            # Otherwise, we can simply split the center node:
            return _treeVar_splitTree(tree.center, maxOrder)
        end
    elseif tree.numArgs == 2
        if tree.method in ("diff", "times", "rdivide")
            # After expandTree(), the input TREE must be the derivative tree.
            return nothing, tree
        end
        # We're at + or -, split the left and right children trees
        # recursively.
        newTreeLeft, derTreeLeft = _treeVar_splitTree(tree.left, maxOrder)
        newTreeRight, derTreeRight = _treeVar_splitTree(tree.right, maxOrder)

        if _treeVar_isempty(newTreeLeft)
            # We only had a derivative part on the left: the non-derivative
            # part is the one of the right tree (with a UMINUS if needed).
            newTree = _treeVar_oneTreeFromRight(newTreeRight, tree.method)
        elseif _treeVar_isempty(newTreeRight)
            # We only had a derivative part on the right.
            newTree = newTreeLeft
        elseif !_treeVar_isstruct(newTreeLeft) && !_treeVar_isstruct(newTreeRight)
            # Both left and right trees were a CHEBFUN or scalar: combine them.
            newTree = _treeVar_evalMethod(tree.method, newTreeLeft, newTreeRight)
        else
            # Non derivative parts on both left and right: combine them.
            if !_treeVar_isstruct(newTreeLeft)
                newDiffOrder = newTreeRight.diffOrder
                newHeight = newTreeRight.height
            elseif !_treeVar_isstruct(newTreeRight)
                newDiffOrder = newTreeLeft.diffOrder
                newHeight = newTreeLeft.height
            else
                newDiffOrder = max.(newTreeLeft.diffOrder, newTreeRight.diffOrder)
                newHeight = max(newTreeLeft.height, newTreeRight.height)
            end
            newTree = MStruct(:method => tree.method, :numArgs => tree.numArgs,
                              :left => newTreeLeft, :right => newTreeRight,
                              :diffOrder => newDiffOrder, :height => newHeight)
        end

        if _treeVar_isempty(derTreeLeft)
            # Left child tree only consisted of non-derivative part.
            derTree = _treeVar_oneTreeFromRight(derTreeRight, tree.method)
        elseif _treeVar_isempty(derTreeRight)
            # Right child tree only consisted of non-derivative part.
            derTree = derTreeLeft
        else
            # Combine the left and right derivative subtrees.
            derTree = MStruct(:method => tree.method, :numArgs => tree.numArgs,
                              :left => derTreeLeft, :right => derTreeRight,
                              :diffOrder => max.(derTreeLeft.diffOrder, derTreeRight.diffOrder),
                              :height => max(derTreeLeft.height, derTreeRight.height))
        end
        return newTree, derTree
    end
    cheb_error("MATLAB:UndefinedFunction", "Output argument newTree not assigned.")
end

# Convert binary minus to uminus when the left tree is empty.
function _treeVar_oneTreeFromRight(tree, operator)
    if operator == "minus"
        if _treeVar_isstruct(tree)
            # If the input is a syntax tree, add a UMINUS on the top of it.
            return MStruct(:method => "uminus", :numArgs => 1, :center => tree,
                           :diffOrder => tree.diffOrder, :ID => tree.ID,
                           :height => tree.height + 1)
        else
            # Input was a CHEBFUN or a scalar, can simply negate it.
            return tree === nothing ? nothing : _adchebfun_uminus(tree)
        end
    else
        # Didn't have a MINUS(), so can simply return the input.
        return tree
    end
end

# MATLAB eval([method, '(a, b)']) for the methods appearing in syntax trees,
# and the functions appearing in the infix strings.
function _treeVar_evalMethod(method::AbstractString, a, b)
    method == "plus" && return _adchebfun_plus(a, b)
    method == "minus" && return _adchebfun_minus(a, b)
    method == "times" && return _adchebfun_times(a, b)
    method == "rdivide" && return _adchebfun_rdivide(a, b)
    method == "power" && return _adchebfun_power(a, b)
    method == "compose" && return compose(a, b)
    method == "feval" && return feval(a, b)
    cheb_error("CHEBFUN:TREEVAR:eval:unknownMethod", "Unknown method $method.")
end

# MATLAB-semantics scalar versions of the univariate treeVar methods.
const _TREEVAR_SCALAROPS = Dict{String,Any}(
    "abs" => abs, "acos" => macos, "acosd" => _elementary_macosd,
    "acot" => _elementary_macot, "acoth" => macoth, "acsc" => macsc,
    "acscd" => _elementary_macscd, "acsch" => _elementary_macsch, "airy" => mairy,
    "asec" => masec, "asecd" => _elementary_masecd, "asech" => masech, "asin" => masin,
    "asind" => _elementary_masind, "asinh" => masinh, "atan" => matan,
    "atand" => _elementary_matand, "atanh" => matanh, "conj" => conj, "cos" => cos,
    "cosd" => cosd, "cosh" => mcosh, "cot" => _elementary_mcot, "cotd" => cotd,
    "coth" => _elementary_mcoth, "csc" => csc, "cscd" => cscd, "csch" => _elementary_mcsch,
    "exp" => mexp, "expm1" => mexpm1, "imag" => imag, "log" => mlog, "log10" => mlog10,
    "log2" => mlog2, "log1p" => mlog1p, "pow2" => (x -> mpower(2, x)), "real" => real,
    "sec" => sec, "secd" => secd, "sech" => _elementary_msech, "sin" => sin, "sind" => sind,
    "sinh" => msinh, "sqrt" => msqrt, "tan" => mtan, "tand" => tand, "tanh" => mtanh,
    "uminus" => (x -> -x), "uplus" => identity)

function _treeVar_evalUnary(method::AbstractString, x)
    if _adchebfun_isnumeric(x)
        f = _TREEVAR_SCALAROPS[method]
        return x isa Number ? f(x) : map(f, x)
    end
    # CHEBFUN argument: the CHEBFUN method of that name.
    return getfield(@__MODULE__, Symbol(method))(x)
end

# ---------------------------------------------------------- tree2infix ----
"""
    infixOut, varArray = _treeVar_tree2infix(tree, eqno, indexStart, isCoeffFun)

Port of the private static method treeVar.tree2infix: convert a syntax tree
to infix form (a string).  VARARRAY lists the unique identifiers and values
(`name => value`) of the variables (scalars or CHEBFUNs) appearing in the
equation.  For coefficient functions (ISCOEFFFUN true), CHEBFUNs are composed
with the independent variable, otherwise evaluated at it.
"""
function _treeVar_tree2infix(tree, eqno, indexStart, isCoeffFun)
    # If the TREE is empty, do nothing.
    if _treeVar_isempty(tree)
        return "", Pair{String,Any}[]
    end
    varArray = Pair{String,Any}[]
    # Start the recursive call for converting a syntax tree to infix form.
    infixOut, _ = _treeVar_toInfix(tree, eqno, indexStart, 1, varArray, isCoeffFun)
    return infixOut, varArray
end

function _treeVar_toInfix(tree, eqno, indexStart, varCounter, varArray, isCoeffFun)
    numArgs = _treeVar_isstruct(tree) ? tree.numArgs : -1
    if numArgs == -1
        # A leaf of the syntax tree that is either a scalar or a CHEBFUN.
        return _treeVar_scalarChebfunInfix(eqno, varCounter, tree, varArray, isCoeffFun)
    elseif numArgs == 0
        # The TREEVAR constructor level: the dependent variable u and its index.
        return join("u($(i))" for i in indexStart[tree.ID]), varCounter
    elseif numArgs == 1
        # Unary operator tree, convert it recursively to a infix form string.
        tempOut, varCounter = _treeVar_toInfix(tree.center, eqno, indexStart, varCounter,
                                               varArray, isCoeffFun)
        return "$(tree.method)($(tempOut))", varCounter
    else
        # Binary operator tree.
        if tree.method == "diff"
            # Differentiation: index U using the differential order (stored in
            # TREE.RIGHT) and INDEXSTART.
            return join("u($(tree.right + i))" for i in indexStart[tree.ID]), varCounter
        end
        if _treeVar_isstruct(tree.left)
            leftInfix, varCounter = _treeVar_toInfix(tree.left, eqno, indexStart, varCounter,
                                                     varArray, isCoeffFun)
        else
            leftInfix, varCounter = _treeVar_scalarChebfunInfix(eqno, varCounter, tree.left,
                                                                varArray, isCoeffFun)
        end
        if _treeVar_isstruct(tree.right)
            rightInfix, varCounter = _treeVar_toInfix(tree.right, eqno, indexStart, varCounter,
                                                      varArray, isCoeffFun)
        else
            rightInfix, varCounter = _treeVar_scalarChebfunInfix(eqno, varCounter, tree.right,
                                                                 varArray, isCoeffFun)
        end
        return "$(tree.method)($(leftInfix), $(rightInfix))", varCounter
    end
end

# Convert a scalar/CHEBFUN leaf to infix form (pushes to VARARRAY).
function _treeVar_scalarChebfunInfix(eqno, varCounter, tree, varArray, isCoeffFun)
    varName = "eq$(eqno)_var$(varCounter)"
    if _adchebfun_isnumeric(tree)
        infixOut = varName
    elseif isCoeffFun
        # Compose the CHEBFUN, so that we get a new CHEBFUN.
        infixOut = "compose(t," * varName * ")"
    else
        # Evaluate the CHEBFUN at given points.
        infixOut = "feval(" * varName * ",t)"
    end
    push!(varArray, varName => tree)
    return infixOut, varCounter + 1
end

# ------------------------------------------------------- toAnon / toRHS ----
# Evaluate a parsed infix expression with the variables in ENV.
function _treeVar_evalInfix(ex, env)
    if ex isa Symbol
        return env[ex]
    elseif ex isa Number || ex isa AbstractString
        return ex
    elseif ex isa Expr
        if ex.head === :call
            f = ex.args[1]
            if f === :u
                # u(k): index into the vector of unknowns.
                u = env[:u]
                return u[Int(_treeVar_evalInfix(ex.args[2], env))]
            elseif f isa Expr && f.head === :curly
                # coeffs{k}(t): evaluate the CHEBFUN coefficient.
                c = _treeVar_evalInfix(f, env)
                return feval(c, _treeVar_evalInfix(ex.args[2], env))
            end
            args = [_treeVar_evalInfix(a, env) for a in ex.args[2:end]]
            if f === :./
                return _adchebfun_rdivide(args[1], args[2])
            end
            name = String(f)
            if length(args) == 1
                return _treeVar_evalUnary(name, args[1])
            else
                return _treeVar_evalMethod(name, args[1], args[2])
            end
        elseif ex.head === :curly
            # coeffs{k}
            return env[ex.args[1]][Int(_treeVar_evalInfix(ex.args[2], env))]
        elseif ex.head === :vcat || ex.head === :vect
            vals = [_treeVar_evalInfix(a, env) for a in ex.args]
            return vcat(vals...)
        end
    end
    cheb_error("CHEBFUN:TREEVAR:eval:unknownExpression", "Cannot evaluate expression $(ex).")
end

"""
    anonFun = _treeVar_toAnon(infix, varArray)

Port of the private static method treeVar.toAnon: convert the infix form
of an expression to the function `(t, u) -> ...`, with the variables in
VARARRAY loaded in its workspace.
"""
function _treeVar_toAnon(infix, varArray)
    isempty(infix) && cheb_error("MATLAB:m_incomplete_statement",
                                 "Incomplete or misformed expression or statement.")
    ex = Meta.parse(infix)
    env0 = Dict{Symbol,Any}(Symbol(p.first) => p.second for p in varArray)
    return function (t, u)
        env = copy(env0)
        env[:t] = t
        env[:u] = u
        return _treeVar_evalInfix(ex, env)
    end
end

"""
    anonFun = _treeVar_toRHS(systemInfix, varArrays, coeffs, indexStart, totalDiffOrders)

Port of the private static method treeVar.toRHS: convert the infix
expressions of the equations to the function `(t, u) -> [...]` describing
the first order system `u' = f(t, u)` (the expressions are divided by the
COEFFS multiplying the highest order derivatives).
"""
function _treeVar_toRHS(systemInfix, varArrays, coeffs, indexStart, totalDiffOrders)
    # Load the variables from VARARRAYS.
    env0 = Dict{Symbol,Any}()
    for varArray in varArrays
        varArray === nothing && continue
        for p in varArray
            env0[Symbol(p.first)] = p.second
        end
    end
    env0[:coeffs] = coeffs
    # Initialise an empty string, to which we'll add the infix expressions.
    infixForm = ""
    for sysCounter in eachindex(systemInfix)
        # The first order reformulation: e.g. for diff(u,3) + sin(u), the
        # strings 'u(2); u(3); '.
        varString = ""
        for orderCounter in 1:totalDiffOrders[sysCounter]-1
            varString *= "u($(orderCounter + indexStart[sysCounter])); "
        end
        # Divide through by the coefficients of the highest derivative.
        if _adchebfun_isnumeric(coeffs[sysCounter])
            coeffStr = "coeffs{$(sysCounter)}"
        else
            # A CHEBFUN: evaluate it at T.
            coeffStr = "coeffs{$(sysCounter)}(t)"
        end
        infixForm *= varString * systemInfix[sysCounter] * "./" * coeffStr * "; "
    end
    # Surround by [] (MATLAB adds the @(t,u) and EVALs the string).
    infixForm = "[" * infixForm * "]"
    ex = Meta.parse(infixForm)
    return function (t, u)
        env = copy(env0)
        env[:t] = t
        env[:u] = u
        return _treeVar_evalInfix(ex, env)
    end
end

# -------------------------------------------------------- toFirstOrder ----
"""
    funOut, indexStart, problemDom, coeffs, totalDiffOrders =
        treeVar_toFirstOrder(funIn, rhs, domain[, numArgs, cellArg])

Port of the static method `treeVar.toFirstOrder`: convert the higher order
ODE `funIn(x, u, ...) = rhs` (e.g. `u -> diff(u, 2) + sin(u)`, usually the
OP field of a CHEBOP) to a first order system.

* `funOut(t, u)`  -- the first order reformulation, `u' = funOut(t, u)`;
* `indexStart`    -- at which index each variable (and its derivatives)
                     starts in the vector `u`;
* `problemDom`    -- the domain including the breakpoints of the problem;
* `coeffs`        -- the coefficients multiplying the highest order
                     derivatives (numbers or CHEBFUNs);
* `totalDiffOrders` -- the maximum differential order of each variable.

With `numArgs` and `cellArg = true`, `funIn` uses CHEBMATRIX syntax
`(x, u) -> [diff(u[1]) + u[2]; ...]` with `numArgs` unknowns.
"""
function treeVar_toFirstOrder(funIn, rhs, domain, numArgs = nothing, cellArg = false)
    # Independent variable on the domain
    t = chebfun(x -> x, _adchebfun_dom(domain))
    nf = _treeVar_nargin(funIn)
    if numArgs === nothing
        # The first argument to funIn is the independent variable (unless it
        # takes only one argument).
        numArgs = max(1, nf - 1)
        cellArg = false
    end
    cellArg = cellArg isa Bool ? cellArg : (cellArg != 0)
    args = Vector{TreeVar}(undef, numArgs)
    argsVec = zeros(Int, numArgs)
    # Populate the args cell
    for argCount in 1:numArgs
        argsVec[argCount] = 1
        args[argCount] = treeVar(argsVec, domain)
        # Reset the index vector
        argsVec = 0 .* argsVec
    end
    # Evaluate FUNIN with the TREEVAR arguments.
    if cellArg
        fevalResult = funIn(t, args)
    elseif nf == 1
        fevalResult = funIn(args...)
    else
        fevalResult = funIn(t, args...)
    end
    res = _treeVar_elems(fevalResult)

    # If we got passed the problem as N\0, repmat the RHS.
    if rhs isa Number || (rhs isa AbstractArray{<:Number} && length(rhs) == 1)
        rhs = fill(rhs isa Number ? rhs : rhs[1], length(res))
    end
    # Ensure RHS is a CHEBMATRIX
    if !(rhs isa AbstractChebMatrix)
        rhs = chebmatrix(rhs, domain)
    end

    # Initialize cells to store the infix forms of the expressions, the
    # coefficients and the variables appearing.
    nRes = length(res)
    systemInfix = Vector{String}(undef, nRes)
    coeffs = Vector{Any}(undef, nRes)
    varArrays = Vector{Any}(nothing, nRes)

    # Breakpoints caused by piecewise coefficients and the RHS:
    problemDom = res[1].domain
    for resCounter in 2:nRes
        problemDom = _adchebfun_union(problemDom, res[resCounter].domain)
    end
    problemDom = _adchebfun_union(problemDom, rhs.domain)

    # The maximum diffOrder of each variable appearing in the problem:
    totalDiffOrders = zeros(Int, numArgs)
    for wCounter in 1:nRes
        totalDiffOrders = max.(totalDiffOrders, res[wCounter].tree.diffOrder)
    end
    # INDEXSTART denotes at which index we should start indexing each variable
    # from.
    indexStart = [1; cumsum(totalDiffOrders[1:end-1]) .+ 1]
    # INDEXSTARTDER also gives the highest order derivatives their own index.
    indexStartDer = indexStart .+ (0:numArgs-1)
    # COEFFARG is used to evaluate the coefficient functions.
    coeffArg = zeros(indexStartDer[end] + totalDiffOrders[end])

    for wCounter in 1:nRes
        # The current result we're looking at.
        r = res[wCounter]
        # Current diffOrders
        diffOrders = r.tree.diffOrder
        # Ensure that we never have the highest derivatives of more than one
        # variable appearing in a single equation:
        if sum(totalDiffOrders .== diffOrders) > 1
            cheb_error("CHEBFUN:TREEVAR:toFirstOrder:diffOrders",
                       "The highest order derivative of more than one variable appears to be\n" *
                       "present in the same equation. Unable to convert to first order format.")
        end
        # Expand the tree, so that PLUS rather than TIMES is sitting at the top.
        expTree = _treeVar_expandTree(r.tree, totalDiffOrders)
        # Split the tree into derivative part and non-derivative part.
        newTree, derTree = _treeVar_splitTree(expTree, totalDiffOrders)
        # If newTree is empty, we only have a derivative part in the
        # expression: replace it with a 0.
        if _treeVar_isempty(newTree)
            newTree = 0
        end
        # The variable whose highest derivative appears in the current
        # expression (this is also the order in which the equations are
        # stored).
        maxDerLocs = findall(expTree.diffOrder .== totalDiffOrders)
        length(maxDerLocs) == 1 || cheb_error("CHEBFUN:TREEVAR:toFirstOrder:diffOrders",
            "Unable to determine the highest order derivative in the equation.")
        maxDerLoc = maxDerLocs[1]
        # Convert the derivative part to infix form (a coefficient function).
        infixDer, varArrayDer = _treeVar_tree2infix(derTree, maxDerLoc, indexStartDer, true)
        # The function giving the coefficient of the highest order derivative:
        coeffFun = _treeVar_toAnon(infixDer, varArrayDer)
        # Reset coeffArg for next evaluation:
        coeffArg = 0 .* coeffArg
        # Replace one of the 0s with 1 so that we can evaluate COEFFFUN:
        if maxDerLoc == numArgs
            coeffArg[end] = 1
        else
            coeffArg[indexStartDer[maxDerLoc+1]-1] = 1
        end
        # Evaluate the COEFFFUN to the coefficient!
        coeffs[maxDerLoc] = coeffFun(t, coeffArg)
        # Move the remaining syntax tree to the right-hand side.
        newTree = MStruct(:method => "minus", :numArgs => 2,
                          :left => rhs[wCounter], :right => newTree)
        # Convert current expression to infix form:
        infix, varArray = _treeVar_tree2infix(newTree, maxDerLoc, indexStart, false)
        systemInfix[maxDerLoc] = infix
        varArrays[maxDerLoc] = varArray
    end

    # Convert all the infix expressions, coefficients and variables to a
    # function we can evaluate and use as the RHS of our ODE system:
    funOut = _treeVar_toRHS(systemInfix, varArrays, coeffs, indexStart, totalDiffOrders)
    return funOut, indexStart, problemDom, coeffs, totalDiffOrders
end

# ------------------------------------------------------ sortConditions ----
"""
    idx = treeVar_sortConditions(funIn, domain, maxDiffOrders)

Port of the static method `treeVar.sortConditions`: indices sorting the
results of evaluating the initial/final conditions `funIn` (e.g. N.lbc) so
that they are in the order required by the IVP solvers (u, u', ..., v, v',
...).

Example: for `fun = (u, v) -> [u - 1; diff(v) - 3; v; diff(u) - 2]`,
`treeVar_sortConditions(fun, dom, [2, 2])` is `[1, 4, 3, 2]`.
"""
function treeVar_sortConditions(funIn, domain, maxDiffOrders)
    maxDiffOrders = vec(collect(maxDiffOrders))
    nf = _treeVar_nargin(funIn)
    numArgs = max(nf, length(maxDiffOrders))
    args = Vector{TreeVar}(undef, numArgs)
    argsVec = zeros(Int, numArgs)
    # Populate the args cell with TREEVAR objects.
    for argCount in 1:numArgs
        argsVec[argCount] = 1
        args[argCount] = treeVar(argsVec, domain)
        argsVec = 0 .* argsVec
    end
    # Evaluate FUNIN with the TREEVAR arguments.
    if nf == 1 && length(args) > 1
        # CHEBMATRIX syntax in specifying BCs:
        bcResults = _treeVar_elems(funIn(args))
    else
        bcResults = _treeVar_elems(funIn(args...))
    end
    # Find what constraint operated on what variable, and its diffOrder:
    varList = [Int[] for _ in 1:numArgs]
    diffOrderList = [Int[] for _ in 1:numArgs]
    for tCounter in eachindex(bcResults)
        tempTree = bcResults[tCounter].tree
        # More than one variable in the condition is not supported:
        sum(tempTree.ID) <= 1 ||
            cheb_error("CHEBFUN:TREEVAR:sortConditions:nonSeparated",
                       "For initial value problems, only separated conditions are supported.")
        # Only initial/final conditions on the form we support:
        _treeVar_acceptedCondition(tempTree) ||
            cheb_error("CHEBFUN:TREEVAR:sortConditions:unsupportedCondition",
                       "Initial/final condition not supported. Please ensure that the\n" *
                       "unknown function(s) appear only once in each condition,\n" *
                       "e.g. not as u + u' - 1, and that the coefficient of the unknown\n" *
                       "function is 1, e.g. not 5*u-1. Alternatively, try solving the\n" *
                       "problem in collocation mode (see help cheboppref for details).")
        # The active variable and the diffOrder of the current constraint:
        activeVar = findall(tempTree.ID)
        activeDiffOrder = tempTree.diffOrder[activeVar]
        for a in activeVar
            push!(varList[a], tCounter)
        end
        for (a, d) in zip(activeVar, activeDiffOrder)
            push!(diffOrderList[a], d)
        end
    end
    # Sort the constraints of each variable based on diffOrders:
    idx = Int[]
    for varCounter in 1:numArgs
        diffOrderIndex = sortperm(diffOrderList[varCounter]; alg = MergeSort)
        varDiffOrders = diffOrderList[varCounter][diffOrderIndex]
        dv = diff(varDiffOrders)
        # Values of a too high order derivative?
        varDiffOrders[end] < maxDiffOrders[varCounter] ||
            cheb_error("CHEBFUN:TREEVAR:sortConditions:tooHighOrderCondition",
                       "The value of a derivative of a too high order was specified.")
        # Multiple values for the same derivative?
        (length(varDiffOrders) == 1 || !(any(dv .!= 0) == false)) ||
            cheb_error("CHEBFUN:TREEVAR:sortConditions:multipleConditionsSameVariable",
                       "Multiple initial conditions on the same variable/derivative specified.")
        # Values for all derivatives we expect to appear?
        (all(dv .== 1) && length(varDiffOrders) == maxDiffOrders[varCounter]) ||
            cheb_error("CHEBFUN:TREEVAR:sortConditions:missingConditions",
                       "Solving an nth order IVP/FVP requires specifying values of the \n" *
                       "solution and all the (n-1)st derivatives at the endpoint.")
        (all(dv .== 1) && varDiffOrders[1] == 0) || cheb_error("myError")
        append!(idx, varList[varCounter][diffOrderIndex])
    end
    return idx
end

# Port of the subfunction acceptedCondition of sortConditions.m: FALSE for
# conditions such as 5*u - 1 or u + diff(u).
function _treeVar_acceptedCondition(tree)
    if !_treeVar_isstruct(tree) || tree.height == 0
        return true
    elseif tree.method in ("plus", "minus")
        # If TREE is of height 1, and its operator is + or -, we're OK
        tree.height == 1 && return true
        if !_treeVar_isstruct(tree.left)
            return _treeVar_acceptedCondition(tree.right)
        elseif !_treeVar_isstruct(tree.right)
            return _treeVar_acceptedCondition(tree.left)
        elseif any(tree.left.ID) && any(tree.right.ID)
            return false
        else
            # (MATLAB checks the right subtree twice.)
            return _treeVar_acceptedCondition(tree.right) && _treeVar_acceptedCondition(tree.right)
        end
    elseif tree.method == "diff" && tree.height == 1
        return true
    else
        return false
    end
end

# ----------------------------------------------------------- printTree ----
"""
    s = treeVar_printTree(tree[, varNames[, indentStr]])

Port of the static method `treeVar.printTree`: a string describing the
syntax tree (usually called via `print(t::TreeVar)`).  `varNames` is a
vector of variable names (default `["t", "u"]`, or `["t", "u1", "u2", ...]`).
"""
function treeVar_printTree(tree, varNames = nothing, indentStr = nothing)
    if tree === nothing
        # Print an empty tree:
        return "(empty tree)\n"
    end
    # Number of variables involved in the problem
    numVars = length(tree.ID)
    # Default variable names if none are passed:
    if varNames === nothing
        varNames = Vector{String}(undef, numVars + 1)
        varNames[1] = "t"
        if numVars == 1
            varNames[2] = "u"
        else
            for varCounter in 1:numVars
                varNames[varCounter+1] = "u$(varCounter)"
            end
        end
    end
    s = ""
    varString = tree.method
    if varString == "constr"
        # If we're at a constructor leaf, print correct variable name
        varID = findall(tree.ID)
        varString = isempty(varID) ? varNames[1] : varNames[varID[1]+1]
    end
    if indentStr === nothing
        # We're at the start of the recursion.
        indentStr = ""
        s *= "$(indentStr)$(varString)\tdiffOrder: [$(_treeVar_num2str(tree.diffOrder))]\n"
    else
        # We're inside the recursion.
        if indentStr[end] != '|'
            indStrTemp = indentStr[1:end-1] * "|"
        else
            indStrTemp = indentStr
        end
        s *= "$(indStrTemp)--$(varString)\tdiffOrder: [$(_treeVar_num2str(tree.diffOrder))]\n"
    end
    # Add whitespace to the indentation string.
    indentStr = indentStr * "  "
    # Print the remaining syntax tree recursively:
    if tree.numArgs == 1
        s *= treeVar_printTree(tree.center, varNames, indentStr * " ")
    elseif tree.numArgs == 2
        if _treeVar_isstruct(tree.left)
            s *= treeVar_printTree(tree.left, varNames, indentStr * "|")
        elseif _adchebfun_isnumeric(tree.left)
            s *= "$(indentStr)|--numerical \tValue: $(_treeVar_fmt(tree.left))\n"
        else
            # (MATLAB fprintf's this line and appends its byte count.)
            s *= "$(indentStr)|--chebfun\n"
        end
        if _treeVar_isstruct(tree.right)
            s *= treeVar_printTree(tree.right, varNames, indentStr * " ")
        elseif _adchebfun_isnumeric(tree.right)
            s *= "$(indentStr)|--numerical \tValue: $(_treeVar_fmt(tree.right))\n"
        else
            s *= "$(indentStr)|--chebfun\n"
        end
    end
    return s
end
_treeVar_fmt(x::Real) = @sprintf("%2.2f", x)
_treeVar_fmt(x) = join((@sprintf("%2.2f", v) for v in x), " ")

# ------------------------------------------------------------ plotTree ----
"""
    TreeVarPlot

Layout of a syntax tree computed by `treeVar_plotTree`: node coordinates
`x`, `y`, labels, colours (`:dependent`, `:independent` or `:node`) and the
edges (pairs of node indices).  A RecipesBase recipe plots it
(`plot(treeVar_plotTree(t.tree))` with Plots.jl loaded).
"""
struct TreeVarPlot
    x::Vector{Float64}
    y::Vector{Float64}
    labels::Vector{String}
    kinds::Vector{Symbol}
    edges::Vector{Tuple{Int,Int}}
end

"""
    p = treeVar_plotTree(tree[, varNames])

Port of the static method `treeVar.plotTree`: lay out the syntax tree for
plotting (as in MATLAB: the root at the top, children spread by halving
distances) and return a `TreeVarPlot` (plot it with a RecipesBase-aware
plotting package).
"""
function treeVar_plotTree(tree, varNames = nothing)
    # Number of variables involved in the problem
    numVars = length(tree.ID)
    if varNames === nothing
        varNames = Vector{String}(undef, numVars + 1)
        varNames[1] = "t"
        if numVars == 1
            varNames[2] = "u"
        else
            for varCounter in 1:numVars
                varNames[varCounter+1] = "u$(varCounter)"
            end
        end
    end
    # Starting values for plotting
    startx = 0.5
    deltax = 0.25
    # Layout the tree.
    tree = _treeVar_layoutNodes(tree, startx, deltax, tree.height + 1, tree.height + 1)
    p = TreeVarPlot(Float64[], Float64[], String[], Symbol[], Tuple{Int,Int}[])
    _treeVar_plotTreePlot!(p, tree, varNames)
    return p
end

# Coordinates for where to plot nodes of syntax trees.
function _treeVar_layoutNodes(tree, treex, deltax, currHeight, maxHeight)
    if !_treeVar_isstruct(tree)
        # Scalars or CHEBFUNS appearing in the expression: a dummy tree.
        treeVal = tree
        tree = MStruct()
        tree.numArgs = 0
        tree.method = _adchebfun_isnumeric(treeVal) ? _treeVar_fmt(treeVal) : "chebfun"
        tree.y = currHeight / (maxHeight + 1)
        tree.x = treex
        tree.diffOrder = 0
        return tree
    end
    tree = copy(tree)
    tree.y = currHeight / (maxHeight + 1)
    tree.x = treex
    if tree.numArgs == 1
        tree.center = _treeVar_layoutNodes(tree.center, treex, deltax, currHeight - 1, maxHeight)
    elseif tree.numArgs == 2
        tree.left = _treeVar_layoutNodes(tree.left, treex - deltax, deltax / 2,
                                         currHeight - 1, maxHeight)
        tree.right = _treeVar_layoutNodes(tree.right, treex + deltax, deltax / 2,
                                          currHeight - 1, maxHeight)
    end
    return tree
end

# Collect the nodes and edges (the MATLAB plotting calls).
function _treeVar_plotTreePlot!(p, tree, varNames)
    push!(p.x, tree.x)
    push!(p.y, tree.y)
    me = length(p.x)
    if tree.method == "constr"
        varID = findall(tree.ID)
        push!(p.labels, isempty(varID) ? varNames[1] : varNames[varID[1]+1])
        push!(p.kinds, isempty(varID) ? :independent : :dependent)
    else
        push!(p.labels, tree.method)
        push!(p.kinds, :node)
    end
    children = tree.numArgs == 1 ? (tree.center,) : tree.numArgs == 2 ? (tree.left, tree.right) : ()
    for c in children
        push!(p.edges, (me, length(p.x) + 1))
        _treeVar_plotTreePlot!(p, c, varNames)
    end
    return p
end

RecipesBase.@recipe function _treeVar_recipe(p::TreeVarPlot)
    legend --> false
    xlims --> (0, 1)
    ylims --> (0, 1)
    ticks --> nothing
    title --> "Function evaluation tree"
    for (a, b) in p.edges
        RecipesBase.@series begin
            seriestype := :path
            linecolor --> :steelblue
            [p.x[a], p.x[b]], [p.y[a], p.y[b]]
        end
    end
    seriestype := :scatter
    markersize --> 8
    series_annotations --> p.labels
    p.x, p.y
end
RecipesBase.@recipe _treeVar_recipe(t::TreeVar) = treeVar_plotTree(t.tree)
