# ------------------------------------------------------------ plotTree ----
struct _TreeVarPlot <: TreeVarPlot
    x::Vector{Float64}
    y::Vector{Float64}
    labels::Vector{String}
    kinds::Vector{Symbol}
    edges::Vector{Tuple{Int,Int}}
end

"""
    TreeVarPlot

Layout of a syntax tree computed by `treeVar_plotTree`: node coordinates
`x`, `y`, labels, colours (`:dependent`, `:independent` or `:node`) and the
edges (pairs of node indices).  A RecipesBase recipe plots it
(`plot(treeVar_plotTree(t.tree))` with Plots.jl loaded).
"""
TreeVarPlot(x, y, labels, kinds, edges) = _TreeVarPlot(x, y, labels, kinds, edges)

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
