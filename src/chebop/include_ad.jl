# Source files of the chebop/ad group: @adchebfun, @treeVar, @stringParser.
# (Types in types_ad.jl.)
include("ad/adchebfun.jl")
include("ad/adchebfun_testing.jl")
include("ad/treevar.jl")
include("ad/treevar_static.jl")
include("ad/stringparser.jl")

export ADChebfun, TreeVar
export adchebfun, seed, isLinear, getElement, deflationFun, pow2, heaviside, jump, deriv,
    innerProduct
export adchebfun_taylorTesting, adchebfun_taylorTestingBinary, adchebfun_testUnary,
    adchebfun_valueTesting, adchebfun_valueTestingBinary
export treeVar, treeVar_toFirstOrder, treeVar_sortConditions, treeVar_printTree,
    treeVar_plotTree, TreeVarPlot
export stringParser, stringParser_str2anon, stringParser_parSimp, stringParser_anon2fun,
    stringParser_str2fun
