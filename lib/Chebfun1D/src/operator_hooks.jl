"""Construct a block matrix from Chebfun data (ChebfunOperators)."""
function chebmatrix end

"""Construct a linear operator from block data (ChebfunOperators)."""
function linop end

"""Construct a bivariate function from ChebFun factors (ChebfunMultivariate)."""
function chebfun2_outerProduct end

"""Construct a bivariate ChebFun (ChebfunMultivariate)."""
function chebfun2 end

"""Construct a rank-one operator from ChebFun factors (ChebfunOperators)."""
function operatorBlock_outer end

"""Construct the pointwise multiplication operator (ChebfunOperators)."""
function operatorBlock_mult end

"""Construct the indefinite integration operator (ChebfunOperators)."""
function operatorBlock_cumsum end

"""Construct the differentiation operator (ChebfunOperators)."""
function operatorBlock_diff end

"""Construct the identity operator (ChebfunOperators)."""
function operatorBlock_eye end

"""Construct the evaluation functional (ChebfunOperators)."""
function functionalBlock_feval end

"""Construct a Fredholm integral operator (ChebfunOperators)."""
function operatorBlock_fred end

"""Construct the integration functional (ChebfunOperators)."""
function functionalBlock_sum end

"""Construct a Volterra integral operator (ChebfunOperators)."""
function operatorBlock_volt end

"""Construct the zero operator (ChebfunOperators)."""
function operatorBlock_zeros end
