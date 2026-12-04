"""Port of linBlock/spy (via CHEBMATRIX/SPY)."""
spy(A::LinBlock, varargin...) = spy(chebmatrix(Any[A]), varargin...)

"""Port of linop/spy: not supported in the Julia port (plotting)."""
spy(L::LinOp, varargin...) =
    cheb_error("CHEBFUN:LINOP:spy:notSupported", "SPY is not supported in the Julia port.")

"""Port of opDiscretization/spy: not supported."""
spy(disc::OpDiscretization, varargin...) =
    cheb_error("CHEBFUN:OPDISCRETIZATION:spy:noSupported",
               "OPDISCRETIZATION currently does not support spy().")
