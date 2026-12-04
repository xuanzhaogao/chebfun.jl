# Higher packages register their factories in __init__. The calling
# algorithms stay here because they dispatch on ChebFun or Domain.
const _chebfun_operator_factories = Ref{NamedTuple}()
const _chebfun_multivariate_factories = Ref{NamedTuple}()
