chebbroadcastable(::Type{<:Fun}) = true
chebbroadcastable(::Type{ChebFun}) = true
chebbroadcastable(::Type{Quasimatrix}) = true

Base.BroadcastStyle(::Type{T}) where {T<:Union{OneFun,Fun,ChebFun,Quasimatrix}} = ChebStyle()
Base.broadcastable(f::Union{Fun,ChebFun,Quasimatrix}) = f
