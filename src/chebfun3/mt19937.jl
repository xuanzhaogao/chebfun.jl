# A small Mersenne Twister MT19937 generator, written from the published
# algorithm of M. Matsumoto and T. Nishimura (ACM TOMACS 8 (1998) 3-30;
# reference implementation mt19937ar.c, init_genrand / genrand_int32 /
# genrand_res53).  Chebfun3's constructor seeds MATLAB's generator with
# `rng(seed, 'twister')` and draws indices with `randi`; MATLAB's 'twister'
# generator is this MT19937 seeded by init_genrand, `rand` is genrand_res53
# and `randi(imax)` is `floor(rand*imax) + 1` (verified against MATLAB
# R2025a).  Julia's own MersenneTwister is a different generator (dSFMT), so
# this is needed to sample the same initial indices as MATLAB.

mutable struct _C3MT19937
    mt::Vector{UInt32}
    mti::Int
end

function _C3MT19937(seed::Integer)
    mt = Vector{UInt32}(undef, 624)
    mt[1] = UInt32(seed & 0xffffffff)
    for i in 2:624
        prev = mt[i-1]
        mt[i] = UInt32(1812433253) * (prev ⊻ (prev >> 30)) + UInt32(i - 1)
    end
    return _C3MT19937(mt, 625)
end

function _c3mt_int32!(g::_C3MT19937)
    mt = g.mt
    if g.mti > 624
        upper = 0x80000000
        lower = 0x7fffffff
        mag01(y) = (y & 0x00000001) == 0 ? UInt32(0) : 0x9908b0df
        for kk in 1:227
            y = (mt[kk] & upper) | (mt[kk+1] & lower)
            mt[kk] = mt[kk+397] ⊻ (y >> 1) ⊻ mag01(y)
        end
        for kk in 228:623
            y = (mt[kk] & upper) | (mt[kk+1] & lower)
            mt[kk] = mt[kk-227] ⊻ (y >> 1) ⊻ mag01(y)
        end
        y = (mt[624] & upper) | (mt[1] & lower)
        mt[624] = mt[397] ⊻ (y >> 1) ⊻ mag01(y)
        g.mti = 1
    end
    y = mt[g.mti]
    g.mti += 1
    y ⊻= (y >> 11)
    y ⊻= (y << 7) & 0x9d2c5680
    y ⊻= (y << 15) & 0xefc60000
    y ⊻= (y >> 18)
    return y
end

# Uniform double in [0, 1) with 53-bit resolution (genrand_res53).
function _c3mt_rand!(g::_C3MT19937)
    a = Float64(_c3mt_int32!(g) >> 5)
    b = Float64(_c3mt_int32!(g) >> 6)
    return (a * 67108864.0 + b) * (1.0 / 9007199254740992.0)
end

# MATLAB `randi(imax)` for the 'twister' generator.
_c3mt_randi!(g::_C3MT19937, imax::Integer) = floor(Int, _c3mt_rand!(g) * imax) + 1
