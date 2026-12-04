# MATLAB's `rng(seed); rand(...)` (default 'twister' generator) for the
# chebop2 tests whose checks depend on MATLAB's random matrices
# (test_BartelsStewart: about 40% of random 10 x 10 draws exceed the
# tolerance in MATLAB itself).  MATLAB's twister is the Mersenne Twister
# MT19937 of Matsumoto & Nishimura (ACM TOMACS 8, 1998), seeded with
# init_genrand(seed == 0 ? 5489 : seed), with doubles of 53-bit resolution
# made from two 32-bit outputs (genrand_res53).  Implemented here from the
# published algorithm.
if !@isdefined(CHEBOP2_MATLAB_RAND)
const CHEBOP2_MATLAB_RAND = true

mutable struct _Chebop2MT
    mt::Vector{UInt32}
    mti::Int
end

function _chebop2_mt_seed(seed::Integer)
    s = UInt32(seed == 0 ? 5489 : seed)
    mt = zeros(UInt32, 624)
    mt[1] = s
    for i in 2:624
        mt[i] = UInt32(1812433253) * (mt[i-1] ⊻ (mt[i-1] >> 30)) + UInt32(i - 1)
    end
    return _Chebop2MT(mt, 625)
end

function _chebop2_mt_next(r::_Chebop2MT)
    if r.mti > 624
        mt = r.mt
        for kk in 1:624
            y = (mt[kk] & 0x80000000) | (mt[mod1(kk + 1, 624)] & 0x7fffffff)
            mt[kk] = mt[mod1(kk + 397, 624)] ⊻ (y >> 1) ⊻ ((y & 0x00000001) != 0 ? 0x9908b0df : 0x00000000)
        end
        r.mti = 1
    end
    y = r.mt[r.mti]
    r.mti += 1
    y ⊻= y >> 11
    y ⊻= (y << 7) & 0x9d2c5680
    y ⊻= (y << 15) & 0xefc60000
    y ⊻= y >> 18
    return y
end

function _chebop2_mt_rand(r::_Chebop2MT)
    a = _chebop2_mt_next(r) >> 5
    b = _chebop2_mt_next(r) >> 6
    return (Float64(a) * 67108864.0 + Float64(b)) / 9007199254740992.0
end

# MATLAB rand(m, n) (column-major filling).
function matlab_rand(r::_Chebop2MT, m::Integer, n::Integer = m)
    A = zeros(m, n)
    for k in eachindex(A)
        A[k] = _chebop2_mt_rand(r)
    end
    return A
end

end
