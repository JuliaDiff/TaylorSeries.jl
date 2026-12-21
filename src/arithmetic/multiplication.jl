# This file is part of the TaylorSeries.jl Julia package, MIT license
#
# Luis Benet & David P. Sanders
# UNAM
#
# MIT Expat license
#

## Multiplication ##
for T in (:Taylor1, :TaylorN)
    @eval begin
        function *(a::T, b::$T{S}) where {T<:NumberNotSeries, S<:NumberNotSeries}
            v = $T( a * b.coeffs[1], order(b))
            @inbounds for k in eachindex(v)
                mul!(v, b, a, k)
            end
            return v
        end
        *(b::$T{S}, a::T) where {T<:NumberNotSeries, S<:NumberNotSeries} = a * b
        function *(a::T, b::$T{T}) where {T<:NumberNotSeries}
            v = $T( a * b.coeffs[1], order(b))
            @inbounds for k in eachindex(v)
                mul!(v, b, a, k)
            end
            return v
        end
        *(b::$T{T}, a::T) where {T<:NumberNotSeries} = a * b
    end
end

*(a::T, b::HomogeneousPolynomial{S}) where {T<:NumberNotSeries,
    S<:NumberNotSeries} = HomogeneousPolynomial(b.space, a .* b.coeffs, order(b))
*(b::HomogeneousPolynomial{S}, a::T) where {T<:NumberNotSeries,
    S<:NumberNotSeries} = a * b
*(a::T, b::HomogeneousPolynomial{T}) where {T<:NumberNotSeries} =
    HomogeneousPolynomial(b.space, a .* b.coeffs, order(b))
*(b::HomogeneousPolynomial{T}, a::T) where {T<:NumberNotSeries} = a * b

for T in (:HomogeneousPolynomial, :TaylorN)
    @eval begin
        *(a::T, b::$T{Taylor1{S}}) where {T<:NumberNotSeries,
            S<:NumberNotSeries} = $T(space(b), a .* b.coeffs, order(b))
        *(b::$T{Taylor1{S}}, a::T) where {T<:NumberNotSeries,
            S<:NumberNotSeries} = a * b
        *(a::T, b::Taylor1{$T{S}}) where {T<:NumberNotSeries,
            S<:NumberNotSeries} = _taylor1_owned(a .* b.coeffs)
        *(b::Taylor1{$T{S}}, a::T) where
            {T<:NumberNotSeries, S<:NumberNotSeries} = a * b
        *(a::Taylor1{T}, b::$T{Taylor1{S}}) where
            {T<:NumberNotSeries, S<:NumberNotSeries} =
                $T(space(b), a .* b.coeffs, order(b))
        *(b::$T{Taylor1{R}}, a::Taylor1{T}) where
            {T<:NumberNotSeries, R<:NumberNotSeries} = a * b
        *(a::$T{T}, b::Taylor1{$T{S}}) where {T<:NumberNotSeries,
            S<:NumberNotSeries} = _taylor1_owned(a .* b.coeffs)
        *(b::Taylor1{$T{S}}, a::$T{T}) where {T<:NumberNotSeries,
            S<:NumberNotSeries} = a * b
    end
end

function *(a::Taylor1{T}, b::Taylor1{T}) where {T<:Number}
    if order(a) != order(b)
        a, b = fixorder(a, b)
    end
    c = zero(a)
    for ord in eachindex(c)
        _muladd_unchecked!(c, a, b, ord) # updates c[ord]
    end
    return c
end

function *(a::TaylorN{T}, b::TaylorN{T}) where {T<:NumberNotSeriesN}
    a, b = _unify_space(a, b)
    if order(a) != order(b)
        a, b = fixorder(a, b)
    end
    c = zero(a)
    for ord in eachindex(c)
        _muladd_unchecked!(c, a, b, ord) # updates c[ord]
    end
    return c
end

function *(a::T, b::Taylor1{Taylor1{T}}) where {T<:NumberNotSeriesN}
    v = Taylor1( a * b.coeffs[1], order(b))
    @inbounds for k in eachindex(v)
        mul!(v, b, a, k)
    end
    return v
end
*(b::Taylor1{Taylor1{T}}, a::T) where {T<:NumberNotSeriesN} = a * b

function *(a::Taylor1{T}, b::Taylor1{Taylor1{T}}) where {T<:NumberNotSeriesN}
    v = Taylor1( a * b.coeffs[1], order(b))
    @inbounds for k in eachindex(v)
        mul!(v, b, a, k)
    end
    return v
end
*(b::Taylor1{Taylor1{T}}, a::Taylor1{T}) where {T<:NumberNotSeriesN} = a * b


*(a::HomogeneousPolynomial{T}, b::HomogeneousPolynomial{S}) where
    {T<:NumberNotSeriesN,S<:NumberNotSeriesN} = *(promote(a,b)...)

function *(a::HomogeneousPolynomial{T}, b::HomogeneousPolynomial{T}) where
        {T<:NumberNotSeriesN}
    a, b = _unify_space(a, b)
    oorder = TS.order(a) + TS.order(b)
    # NOTE: the following returns order TS.order(a), but could be TS.order(), or zero
    oorder > TS.order(a.space) &&
        return HomogeneousPolynomial(a.space, zero(a.coeffs[1]), TS.order(a))
    res = HomogeneousPolynomial(a.space, zero(a.coeffs[1]), oorder)
    mul!(res, a, b)
    return res
end

function *(a::Taylor1{TaylorN{T}}, b::Taylor1{TaylorN{S}}) where
        {T<:NumberNotSeries, S<:NumberNotSeries}
    R = promote_type(T,S)
    return *(convert(Taylor1{TaylorN{R}}, a), convert(Taylor1{TaylorN{R}}, b))
end

function *(a::Taylor1{TaylorN{T}}, b::Taylor1{TaylorN{T}}) where {T<:NumberNotSeries}
    a, b = _unify_space(a, b)
    if (order(a) != order(b)) || any(order.(a.coeffs) .!= order.(b.coeffs))
        a, b = fixorder(a, b)
    end
    res = zero(a)
    for ordT in eachindex(a)
        _mul_unchecked!(res, a, b, ordT)
    end
    return res
end


# Need the following for products with interval coeffs
function mul_midrad end
function mul_midrad! end
function midrad_poly end
function midrad_usable end
function midrad_acc end
function midrad_reset! end
function mul_midrad_acc! end
function midrad_finalize! end
function midrad_range end

# Internal multiplication functions
function mul!(c::Taylor1{T}, a::Taylor1{T}, b::Taylor1{T}, k::Int) where
        {T<:NumberNotSeries}
    c_coeffs = c.coeffs
    a_coeffs = a.coeffs
    b_coeffs = b.coeffs
    kk = k+1
    @inbounds acc = zero(c_coeffs[kk])
    @inbounds for i = 1:kk
        acc += a_coeffs[i] * b_coeffs[kk-i+1]
    end
    @inbounds c_coeffs[kk] = acc
    return nothing
end
# Mixed products: `a` is a Taylor1 with scalar coefficients of another type
function mul!(c::Taylor1{T}, a::Taylor1{S}, b::Taylor1{T}, k::Int) where
        {T<:NumberNotSeries, S<:NumberNotSeries}
    c_coeffs = c.coeffs
    a_coeffs = a.coeffs
    b_coeffs = b.coeffs
    kk = k+1
    @inbounds acc = zero(c_coeffs[kk])
    @inbounds for i = 1:kk
        acc += a_coeffs[i] * b_coeffs[kk-i+1]
    end
    @inbounds c_coeffs[kk] = acc
    return nothing
end
mul!(c::Taylor1{T}, a::Taylor1{T}, b::Taylor1{S}, k::Int) where
    {T<:NumberNotSeries, S<:NumberNotSeries} = mul!(c, b, a, k)
@inline function mul!(v::Taylor1{T}, a::Taylor1{S}, b::NumberNotSeries, k::Int) where
        {T<:NumberNotSeries, S<:NumberNotSeries}
    @inbounds v.coeffs[k+1] = a.coeffs[k+1] * b
    return nothing
end
@inline mul!(v::Taylor1{T}, a::NumberNotSeries, b::Taylor1{S}, k::Int) where
        {T<:NumberNotSeries, S<:NumberNotSeries} = mul!(v, b, a, k)

function mul!(v::Taylor1{T}, a::Taylor1{S}, b::NumberNotSeries) where
        {T<:NumberNotSeries, S<:NumberNotSeries}
    v_coeffs = v.coeffs
    a_coeffs = a.coeffs
    @inbounds for i in eachindex(v_coeffs)
        v_coeffs[i] = a_coeffs[i] * b
    end
    return nothing
end
mul!(v::Taylor1{T}, a::NumberNotSeries, b::Taylor1{S}) where
        {T<:NumberNotSeries, S<:NumberNotSeries} = mul!(v, b, a)
#
function muladd!(c::Taylor1{T}, a::Taylor1{T}, b::Taylor1{T}, k::Int) where
        {T<:NumberNotSeries}
    @inbounds acc = c.coeffs[k+1]
    mul!(c, a, b, k)
    c.coeffs[k+1] += acc
    return nothing
end

function muladd!(c::Taylor1{T}, a::Taylor1{T}, b::Taylor1{T}) where
        {T<:NumberNotSeries}
    for k in eachindex(c)
        muladd!(c, a, b, k)
    end
    return nothing
end

function _muladd_unchecked!(c::Taylor1{T}, a::Taylor1{T},
        b::Taylor1{T}, k::Int) where {T<:Number}
    mul!(c, a, b, k)
    return nothing
end

# Implements c[k] = scalar \sum_i a[i] b[k-i]
function mul_scalar!(c::Taylor1{T}, scalar::NumberNotSeries, a::Taylor1{T},
        b::Taylor1{T}, k::Int) where {T<:NumberNotSeries}
    mul!(c, a, b, k)
    @inbounds c.coeffs[k+1] *= scalar
    return nothing
end

function mul_scalar!(c::Taylor1{T}, scalar::NumberNotSeries, a::Taylor1{T},
        b::Taylor1{T}) where {T<:NumberNotSeries}
    for k in eachindex(c)
        mul_scalar!(c, scalar, a, b, k)
    end
    return nothing
end

# NOTE: For TaylorN, `mul!` (`muladd!`) *accumulates* the result of a * b in c[k]
mul!(c::TaylorN{T}, a::TaylorN{T}, b::TaylorN{T}, k::Int) where
        {T<:Number} = muladd!(c, a, b, k)
function mul!(v::TaylorN, a::TaylorN, b::NumberNotSeries, k::Int)
    _check_same_space(v, a)
    v_hps = v.coeffs[k+1].coeffs
    a_hps = a.coeffs[k+1].coeffs
    @inbounds for i in eachindex(v_hps)
        v_hps[i] = a_hps[i] * b
    end
    return nothing
end
mul!(v::TaylorN{T}, a::NumberNotSeries, b::TaylorN{T}, k::Int) where
    {T<:Number} = mul!(v, b, a, k)
#
function muladd!(c::TaylorN{T}, a::TaylorN{T}, b::TaylorN{T},
        k::Int) where {T<:Number}
    _check_same_space(c, a, b)
    _muladd_unchecked!(c, a, b, k)
    return nothing
end
function muladd!(v::TaylorN, a::TaylorN, b::NumberNotSeries, k::Int)
    _check_same_space(v, a)
    v_hps = v.coeffs[k+1].coeffs
    a_hps = a.coeffs[k+1].coeffs
    @inbounds for i in eachindex(v_hps)
        v_hps[i] += a_hps[i] * b
    end
    return nothing
end
muladd!(v::TaylorN, a::NumberNotSeries, b::TaylorN, k::Int) = muladd!(v, b, a, k)
function mul_scalar!(c::TaylorN{T}, scalar::NumberNotSeries, a::TaylorN{T},
        b::TaylorN{T}, k::Int) where {T<:Number}
    _check_same_space(c, a, b)
    _mul_scalar_unchecked!(c, scalar, a, b, k)
    return nothing
end


# Nested Taylor1s
function mul!(c::Taylor1{Taylor1{T}}, a::Taylor1{Taylor1{T}}, b::Taylor1{Taylor1{T}},
        k::Int) where {T<:NumberNotSeries}
    c_coeffs = c.coeffs
    a_coeffs = a.coeffs
    b_coeffs = b.coeffs
    kk = k+1
    @inbounds c_k = c_coeffs[kk]
    zero!(c_k)
    @inbounds for i = 1:kk
        muladd!(c_k, a_coeffs[i], b_coeffs[kk-i+1])
    end
    return nothing
end

function mul!(c::Taylor1{Taylor1{T}}, a::Taylor1{Taylor1{T}}, b::Taylor1{Taylor1{T}},
        k::Int) where {T<:NumberNotSeriesN}
    c_coeffs = c.coeffs
    a_coeffs = a.coeffs
    b_coeffs = b.coeffs
    kk = k+1
    @inbounds for j in eachindex(c_coeffs[kk])
        zero!(c_coeffs[kk], j)
        for i = 0:k
            muladd!(c_coeffs[kk], a_coeffs[i+1], b_coeffs[kk-i], j)
        end
    end
    return nothing
end

mul!(v::Taylor1{Taylor1{T}}, a::Taylor1{T}, b::Taylor1{Taylor1{T}}, k::Int) where
        {T<:NumberNotSeriesN} = mul!(v, b, a, k)
function mul!(v::Taylor1{Taylor1{T}}, a::Taylor1{Taylor1{T}}, b::Taylor1{T}, k::Int) where
        {T<:NumberNotSeries}
    @inbounds v_k = v.coeffs[k+1]
    @inbounds a_k = a.coeffs[k+1]
    if v_k === a_k
        mul!(v_k, b)
    else
        mul!(v_k, a_k, b)
    end
    return nothing
end

function mul!(v::Taylor1{Taylor1{T}}, a::Taylor1{Taylor1{T}}, b::Taylor1{T}, k::Int) where
        {T<:NumberNotSeriesN}
    @inbounds for i in eachindex(v[k])
        mul!(v[k], a[k], b, i)
    end
    return nothing
end

mul!(v::Taylor1{Taylor1{T}}, a::NumberNotSeries, b::Taylor1{Taylor1{T}}, k::Int) where
        {T<:NumberNotSeriesN} = mul!(v, b, a, k)
function mul!(v::Taylor1{Taylor1{T}}, a::Taylor1{Taylor1{T}}, b::NumberNotSeries,
        k::Int) where {T<:NumberNotSeries}
    @inbounds mul!(v.coeffs[k+1], a.coeffs[k+1], b)
    return nothing
end

function mul!(v::Taylor1{Taylor1{T}}, a::Taylor1{Taylor1{T}}, b::NumberNotSeries,
        k::Int) where {T<:NumberNotSeriesN}
    @inbounds for i in eachindex(v[k])
        mul!(v[k], a[k], b, i)
    end
    return nothing
end

function muladd!(c::Taylor1{Taylor1{T}}, a::Taylor1{Taylor1{T}},
        b::Taylor1{Taylor1{T}}, k::Int) where {T<:NumberNotSeries}
    c_coeffs = c.coeffs
    a_coeffs = a.coeffs
    b_coeffs = b.coeffs
    kk = k+1
    @inbounds for i = 1:kk
        muladd!(c_coeffs[kk], a_coeffs[i], b_coeffs[kk-i+1])
    end
    return nothing
end

function muladd!(c::Taylor1{Taylor1{T}}, a::Taylor1{Taylor1{T}},
        b::Taylor1{Taylor1{T}}, k::Int) where {T<:NumberNotSeriesN}
    c_coeffs = c.coeffs
    a_coeffs = a.coeffs
    b_coeffs = b.coeffs
    kk = k+1
    @inbounds for j in eachindex(c_coeffs[kk])
        for i = 0:k
            muladd!(c_coeffs[kk], a_coeffs[i+1], b_coeffs[kk-i], j)
        end
    end
    return nothing
end

# muladd!(v::Taylor1{Taylor1{T}}, a::Taylor1{T}, b::Taylor1{Taylor1{T}}, k::Int) where
#         {T<:NumberNotSeriesN} = muladd!(v, b, a, k)
# function muladd!(v::Taylor1{Taylor1{T}}, a::Taylor1{Taylor1{T}}, b::Taylor1{T}, k::Int) where
#         {T<:NumberNotSeriesN}
#     @inbounds for i in eachindex(v[k])
#         muladd!(v[k], a[k], b, i)
#     end
#     return nothing
# end
# function muladd!(v::Taylor1{Taylor1{T}}, a::Taylor1{Taylor1{T}}, b::T, k::Int) where
#         {T<:NumberNotSeriesN}
#     @inbounds for i in eachindex(v[k])
#         muladd!(v[k], a[k], b, i)
#     end
#     return nothing
# end
# muladd!(v::Taylor1{Taylor1{T}}, a::T, b::Taylor1{Taylor1{T}}, k::Int) where
#     {T<:NumberNotSeriesN} = muladd!(v, b, a, k)
function mul_scalar!(c::Taylor1{Taylor1{T}}, scalar::NumberNotSeries,
        a::Taylor1{Taylor1{T}}, b::Taylor1{Taylor1{T}}, k::Int) where
        {T<:NumberNotSeries}
    c_coeffs = c.coeffs
    a_coeffs = a.coeffs
    b_coeffs = b.coeffs
    kk = k+1
    @inbounds c_k = c_coeffs[kk]
    zero!(c_k)
    @inbounds for i = 1:kk
        muladd!(c_k, a_coeffs[i], b_coeffs[kk-i+1])
    end
    c_k_coeffs = c_k.coeffs
    @inbounds for i in eachindex(c_k_coeffs)
        c_k_coeffs[i] *= scalar
    end
    return nothing
end

function mul_scalar!(c::Taylor1{Taylor1{T}}, scalar::NumberNotSeries,
        a::Taylor1{Taylor1{T}}, b::Taylor1{Taylor1{T}}, k::Int) where {T<:Number}
    mul!(c, a, b, k)
    # c[k] <- scalar * c[k]
    c_coeffs = c.coeffs
    kk = k+1
    for ord in eachindex(c[kk])
        mul!(c_coeffs[kk], c_coeffs[kk], scalar, ord)
    end
    return nothing
end

function mul_scalar!(c::Taylor1{Taylor1{T}}, scalar::NumberNotSeries,
        a::Taylor1{Taylor1{T}}, b::Taylor1{Taylor1{T}}) where
        {T<:NumberNotSeries}
    for k in eachindex(c)
        mul_scalar!(c, a, b, k)
    end
    return nothing
end


# in-place product: `a` <- `a*b`
# this method computes the product `a*b` and saves it back into `a`
# assumes `a` and `b` are of same order
function mul!(a::TaylorN{T}, b::TaylorN{T}) where {T<:Number}
    @inbounds for k in reverse(eachindex(a))
        mul!(a, a, b.coeffs[1].coeffs[1], k)
        for l in 1:k
            mul!(a.coeffs[k+1], a.coeffs[k-l+1], b.coeffs[l+1])
        end
    end
    return nothing
end
function mul!(a::Taylor1{T}, b::Taylor1{T}) where {T<:NumberNotSeries}
    @inbounds for k in reverse(eachindex(a))
        # a[k] <- a[k]*b[0]
        mul!(a, a, b.coeffs[1], k)
        for l in 1:k
            # a[k] <- a[k] + a[k-l] * b[l]
            a.coeffs[k+1] += a.coeffs[k-l+1] * b.coeffs[l+1]
        end
    end
    return nothing
end
function mul!(a::Taylor1{TaylorN{T}}, b::Taylor1{TaylorN{T}}) where
        {T<:NumberNotSeries}
    _check_same_space(a, b)
    @inbounds for k in reverse(eachindex(a))
        mul!(a, a, b[0], k)
        for l in 1:k
            # a[k] += a[k-l] * b[l]
            for m in eachindex(a[k])
                mul!(a.coeffs[k+1], a.coeffs[k-l+1], b.coeffs[l+1], m)
            end
        end
    end
    return nothing
end
function mul!(a::Taylor1{Taylor1{T}}, b::Taylor1{Taylor1{T}}) where
        {T<:NumberNotSeries}
    a_coeffs = a.coeffs
    b_coeffs = b.coeffs
    @inbounds for kk in reverse(eachindex(a_coeffs))
        a_k = a_coeffs[kk]
        mul!(a_k, b_coeffs[1])
        for l = 2:kk
            muladd!(a_k, a_coeffs[kk-l+1], b_coeffs[l])
        end
    end
    return nothing
end

function mul!(a::Taylor1{Taylor1{T}}, b::Taylor1{Taylor1{T}}) where
        {T<:NumberNotSeriesN}
    @inbounds for k in reverse(eachindex(a))
        # a[k] <- a[k]*b[0]
        mul!(a, a, b.coeffs[1], k)
        for l in 1:k
            # a[k] <- a[k] + a[k-l] * b[l]
            for m in eachindex(a.coeffs[k+1])
                muladd!(a.coeffs[k+1], a.coeffs[k-l+1], b.coeffs[l+1], m)
            end
        end
    end
    return nothing
end

function _mul_unchecked!(res::Taylor1{TaylorN{T}}, a::Taylor1{TaylorN{T}},
        b::Taylor1{TaylorN{T}}, ordT::Int) where {T<:NumberNotSeries}
    zero!(res, ordT)
    for k in 0:ordT
        @inbounds for ordQ in eachindex(a.coeffs[ordT+1])
            _muladd_unchecked!(res.coeffs[ordT+1], a.coeffs[k+1], b.coeffs[ordT-k+1], ordQ)
        end
    end
    return nothing
end

function mul!(res::Taylor1{TaylorN{T}}, a::Taylor1{TaylorN{T}},
        b::Taylor1{TaylorN{T}}, ordT::Int) where {T<:NumberNotSeries}
    sp = space(res.coeffs[ordT+1])
    _check_coeffs_space(sp, a, 0:ordT)
    _check_coeffs_space(sp, b, 0:ordT)
    _mul_unchecked!(res, a, b, ordT)
    return nothing
end

function mul!(res::Taylor1{TaylorN{T}}, a::NumberNotSeries,
        b::Taylor1{TaylorN{T}}, k::Int) where {T<:NumberNotSeries}
    res_k = res.coeffs[k+1]
    b_k = b.coeffs[k+1]
    _check_same_space(res_k, b_k)
    res_hps = res_k.coeffs
    b_hps = b_k.coeffs
    @inbounds for l in eachindex(res_hps)
        res_hp = res_hps[l].coeffs
        b_hp = b_hps[l].coeffs
        for m in eachindex(res_hp)
            res_hp[m] = a*b_hp[m]
        end
    end
    return nothing
end
mul!(res::Taylor1{TaylorN{T}}, a::Taylor1{TaylorN{T}}, b::NumberNotSeries,
    k::Int) where {T<:NumberNotSeries} = mul!(res, b, a, k)

# Mixed products: `a` is a Taylor1 with scalar coefficients
function mul!(res::Taylor1{TaylorN{T}}, a::Taylor1{S},
        b::Taylor1{TaylorN{T}}, ordT::Int) where {T<:NumberNotSeries, S<:NumberNotSeries}
    res_k = res.coeffs[ordT+1]
    _check_coeffs_space(space(res_k), b, 0:ordT)
    zero!(res_k)
    res_hps = res_k.coeffs
    @inbounds for k in 0:ordT
        a_k = a.coeffs[k+1]
        b_hps = b.coeffs[ordT-k+1].coeffs
        for l in eachindex(res_hps)
            res_hp = res_hps[l].coeffs
            b_hp = b_hps[l].coeffs
            for m in eachindex(res_hp)
                res_hp[m] += a_k * b_hp[m]
            end
        end
    end
    return nothing
end
mul!(res::Taylor1{TaylorN{T}}, a::Taylor1{TaylorN{T}}, b::Taylor1{S},
    ordT::Int) where {T<:NumberNotSeries, S<:NumberNotSeries} = mul!(res, b, a, ordT)


# in-place product (assumes equal order)
function mul!(c::Taylor1{T}, a::Taylor1{T}, b::Taylor1{T}) where
        {T<:NumberNotSeries}
    c_coeffs = c.coeffs
    a_coeffs = a.coeffs
    b_coeffs = b.coeffs
    @inbounds for kk in eachindex(c_coeffs)
        acc = zero(c_coeffs[kk])
        for i = 1:kk
            acc += a_coeffs[i] * b_coeffs[kk-i+1]
        end
        c_coeffs[kk] = acc
    end
    return nothing
end

# Fallback for nested coefficient types; scalar Taylor1 has a coefficient-vector
# specialization above.
function mul!(c::Taylor1{T}, a::Taylor1{T}, b::Taylor1{T}) where {T<:Number}
    for k in eachindex(c)
        mul!(c, a, b, k)
    end
end

function mul!(c::Taylor1{Taylor1{T}}, a::Taylor1{Taylor1{T}},
        b::Taylor1{Taylor1{T}}) where {T<:NumberNotSeries}
    c_coeffs = c.coeffs
    a_coeffs = a.coeffs
    b_coeffs = b.coeffs
    @inbounds for kk in eachindex(c_coeffs)
        c_k = c_coeffs[kk]
        zero!(c_k)
        for i = 1:kk
            muladd!(c_k, a_coeffs[i], b_coeffs[kk-i+1])
        end
    end
    return nothing
end

function mul!(c::Taylor1{TaylorN{T}}, a::Taylor1{TaylorN{T}},
        b::Taylor1{TaylorN{T}}) where {T<:NumberNotSeries}
    _check_same_space(c, a, b)
    for k in eachindex(c)
        _mul_unchecked!(c, a, b, k)
    end
    return nothing
end

function mul!(c::TaylorN{T}, a::TaylorN{T}, b::TaylorN{T}) where {T<:NumberNotSeriesN}
    _check_same_space(c, a, b)
    for k in eachindex(c)
        _muladd_unchecked!(c, a, b, k)
    end
end

# function muladd!(c::Taylor1{T}, a::Taylor1{T}, b::Taylor1{T}) where {T<:Number}
#     for k in eachindex(c)
#         muladd!(c, a, b, k)
#     end
# end
#
# function mul_scalar!(c::Taylor1{T}, scalar::NumberNotSeries, a::Taylor1{T},
#         b::Taylor1{T}) where {T<:Number}
#     for k in eachindex(c)
#         mul_scalar!(c, scalar, a, b, k)
#     end
# end

function mul_scalar!(c::TaylorN{T}, scalar::NumberNotSeries, a::TaylorN{T},
        b::TaylorN{T}) where {T<:NumberNotSeriesN}
    _check_same_space(c, a, b)
    for k in eachindex(c)
        _mul_scalar_unchecked!(c, scalar, a, b, k)
    end
end


@doc doc"""
    mul!(c, a, b, k::Int) --> nothing

Update the `k`-th expansion coefficient `c[k]` of `c = a * b`,
where all `c`, `a`, and `b` are either `Taylor1` or `TaylorN`.
Note that for `TaylorN` the result of `a * b` is accumulated in `c[k]`.

The coefficients are given by

```math
c_k = \sum_{j=0}^k a_j b_{k-j}.
```

""" mul!


@inline function _check_homogeneous_product_order(c::HomogeneousPolynomial,
        a::HomogeneousPolynomial, b::HomogeneousPolynomial)
    order(c) == order(a) + order(b) ||
        throw(DimensionMismatch("result homogeneous degree must equal the sum of input degrees"))
    return nothing
end

# `_prescale(pre, x)`: the coefficient `x` of a factor, multiplied on the fly
# by `pre`, or `x` itself if `pre === nothing`. Allows using `pre * a` without storing it.
@inline _prescale(::Nothing, x) = x
@inline _prescale(pre, x) = pre * x

@inline function _muladd_scalar_unchecked!(c::HomogeneousPolynomial, scalar,
        a::HomogeneousPolynomial, pre::Union{Nothing,NumberNotSeries} = nothing)
    _isthinzero(scalar) && return nothing
    c_coeffs = c.coeffs
    a_coeffs = a.coeffs
    @inbounds for i in eachindex(c_coeffs)
        ai = _prescale(pre, a_coeffs[i])
        _isthinzero(ai) && continue
        c_coeffs[i] += scalar * ai
    end
    return nothing
end

@inline function _mul_unchecked!(c::HomogeneousPolynomial, a::HomogeneousPolynomial,
        b::HomogeneousPolynomial)
    (_isthinzero(b) || _isthinzero(a)) && return nothing
    degree_a = order(a)
    degree_b = order(b)
    degree_a == 0 && return _muladd_scalar_unchecked!(c, a.coeffs[1], b)
    degree_b == 0 && return _muladd_scalar_unchecked!(c, b.coeffs[1], a)

    sp = c.space
    order_a = degree_a+1
    order_b = degree_b+1
    @inbounds num_coeffs_a = sp.size_table[order_a]
    @inbounds num_coeffs_b = sp.size_table[order_b]
    input_positions = _product_table(sp, degree_a, degree_b).input_positions
    pair = 1
    c_coeffs = c.coeffs
    a_coeffs = a.coeffs
    b_coeffs = b.coeffs
    @inbounds for na in 1:num_coeffs_a
        ca = a_coeffs[na]
        if _isthinzero(ca)
            pair += num_coeffs_b
            continue
        end
        @inbounds for nb in 1:num_coeffs_b
            cb = b_coeffs[nb]
            if !_isthinzero(cb)
                pos = input_positions[pair]
                c_coeffs[pos] += ca * cb
            end
            pair += 1
        end
    end
    return nothing
end

# With `pre_a` (`pre_b`) not `nothing`, the factor `a` (`b`) is used as `pre_a * a`
# (`pre_b * b`), coefficient by coefficient, computed on the fly (see `_prescale`); the scaling
# factor must not change which coefficients are zero (e.g. a positive integer)
@inline function _mul_output_major_unchecked!(c::HomogeneousPolynomial,
        a::HomogeneousPolynomial, b::HomogeneousPolynomial,
        pre_a::Union{Nothing,NumberNotSeries} = nothing,
        pre_b::Union{Nothing,NumberNotSeries} = nothing)
    (_isthinzero(b) || _isthinzero(a)) && return nothing
    degree_a = order(a)
    degree_b = order(b)
    degree_a == 0 &&
        return _muladd_scalar_unchecked!(c, _prescale(pre_a, a.coeffs[1]), b, pre_b)
    degree_b == 0 &&
        return _muladd_scalar_unchecked!(c, _prescale(pre_b, b.coeffs[1]), a, pre_a)

    table = _init_output_major_product_table!(c.space, degree_a, degree_b)
    offsets = table.output_offsets
    output_pairs = table.output_pairs
    right_bits = UInt32(table.right_bits) & 0x1f
    right_mask = (one(UInt32) << right_bits) - one(UInt32)
    c_coeffs = c.coeffs
    a_coeffs = a.coeffs
    b_coeffs = b.coeffs
    @inbounds for pos in 1:length(offsets)-1
        acc = c_coeffs[pos]
        for csr_pos in offsets[pos]:(offsets[pos+1]-1)
            packed = output_pairs[csr_pos]
            na = Int(packed >> right_bits)
            nb = Int(packed & right_mask)
            acc += _prescale(pre_a, a_coeffs[na]) * _prescale(pre_b, b_coeffs[nb])
        end
        c_coeffs[pos] = acc
    end
    return nothing
end

@inline function _mul_scalar_unchecked!(c::HomogeneousPolynomial,
        scalar::NumberNotSeries, a::HomogeneousPolynomial,
        b::HomogeneousPolynomial, pre::Union{Nothing,NumberNotSeries} = nothing)
    (_isthinzero(scalar) || _isthinzero(b) || _isthinzero(a)) && return nothing
    degree_a = order(a)
    degree_b = order(b)
    degree_a == 0 &&
        return _muladd_scalar_unchecked!(c, scalar * _prescale(pre, a.coeffs[1]), b)
    degree_b == 0 && return _muladd_scalar_unchecked!(c, scalar * b.coeffs[1], a, pre)

    sp = c.space
    order_a = degree_a+1
    order_b = degree_b+1
    @inbounds num_coeffs_a = sp.size_table[order_a]
    @inbounds num_coeffs_b = sp.size_table[order_b]
    input_positions = _product_table(sp, degree_a, degree_b).input_positions
    pair = 1
    c_coeffs = c.coeffs
    a_coeffs = a.coeffs
    b_coeffs = b.coeffs
    @inbounds for na in 1:num_coeffs_a
        ca = _prescale(pre, a_coeffs[na])
        if _isthinzero(ca)
            pair += num_coeffs_b
            continue
        end
        sca = scalar * ca
        @inbounds for nb in 1:num_coeffs_b
            cb = b_coeffs[nb]
            if !_isthinzero(cb)
                pos = input_positions[pair]
                c_coeffs[pos] += sca * cb
            end
            pair += 1
        end
    end
    return nothing
end

@inline function _muladd_unchecked!(c::TaylorN{T}, a::TaylorN{T},
        b::TaylorN{T}, k::Int, pre_a::Union{Nothing,NumberNotSeries} = nothing,
        pre_b::Union{Nothing,NumberNotSeries} = nothing) where {T<:Number}
    kk = k + 1
    @inbounds for i = 0:k
        _mul_output_major_unchecked!(c.coeffs[kk], a.coeffs[i+1], b.coeffs[kk-i],
            pre_a, pre_b)
    end
    return nothing
end

@inline function _mul_scalar_unchecked!(c::TaylorN{T}, scalar::NumberNotSeries,
        a::TaylorN{T}, b::TaylorN{T}, k::Int) where {T<:Number}
    kk = k + 1
    @inbounds for i = 0:k
        _mul_scalar_unchecked!(c.coeffs[kk], scalar, a.coeffs[i+1], b.coeffs[kk-i])
    end
    return nothing
end


# Two products with a common factor, equivalent to
#     _mul_scalar_unchecked!(c1, scalar, pa, b1)
#     _mul_scalar_unchecked!(c2, scalar, pa, b2)
# where `pa = a` if `pre === nothing`, and otherwise the polynomial with
# coefficients `pre * a[i]`; see _prescale.
@inline function _mul_scalar2_unchecked!(c1::HomogeneousPolynomial,
        c2::HomogeneousPolynomial, scalar::NumberNotSeries, a::HomogeneousPolynomial,
        b1::HomogeneousPolynomial, b2::HomogeneousPolynomial,
        pre::Union{Nothing,NumberNotSeries} = nothing)
    (_isthinzero(scalar) || _isthinzero(a)) && return nothing
    # Skip corresponding product if b1 or b2 is zero
    do1 = !_isthinzero(b1)
    do2 = !_isthinzero(b2)
    if do1 && do2
        _mul_scalar2_kernel!(c1, c2, scalar, a, b1, b2, pre, Val(true), Val(true))
    elseif do1
        _mul_scalar2_kernel!(c1, c2, scalar, a, b1, b2, pre, Val(true), Val(false))
    elseif do2
        _mul_scalar2_kernel!(c1, c2, scalar, a, b1, b2, pre, Val(false), Val(true))
    end
    return nothing
end

@inline function _mul_scalar2_kernel!(c1::HomogeneousPolynomial, c2::HomogeneousPolynomial,
        scalar::NumberNotSeries, a::HomogeneousPolynomial, b1::HomogeneousPolynomial,
        b2::HomogeneousPolynomial, pre::Union{Nothing,NumberNotSeries},
        ::Val{D1}, ::Val{D2}) where {D1, D2}
    degree_a = order(a)
    degree_b = order(b1)
    if degree_a == 0
        # = _muladd_scalar_unchecked!(c1, sc, b1) and _muladd_scalar_unchecked!(c2, sc, b2)
        sc = scalar * _prescale(pre, a.coeffs[1])
        _isthinzero(sc) && return nothing
        c1_coeffs = c1.coeffs
        c2_coeffs = c2.coeffs
        b1_coeffs = b1.coeffs
        b2_coeffs = b2.coeffs
        @inbounds for i in eachindex(c1_coeffs)
            if D1
                b1i = b1_coeffs[i]
                _isthinzero(b1i) || (c1_coeffs[i] += sc * b1i)
            end
            if D2
                b2i = b2_coeffs[i]
                _isthinzero(b2i) || (c2_coeffs[i] += sc * b2i)
            end
        end
        return nothing
    end
    if degree_b == 0
        # = _muladd_scalar_unchecked!(c1, sc1, pa) and _muladd_scalar_unchecked!(c2, sc2, pa)
        sc1 = scalar * b1.coeffs[1]
        sc2 = scalar * b2.coeffs[1]
        do1 = D1 && !_isthinzero(sc1)
        do2 = D2 && !_isthinzero(sc2)
        c1_coeffs = c1.coeffs
        c2_coeffs = c2.coeffs
        a_coeffs = a.coeffs
        @inbounds for i in eachindex(c1_coeffs)
            ai = _prescale(pre, a_coeffs[i])
            _isthinzero(ai) && continue
            do1 && (c1_coeffs[i] += sc1 * ai)
            do2 && (c2_coeffs[i] += sc2 * ai)
        end
        return nothing
    end
    #
    sp = c1.space
    @inbounds num_coeffs_a = sp.size_table[degree_a+1]
    @inbounds num_coeffs_b = sp.size_table[degree_b+1]
    input_positions = _product_table(sp, degree_a, degree_b).input_positions
    pair = 1
    c1_coeffs = c1.coeffs
    c2_coeffs = c2.coeffs
    a_coeffs = a.coeffs
    b1_coeffs = b1.coeffs
    b2_coeffs = b2.coeffs
    @inbounds for na in 1:num_coeffs_a
        ca = _prescale(pre, a_coeffs[na])
        if _isthinzero(ca)
            pair += num_coeffs_b
            continue
        end
        sca = scalar * ca
        for nb in 1:num_coeffs_b
            pos = input_positions[pair]
            if D1
                cb1 = b1_coeffs[nb]
                _isthinzero(cb1) || (c1_coeffs[pos] += sca * cb1)
            end
            if D2
                cb2 = b2_coeffs[nb]
                _isthinzero(cb2) || (c2_coeffs[pos] += sca * cb2)
            end
            pair += 1
        end
    end
    return nothing
end
@inline function _mul_scalar2_unchecked!(c1::TaylorN{T}, c2::TaylorN{T},
        scalar::NumberNotSeries, a::TaylorN{T}, b1::TaylorN{T}, b2::TaylorN{T},
        k::Int, pre::Union{Nothing,NumberNotSeries} = nothing) where {T<:Number}
    kk = k + 1
    @inbounds for i = 0:k
        _mul_scalar2_unchecked!(c1.coeffs[kk], c2.coeffs[kk], scalar, a.coeffs[i+1],
            b1.coeffs[kk-i], b2.coeffs[kk-i], pre)
    end
    return nothing
end


"""
    mul!(c, a, b) --> nothing

Accumulates in `c` the result of `a*b` with minimum allocation. Arguments
c, a and b are `HomogeneousPolynomial`.

"""
@inline function mul!(c::HomogeneousPolynomial, a::HomogeneousPolynomial,
        b::HomogeneousPolynomial)
    _check_same_space(c, a, b)
    _check_homogeneous_product_order(c, a, b)
    _mul_output_major_unchecked!(c, a, b)
    return nothing
end


"""
    mul_scalar!(c, scalar, a, b) --> nothing

Accumulates in `c` the result of `scalar*a*b` with minimum allocation. Arguments
c, a and b are `HomogeneousPolynomial`; `scalar` is a NumberNotSeries.

"""
@inline function mul_scalar!(c::HomogeneousPolynomial, scalar::NumberNotSeries, a::HomogeneousPolynomial,
        b::HomogeneousPolynomial)
    _check_same_space(c, a, b)
    _check_homogeneous_product_order(c, a, b)
    _mul_scalar_unchecked!(c, scalar, a, b)
    return nothing
end