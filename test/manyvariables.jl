# This file is part of TS.jl, MIT licensed#

using TaylorSeries

using Test
# using LinearAlgebra

@testset "Test hash tables" begin
    a = TaylorN{Float64}(9//10)
    a isa TaylorN{Float64}
    @test constant_term(a) == Float64(9//10)
    b = TaylorN{Complex{Float64}}(-4//7im)
    @test b isa TaylorN{Complex{Float64}}
    @test_throws MethodError TaylorN(-4//7im)
    # Issue #85 is solved!
    variables!("x", numvars=66, order=1, nowarn=true)
    sp = TS.default_space[]
    @test order(sp) == order() == 1
    @test get_numvars(sp) == get_numvars() == 66
    @test get_variable_names(sp)[end] == "x₆₆"
    @test get_variable_symbols(sp)[6] == :x₆
    @test sum(sp.size_table) == 67
    @test sp.coeff_table[2][1] == vcat([1], zeros(Int, 65))
    @test sp.index_table[2][1] == 3^65
    @test sp.pos_table[2][3^64] == 2
    #
    variables!("x", numvars=66, order=2, nowarn=true)
    sp = TS.default_space[]
    @test order(sp) == order() == 2
    @test get_numvars(sp) == get_numvars() == 66
    @test sum(sp.size_table) == binomial(66+2, 2)
    @test sp.coeff_table[2][1] == vcat([1], zeros(Int, 65))
    @test sp.index_table[2][1] == 3^65
    @test sp.pos_table[2][3^64] == 2

    @test eltype(variables!("a", order=1, numvars=2, nowarn=true))  == TaylorN{Float64}
    @test get_variable_names()[1] == "a₁"
    @test get_variable_symbols()[2] == :a₂
    @test eltype(variables!(Int, "x", numvars=2, order=6, nowarn=true)) == TaylorN{Int}
    @test eltype(variables!("x", numvars=2, order=6, nowarn=true)) == TaylorN{Float64}
    @test eltype(variables!(BigInt, "x y", order=6, nowarn=true)) == TaylorN{BigInt}
    @test eltype(variables!("x y", order=6, nowarn=true)) == TaylorN{Float64}
    @test eltype(variables!(Int, :x, numvars=2, order=6, nowarn=true)) == TaylorN{Int}
    @test eltype(variables!(:x, numvars=2, order=6, nowarn=true)) == TaylorN{Float64}
    @test eltype(variables!(BigInt, [:x, :y], order=6, nowarn=true)) == TaylorN{BigInt}
    @test eltype(variables!([:x, :y], order=6, nowarn=true)) == TaylorN{Float64}
    @test typeof(show_params_TaylorN()) == Nothing
    @test typeof(show_monomials(2)) == Nothing

    sp = TS.default_space[]
    @test sp.coeff_table[2][1] == [1,0]
    @test sp.index_table[2][1] == 7
    @test TS.in_base(order(), [2,1]) == 15
    @test sp.pos_table[4][15] == 2

    default_space_warning = r"Updating TaylorSeries.default_space\[\]"
    w = @test_logs (:warn, default_space_warning) variables!("w", order=2, numvars=2)
    sp = TS.default_space[]
    @test_logs variables!(:w, order=2, numvars=2)
    w_int = @test_logs variables!(Int, :w, order=2, numvars=2)
    @test TS.default_space[] === sp
    @test w[1].space === w_int[1].space === sp
    @test w[1] + w_int[2] == w[1] + w[2]

    wz = @test_logs (:warn, default_space_warning) variables!(["w", "z"], order=2)
    @test_logs variables!([:w, :z], order=2)
    wz_big = @test_logs variables!(BigInt, [:w, :z])
    @test wz[1].space === wz_big[1].space === TS.default_space[]
    @test_logs (:warn, default_space_warning) variables!("z w", order=2)
    @test_logs (:warn, default_space_warning) variables!("z w", order=3)

    # An explicit setter must install the supplied object, even for equal spaces.
    replacement = JetSpace(order=3, variables=[:z, :w])
    @test replacement == TS.default_space[]
    @test replacement !== TS.default_space[]
    installed = @test_logs (:warn, default_space_warning) TS.set_default_space!(replacement)
    @test installed === TS.default_space[] === replacement
    @test first(variables()).space === replacement
    @test_logs TS.set_default_space!(replacement)
end

@testset "Explicit JetSpaces" begin
    sx = JetSpace(order=5, variables=[:x, :y, :z])
    sa = JetSpace(order=3, variables=[:a, :b])
    sx_equiv = JetSpace(order=5, variables=[:x, :y, :z])

    x, y, z = variables(sx)
    a, b = variables(sa)
    x_equiv = first(variables(sx_equiv))

    @test x.space === y.space === z.space === sx
    @test a.space === b.space === sa
    @test x.space !== a.space
    @test sx == sx_equiv
    @test hash(sx) == hash(sx_equiv)
    @test sx !== sx_equiv
    @test sx != sa
    @test sx != JetSpace(order=4, variables=[:x, :y, :z])
    @test sx != JetSpace(order=5, variables=[:y, :x, :z])
    @test x != x_equiv
    @test x[1] != x_equiv[1]
    @test_throws ArgumentError x + x_equiv
    @test order(x) == order(sx)
    x_low_order = variables(sx, order=2)[1]
    @test order(x_low_order) == 2
    @test x_low_order.space.order == order(sx)
    @test get_numvars(x) == 3
    @test get_variable_names(sx) == ["x", "y", "z"]
    @test length(sx.mul_table) == 4
    @test length.(sx.mul_table) == [4, 3, 2, 1]
    @test length(sa.mul_table) == 2
    @test length.(sa.mul_table) == [2, 1]
    spaces = Dict(sx => 1)
    for degree_a in 1:order(sx)-1, degree_b in 1:order(sx)-degree_a
        table = TaylorSeries._init_output_major_product_table!(sx, degree_a, degree_b)
        num_a = sx.size_table[degree_a+1]
        num_b = sx.size_table[degree_b+1]
        num_c = sx.size_table[degree_a+degree_b+1]
        @test table.right_bits == ndigits(num_b, base=2)
        @test length(table.output_offsets) == num_c + 1
        @test length(table.output_pairs) == num_a * num_b
        mask = (one(UInt32) << table.right_bits) - one(UInt32)
        seen = falses(num_a * num_b)
        consistent = true
        for pos in 1:num_c
            group = table.output_pairs[table.output_offsets[pos]:(table.output_offsets[pos+1]-1)]
            nas = Int.(group .>> table.right_bits)
            nbs = Int.(group .& mask)
            pair_ids = @. (nas - 1) * num_b + nbs
            consistent &= all(1 .≤ nas .≤ num_a) && all(1 .≤ nbs .≤ num_b)
            consistent &= all(table.input_positions[pair_ids] .== pos)
            consistent &= issorted(pair_ids)
            seen[pair_ids] .= true
        end
        @test consistent
        @test all(seen)
    end
    # Only sx has populated its multiplication tables.
    @test isequal(sx, sx_equiv)
    @test spaces[sx_equiv] == 1
    shown_sx = sprint(show, sx)
    @test occursin("JetSpace", shown_sx)
    @test occursin("Expansion order:", shown_sx)
    @test occursin("Number of variables:", shown_sx)
    @test occursin("Variable names:", shown_sx)
    @test occursin("[\"x\", \"y\", \"z\"]", shown_sx)
    @test occursin("[:x, :y, :z]", shown_sx)
    shown_monomials_sa = mktemp() do path, io
        redirect_stdout(io) do
            show_monomials(sa, 2)
        end
        flush(io)
        read(path, String)
    end
    @test occursin("a", shown_monomials_sa)
    @test occursin("b", shown_monomials_sa)
    @test !occursin("x", shown_monomials_sa)

    @test x^2 + sin(y) == x^2 + sin(y)
    @test exp(a*b).space === sa
    @test_throws ArgumentError x + a
    @test_throws ArgumentError x * a

    x32, y32, _ = variables(Float32, sx)
    vals64 = variables(Float64, sx) .+ [0.1, 0.2, 0.3]
    explicit_space_src = [x32 + y32^2]
    explicit_space_dest = [zero(vals64[1])]
    evaluate!(explicit_space_src, vals64, explicit_space_dest; sorting=false)
    @test explicit_space_dest[1] == vals64[1] + vals64[2]^2
    @test evaluate(explicit_space_src, vals64; sorting=false) == explicit_space_dest
    @test evaluate(explicit_space_src[1], vals64; sorting=false) == explicit_space_dest[1]

    old_default_space = TS.default_space[]
    dx, dy = variables()
    new_default_space = JetSpace(order=4, variables=[:δx, :δy, :δz])
    @test TS.set_default_space!(new_default_space; nowarn=true) === new_default_space
    @test TS.default_space[] === new_default_space
    @test dx.space === old_default_space
    @test dx.space !== TS.default_space[]
    @test sprint(show, dx) isa String

    u, v = variables!("u v", order=2, nowarn=true)
    @test u.space === v.space
    @test u.space !== sx
    @test x*y == TaylorN(sx, HomogeneousPolynomial(sx, [0.0, 1.0, 0.0, 0.0, 0.0, 0.0], 2), 5)
    @test_throws ArgumentError x + u

    tx = Taylor1([x, y], 2)
    ty = Taylor1([y, z], 2)
    @test (tx + ty)[0].space === sx
    @test (tx * ty)[0].space === sx

    @testset "Test _scalar_space and adopt" begin
        variables!("x", order=4, numvars=2, nowarn=true)
        spA = JetSpace(order=4, variables=["a", "b"])
        spB = JetSpace(order=4, variables=["a", "b"])        # equal content, different object
        a, b = variables(spA)
        p, _ = variables(spB)

        # --- item 1: convert goes to the scalar space, never to default_space
        c = convert(TaylorN{Float64}, 1.0)
        @test TS.space(c) === TS._scalar_space[]
        @test TS.space(convert(HomogeneousPolynomial{Float64}, 2.0)) === TS._scalar_space[]
        @test order(c) == 0

        # scalar meets a real space: result lives in the real space
        @test TS.space(a + c) === spA
        @test TS.space(c * a) === spA
        @test (a + c)[0][1] == 1.0 && (a + c)[1][1] == 1.0
        # ... but two non-scalar spaces still do not mix, even with equal content
        @test_throws ArgumentError a + p
        @test_throws ArgumentError TaylorN(spA, 1.0, 0) + p      # explicit order-0 is NOT a wildcard

        # array literals and Taylor1 containers
        t = Taylor1([a, 1.0])
        @test all(TS.space(t[k]) === spA for k in 0:1)
        @test order(t[1]) == 0                                   # converted constants stay order 0 (wildcard)
        # a Taylor1 built from a type is made of constants: it takes the space of the other operand
        tt = Taylor1(TaylorN{Float64}, 3)
        @test TS.space((tt + a)[0]) === spA
        @test TS.space((a * tt)[1]) === spA
        @test TS.space((tt * Taylor1([a, a]))[1]) === spA
        tt[0] = a                                                # first non-scalar insertion fixes the space
        @test all(TS.space(tt[k]) === spA for k in 0:3)
        @test TS.space((Taylor1([a, a]) + Taylor1(convert(TaylorN{Float64}, 2.0), 1))[0]) === spA
        @test_throws ArgumentError Taylor1([a, p])               # mixed non-scalar spaces rejected

        # --- item 2: no aliasing in the vector constructor
        ξ = a + 1
        s = Taylor1([ξ, ξ, ξ])
        @test s.coeffs[1] !== s.coeffs[2] && s.coeffs[2] !== s.coeffs[3]
        s2 = Taylor1(fill(ξ, 3))
        @test s2.coeffs[1] !== s2.coeffs[2] && s2.coeffs[2] !== s2.coeffs[3]
        s2[1][0][1] = 99.0                                       # in-place write: only one slot changes
        @test s2[0][0][1] != 99.0 && s2[2][0][1] != 99.0 && ξ[0][1] != 99.0
        # repeated objects are found for short and for long vectors, adjacent or not
        big = Taylor1(fill(ξ, 100))
        @test allunique(map(objectid, big.coeffs))
        vv = [ξ; [a + i for i in 1:60]; ξ]
        tv = Taylor1(vv)
        @test tv.coeffs[1] === ξ && tv.coeffs[end] !== ξ && allunique(map(objectid, tv.coeffs))
        @test Taylor1([ξ, a, ξ]).coeffs[3] !== ξ
        # an object that appears only once is stored without copying (no cost)
        η = a + 2
        @test Taylor1([η, ξ]).coeffs[1] === η

        # --- item 3: setindex!(::TaylorN, ::HomogeneousPolynomial, n) copies
        f = a + b
        h = HomogeneousPolynomial(spA, [3.0, 4.0], 1)
        f[1] = h
        @test f[1] !== h
        h[1] = -1.0
        @test f[1][1] == 3.0
        # Taylor1{TaylorN} setindex!: adopts scalars, copies, checks
        s[1] = convert(TaylorN{Float64}, 5.0)
        @test TS.space(s[1]) === spA && s[1][0][1] == 5.0
        @test_throws ArgumentError (s[2] = p)

        # --- Taylor1(x, order): zero-filled slots are distinct objects (unchanged behaviour)
        z = Taylor1(zero(a), 3)
        @test z.coeffs[2] !== z.coeffs[3] && z.coeffs[3] !== z.coeffs[4]

        # --- evaluate with scalar-space objects
        @test evaluate(c, (1.0, 2.0)) == 1.0
        @test evaluate(c, [1.0, 2.0]) == 1.0
        @test evaluate(convert(HomogeneousPolynomial{Float64}, 3.0), (1.0, 2.0)) == 3.0
        @test evaluate(a + b, [convert(TaylorN{Float64}, 1.0), b]) isa TaylorN   # scalar value is embedded
        @test TS.space(evaluate(a + b, [convert(TaylorN{Float64}, 1.0), b])) === spA

        # --- equality and division with scalar-space operands
        @test c == 1.0 && c == TaylorN(1.0, 3)
        @test (a + c) == (a + 1.0)
        @test (a + c) / c == a + 1.0
        @test TS.space((a + c) / c) === spA
        @test TS.space(c / (a + c)) === spA
        @test TS._jetspace(Taylor1(5)) === TS._scalar_space[]    # no error on space-less series
        @test TS._embed_scalar(a, spB) === a                           # non-scalar spaces are never changed

        # --- TaylorN{Taylor1}: assigning a Taylor1 stays in the space of the TaylorN
        v = TaylorN(spA, Taylor1([1.0, 2.0]), 2)
        v[0] = Taylor1([3.0, 4.0])
        @test TS.space(v[0]) === spA && v[0][1] == Taylor1([3.0, 4.0])
        @test TS.space(exp(v)) === spA

        # --- documented behaviour: promote with 2 arguments keeps the space of the series, while
        # n-ary `promote` and array literals use `convert`, i.e. the scalar space. The raw
        # (kernel) check is strict, so it rejects the scalar-space entry; `_common_space` accepts it.
        @test isnothing(TS._check_same_space(promote(a, 0)...))
        @test_throws ArgumentError TS._check_same_space(promote(a, a, 0)...)
        E = [a, a, 0]
        @test TS.space(E[3]) === TS._scalar_space[]
        @test_throws ArgumentError TS._check_same_space(E...)
        @test TS._common_space(TS._scalar_space[], E) === spA
        @test TS.space(sum(E)) === spA                           # entry points embed the scalar

        # --- comparability with previous behaviour (same space, nothing changes)
        @test (a + b)*(a - b) == a^2 - b^2
    end

    @testset "Tests with mixed JetSpaces" begin
        ordN = 4
        sp  = JetSpace(5, ["a", "b"])
        sp2 = JetSpace(5, ["c", "d"])       # same shape as sp, different space
        ξ = TaylorN(sp,  1, order=ordN)
        η = TaylorN(sp2, 1, order=ordN)
        ζ = TaylorN(sp2, 2, order=ordN)
        x    = Taylor1([1+ξ, 2ξ, ξ^2], 2)
        # Not accepted by Taylor1 constructor, because mixed JetSpaces
        @test_throws ArgumentError Taylor1([1+ξ, η, ξ], 2)
        # Accepted by Taylor1, but mixed, due to setindex!
        xmix = deepcopy(x)
        xmix.coeffs[2] = η

        @testset "Promotion uses the space of the operands" begin
            y  = Taylor1([TaylorN(sp, float(k), ordN) for k in 1:6])    # order 5
            t  = Taylor1([1.0, 2.0, 3.0, 4.0])                          # order 3
            ti = Taylor1([1, 2, 3, 4])
            tl = Taylor1([TaylorN(sp, c, ordN) for c in t.coeffs])      # lifted by hand

            a, b = promote(t, y)
            @test a isa Taylor1{TaylorN{Float64}} && b isa Taylor1{TaylorN{Float64}}
            @test all(space(a[k]) === sp for k in eachindex(a))
            @test reverse(promote(y, t)) == (a, b)

            tN = t + zero(y)
            @test all(space(tN[k]) === sp for k in eachindex(tN))
            @test tN == tl + zero(y)
            for op in (+, -), u in (t, ti)
                @test op(u, y) == op(tl, y)
                @test op(y, u) == op(y, tl)
                @test order(op(u, y)) == order(t)
            end
            @test t * y == tl * y
            @test y / (1 + t) == y / (1 + tl)

            # scalars
            @test space(promote(ξ, 2.0)[2]) === sp
            @test all(space(c) === sp for c in promote(x, 2.0)[2].coeffs)
        end

        @testset "convert keeps the space" begin
            hp = HomogeneousPolynomial(sp, Int, 1)
            @test space(convert(TaylorN{Float64}, hp))   === sp
            @test space(convert(TaylorN{Int}, hp))       === sp
            @test space(convert(TaylorN{Float64}, [hp])) === sp
            @test space(convert(TaylorN{Int}, [hp]))     === sp
            @test space(convert(TaylorN{Float64}, ξ))    === sp

            r = convert(TaylorN{Taylor1{Float64}}, x)
            @test space(r) === sp
            @test convert(Taylor1{TaylorN{Float64}}, r) == x
            @test_throws ArgumentError convert(TaylorN{Taylor1{Float64}}, xmix)
        end

        @testset "setindex! on Taylor1{TaylorN}" begin
            y = deepcopy(x)
            @test_throws ArgumentError (y[1] = η)
            @test_throws ArgumentError (y[0:1] = η)
            @test_throws ArgumentError (y[:] = [ξ, η, ξ])

            # assigned coefficients are copies (no aliasing)
            w = 1 + ξ
            y[1] = w
            w[0][1] = 5.0
            @test y[1] == 1 + ξ
            y[0:1] = w
            @test y[0] !== y[1]
        end

        @testset "Addition and subtraction" begin
            y = Taylor1([η, η, η], 2)
            @test_throws ArgumentError x + xmix
            @test_throws ArgumentError x - xmix
            @test_throws ArgumentError TaylorSeries.add!(zero(x), x, y, 0)
            @test_throws ArgumentError TaylorSeries.subst!(zero(x), x, y, 0)
        end

        @testset "Multiplication, division, powers" begin
            # products with HomogeneousPolynomial{Taylor1} / TaylorN{Taylor1} keep the space
            hpt = HomogeneousPolynomial(sp, [Taylor1(2), Taylor1(2)], 1)
            ξt  = TaylorN(sp, [hpt], ordN)
            @test space(2.0 * hpt) === sp
            @test space(Taylor1(2) * hpt) === sp
            @test space(2.0 * ξt) === sp
            @test space(Taylor1(2) * ξt) === sp

            @test_throws ArgumentError x * xmix
            @test_throws ArgumentError x / xmix
            @test_throws ArgumentError ξ / xmix
            @test_throws ArgumentError TaylorSeries.mul!(zero(x), x, xmix, 1)
            @test_throws ArgumentError TaylorSeries.mul!(zero(x), 2.0, xmix, 1)
            @test_throws ArgumentError TaylorSeries.mul!(zero(x), x, xmix)
            @test_throws ArgumentError TaylorSeries.div!(zero(x), xmix, 2.0, 1)
            @test_throws ArgumentError TaylorSeries.sqr!(zero(ξ), η, 0.0, 1)
            @test_throws ArgumentError TaylorSeries.sqrt!(zero(ξ), 1+η, zero(ξ), 1)
        end

        @testset "p == 1 powers: copies in the same space" begin
            hp = HomogeneousPolynomial(sp, Float64, 1)
            for u in (hp, 1 + ξ)
                for v in (Base.power_by_squaring(u, 1), u^1)
                    @test space(v) === sp
                    @test v == u
                    @test v.coeffs !== u.coeffs
                end
            end
            t = Taylor1(3)
            v = Base.power_by_squaring(t, 1)
            @test v == t && v.coeffs !== t.coeffs
        end

        @testset "Division regressions" begin
            # TaylorN{Int} / TaylorN{Int} promotes to Float64
            ξi = TaylorN(sp, Int, 1, order=ordN)
            @test (1 + ξi) / (2 + ξi) == (1 + ξ) / (2 + ξ)
            # TaylorN / Taylor1{TaylorN} has the Taylor1 order of the denominator
            r = (1 + ξ) / x
            @test order(r) == order(x)
            @test r == Taylor1(1 + ξ, order(x)) / x
        end

        @testset "Evaluation and inverse_map" begin
            @test_throws ArgumentError evaluate(ξ, (ξ, η))
            @test_throws ArgumentError evaluate(xmix, 1, ξ)
            @test_throws ArgumentError evaluate(Taylor1(2), xmix)
            # non-singular Jacobian, so only the space check can make this throw
            @test_throws ArgumentError TaylorSeries.inverse_map([ξ, ζ])
        end

        @testset "identity! and one!" begin
            @test_throws ArgumentError TaylorSeries.identity!(zero(ξ), η)
            @test_throws ArgumentError TaylorSeries.identity!(zero(x), xmix)   # Taylor1{TaylorN}

            # one! on nested series: only the constant coefficient is one
            y = deepcopy(x)
            TaylorSeries.one!(y)
            @test y == one(y)
            TaylorSeries.one!(y)
            @test y == one(y)

            # one!(c, a, 0) with c[0] of lower inner order than a[0]
            a2 = Taylor1([Taylor1(3), Taylor1(3)], 1)
            c2 = Taylor1([Taylor1(1), Taylor1(1)], 1)
            TaylorSeries.one!(c2, a2, 0)
            @test c2[0] == one(c2[0])
        end
    end
end

@testset "Polynomial equivalence across JetSpaces" begin
    x, y = variables!("x y", order=2, nowarn=true)
    u, v = variables!("x y", order=5, nowarn=true)
    p = x^2 + 2y
    q = u^2 + 2v
    r = q + u^4
    @test p != q
    @test isequivalent(p, q)
    @test isequivalent(q, p)
    @test !isequivalent(p, r)
    @test !isequivalent(r, p)
    @test !isequivalent(p, q + u)
    @test isequivalent(p[2], q[2])
    @test !isequivalent(p[1], q[2])
    @test_throws ArgumentError p + q

    # A shorter expansion in the same space must not hide the fourth-degree term.
    a, b = variables(space(u), order=2)
    @test !isequivalent(a^2 + 2b, r)
    i, j = variables(Int, JetSpace(order=2, variables=[:x, :y]))
    @test isequivalent(p, i^2 + 2j)

    # Matching coefficient positions alone do not identify the variables.
    s, t = variables(JetSpace(order=2, variables=[:y, :x]))
    @test !isequivalent(x, s)
    @test !isequivalent(x[1], s[1])
    @test !isequivalent(x, t)

    z = first(variables(JetSpace(order=3, variables=[:x, :y, :z])))
    @test !isequivalent(x, z)
    @test isequivalent(33 + zero(x), 33 + zero(z))
    @test isequivalent(TaylorN(space(x), 33, 0), convert(TaylorN{Float64}, 33))
    @test isequivalent((33 + x)[0], (33 + z)[0])
    @test !isequivalent((33 + x)[0], (34 + z)[0])
    @test isequivalent(zero(x), zero(z))
    @test isequivalent(x[2], z[3])
end

@testset "Tests for HomogeneousPolynomial and TaylorN" begin
    eeuler = Base.MathConstants.e

    @test HomogeneousPolynomial <: AbstractSeries
    @test HomogeneousPolynomial{Int} <: AbstractSeries{Int}
    @test TaylorN{Float64} <: AbstractSeries{Float64}

    variables!([:x, :y], order=6, nowarn=true)
    @test order() == 6
    @test get_numvars() == 2

    @test order(variables()[1]) == order()
    @test order(variables(2)[1]) == 2
    @test variables(3)[1] == TaylorN(1, order=3)
    @test variables(Int, 3)[1] == TaylorN(Int, 1, order=3)
    @test length(variables()) == get_numvars()

    x, y = variables!("x y", order=6, nowarn=true)
    @test axes(x) == axes(y) == ()
    @test axes(x[1]) == axes(y[2]) == ()
    @test size(x) == (7,)
    @test size(x[1]) == (2,)
    @test size(x[2]) == (3,)
    @test firstindex(x) == 0
    @test firstindex(x[end]) == 1
    @test lastindex(y) == order()
    @test eachindex(x) == 0:6
    @test iterate(x) == (HomogeneousPolynomial([0.0], 0), 1)
    @test iterate(y, 1) == (HomogeneousPolynomial([0.0, 1.0], 1), 2)
    @test isnothing(iterate(x, 7))

    @test order(x) == 6
    @test TS.name_taylorNvar(1) == " x"
    @test get_variable_names() == ["x","y"]
    @test get_variable_symbols() == [:x, :y]
    @test get_variable_symbols() == [:x, :y]
    @test TS.lookupvar(:x) == 1
    @test TS.lookupvar(TS.default_space[], :α) == 0
    @test TS.get_variable_names() == ["x", "y"]
    @test x == HomogeneousPolynomial(Float64, 1)
    @test x == HomogeneousPolynomial(1)
    @test y == HomogeneousPolynomial(Float64, 2)
    @test y == HomogeneousPolynomial(2)
    @test !isnan(x)

    variables!("x", numvars=2, order=17, nowarn=true)
    v = [1,2]
    vv = TS._coeffsHP(v, 2)
    @test vv isa FixedSizeVectorDefault{Int}
    @test vv == [1,2,0]
    @test_throws BoundsErrorLight TS._coeffsHP(vv,1)
    hpol_v = HomogeneousPolynomial(vv)
    @test findfirst(hpol_v) == 1
    @test findlast(hpol_v) == 2
    hpol_v[3] = 3
    @test hpol_v.coeffs == [1,2,3]
    hpol_v[1:3] = 3
    @test hpol_v.coeffs == [3,3,3]
    hpol_v[1:2:2] = 0
    @test hpol_v.coeffs == [0,3,3]
    @test findfirst(hpol_v) == 2
    @test findlast(hpol_v) == 3
    hpol_v[1:1:2] = [1,2]
    @test all(hpol_v[1:1:2] .== [1,2])
    @test hpol_v.coeffs == [1,2,3]
    hpol_v[:] = zeros(Int, 3)
    @test hpol_v == 0
    @test findfirst(hpol_v) == -1
    @test findlast(hpol_v) == -1

    xv = TaylorSeries.variables()
    @test (xv[1] - 1.0)^3 == -1 + 3xv[1] - 3xv[1]^2 + xv[1]^3
    @test (xv[1] - 1.0)^4 == 1 - 4xv[1] + 6xv[1]^2 - 4xv[1]^3 + xv[1]^4
    @test (xv[2] - 1.0)^3 == -1 + 3xv[2] - 3xv[2]^2 + xv[2]^3
    @test (xv[2] - 1.0)^4 == 1 - 4xv[2] + 6xv[2]^2 - 4xv[2]^3 + xv[2]^4
    xN = 5.0 + 3xv[1] - 4.5xv[2] + 6.125xv[1]^2 - 7.25xv[1]*xv[2] - 5.5xv[2]^2
    xNcopy = deepcopy(xN)
    for k in reverse(eachindex(xNcopy))
        TaylorSeries.sqr!(xNcopy, k)
    end
    @test xNcopy == xN^2
    @test xN^2 == Base.power_by_squaring(xN, 2)
    @test xN*xN*xN == xN*xNcopy
    @test xN^3 == Base.power_by_squaring(xN, 3)
    for k in reverse(eachindex(xNcopy))
        TaylorSeries.sqr!(xNcopy, k)
    end
    @test xNcopy == xN^4
    @test xN^4 == Base.power_by_squaring(xN, 4)

    tn_v = TaylorN(HomogeneousPolynomial(zeros(Int, 3)))
    tn_v[0] = 1
    @test tn_v == 1
    tn_v[0:1] = [0, 1]
    @test tn_v[0] == 0 && tn_v[1] == HomogeneousPolynomial(1, 1)
    tn_v[0:1] = [HomogeneousPolynomial(0, 0), HomogeneousPolynomial([0,1])]
    @test tn_v[0] == 0 && tn_v[1] == HomogeneousPolynomial([0,1], 1)
    tn_v[:] = [HomogeneousPolynomial(1, 0), HomogeneousPolynomial(0, 1), hpol_v]
    @test tn_v == 1
    tn_v[:] = 0
    @test tn_v == 0
    tn_v[:] = [3,1,0]
    @test tn_v == TaylorN([HomogeneousPolynomial(3, 0), HomogeneousPolynomial(1, 1)], 2)
    tn_v[0:2] = [HomogeneousPolynomial(3, 0), HomogeneousPolynomial(1, 1), HomogeneousPolynomial(0, 2)]
    @test tn_v == TaylorN([HomogeneousPolynomial(3, 0), HomogeneousPolynomial(1, 1)], 2)
    tn_v[0:2:2] = [0,0]
    @test tn_v == TaylorN(HomogeneousPolynomial(1, 1), 2)

    xH = HomogeneousPolynomial([1,0])
    yH = HomogeneousPolynomial([0,1],1)
    @test xH == convert(HomogeneousPolynomial{Float64},xH)
    @test HomogeneousPolynomial(xH) == xH
    @test HomogeneousPolynomial(0,0)  == 0
    @test (@inferred conj(xH)) == (@inferred adjoint(xH))
    @test (@inferred real(xH)) == xH
    xT = TaylorN(xH, 17)
    yT = TaylorN(Int, 2, order=17)
    @test findfirst(xT) == 1
    @test findlast(yT) == 1
    @test (@inferred conj(xT)) == (@inferred adjoint(xT))
    @test (@inferred real(xT)) == (xT)
    zeroT = zero( TaylorN([xH],1) )
    @test findfirst(zeroT) == findlast(zeroT) == -1
    @test (@inferred imag(xT)) == (zeroT)
    @test zeroT.coeffs == zeros(HomogeneousPolynomial{Int}, 2)
    @test size(xH) == (2,)
    @test firstindex(xH) == 1
    @test lastindex(yH) == 2
    @test length(zeros(HomogeneousPolynomial{Int}, 1)) == 1
    @test one(HomogeneousPolynomial(1,1)) == HomogeneousPolynomial([1,1])
    uT = one(convert(TaylorN{Float64},yT))
    @test uT == one(HomogeneousPolynomial)
    @test uT == convert(TaylorN{Float64},uT)
    @test zeroT[0] == HomogeneousPolynomial(0, 0)
    @test uT[0] == HomogeneousPolynomial(1, 0)
    @test TS._ones(xH,1) == [1, xH+yH]
    if VERSION < v"1.11"
        @test typeof(TS._ones(xH,2)) ==
            FixedSizeArray{HomogeneousPolynomial{Int},1,Vector{HomogeneousPolynomial{Int}}}
    else
        @test typeof(TS._ones(xH,2)) ==
            FixedSizeArray{HomogeneousPolynomial{Int},1,Memory{HomogeneousPolynomial{Int64}}}
    end
    @test length(TS._ones(xH,2)) == 3
    @test ones(HomogeneousPolynomial{Complex{Int}},0) ==
        HomogeneousPolynomial{Complex{Int}}[]
    @test !isnan(uT)
    @test TS.fixorder(xH,yH) == (xH,yH)
    @test_throws AssertionError TS.fixorder(TS._zeros(xH,0)[1],yH)

    @testset "Lexicographic order" begin
        @test HomogeneousPolynomial([2.1]) > 0.5 * xH > yH > xH^2
        @test -1.0*xH < -yH^2 < 0 < HomogeneousPolynomial([1.0])
        @test -3 < HomogeneousPolynomial([-2]) < 0.0
        @test !(zero(yH^2) > 0)
        @test 1 > 0.5 * xT > yT > xT^2 > 0 > TaylorN(-1.0, 3)
        @test -1 < -0.25 * yT < -xT^2 < 0.0 < TaylorN(1, 3)
        @test !(zero(xT) > 0)
        @test !(zero(yT^2) < 0)
    end

    @test constant_term(xT) == 0
    @test constant_term(uT) == 1.0
    @test constant_term(xT) == constant_term(yT)
    @test constant_term(xH) == xH
    @test linear_polynomial(1+xT) == xT
    @test order(linear_polynomial(1+xT)) == order(xT)
    @test linear_polynomial(1+xT+xT*yT) == xT
    @test linear_polynomial(uT) == zero(yT)
    @test nonlinear_polynomial(1+xT+xT*yT) == xT*yT

    @test order(zeroT) == 1
    @test xT[1][1] == 1
    @test yH[2] == 1
    @test getcoeff(xT,(1,0)) == getcoeff(xT,[1,0]) == 1
    @test getcoeff(yH,(1,0)) == getcoeff(yH,[1,0]) == 0
    @test typeof(convert(HomogeneousPolynomial,1im)) ==
        HomogeneousPolynomial{Complex{Int}}
    @test convert(HomogeneousPolynomial,1im) ==
        HomogeneousPolynomial([complex(0,1)], 0)
    @test convert(HomogeneousPolynomial{Int},[1,1]) == xH+yH
    @test convert(HomogeneousPolynomial{Float64},[2,-1]) == 2.0xH-yH
    @test typeof(convert(TaylorN,1im)) == TaylorN{Complex{Int}}
    @test convert(TaylorN, 1im) ==
        TaylorN([HomogeneousPolynomial([complex(0,1)], 0)], 0)
    @test convert(TaylorN{Float64}, yH) == 1.0*yT
    @test convert(TaylorN{Float64}, [xH,yH]) == xT+1.0*yT
    @test convert(TaylorN{Int}, [xH,yH]) == xT+yT
    @test promote(xH, [1,1])[2] == xH+yH
    @test promote(xH, yT)[1] == xT
    @test promote(xT, [xH,yH])[2] == xT+yT
    @test typeof(promote(im*xT,[xH,yH])[2]) == TaylorN{Complex{Int}}

    @test iszero(zeroT.coeffs)
    @test iszero(zero(xH))
    @test !iszero(uT)
    @test iszero(zeroT)

    @test convert(eltype(xH), xH) === xH
    @test eltype(xH) == HomogeneousPolynomial{Int}
    @test TS.numtype(xH) == Int
    @test normalize_taylor(xH) == xH
    @test length(xH) == 2
    @test zero(xH) == 0*xH
    @test one(yH) == xH+yH
    @test xH * true == xH
    @test false * yH == zero(yH)
    @test order(yH) == 1
    @test order(xT) == 17
    @test xT * true == xT
    @test false * yT == zero(yT)
    @test HomogeneousPolynomial([1.0])*xH == xH

    @test xT == TaylorN([xH])
    @test one(xT) == TaylorN(1,5)
    @test TaylorN(uT) == convert(TaylorN{Complex},1)
    @test get_numvars() == 2
    @test length(uT) == order()+1
    @test convert(eltype(xT), xT) === xT
    @test eltype(convert(TaylorN{Complex{Float64}},1)) == TaylorN{Complex{Float64}}
    @test TS.numtype(convert(TaylorN{Complex{Float64}},1)) == Complex{Float64}
    @test normalize_taylor(xT) == xT

    @test 1+xT+yT == TaylorN(1,1) + TaylorN([xH,yH],1)
    @test xT-yT-1 == TaylorN([-1,xH-yH])
    @test xT*yT == TaylorN([HomogeneousPolynomial([0,1,0],2)])
    @test (1/(1-xT))[3] == HomogeneousPolynomial([1.0],3)
    @test xH^20 == HomogeneousPolynomial([0], order())
    @test (yT/(1-xT))[4] == xH^3 * yH
    @test round(1.0 + xT, RoundNearest) === round(1.0 + yT, RoundNearest) === round(1.0, RoundNearest)
    @test round(Int, 1.0 + xT) === round(Int, 1.0 + yT) === round(Int, 1.0)
    @test ceil(1.0 + xT) === ceil(1.0 + yT) === ceil(1.0)
    @test ceil(Int, 1.0 + xT) === ceil(Int, 1.0 + yT) === ceil(Int, 1.0)
    @test floor(1.0 + xT) === floor(1.0 + yT) === floor(1.0)
    @test floor(Int, 1.0 + xT) === floor(Int, 1.0 + yT) === floor(Int, 1.0)
    @test mod(1+xT,1) == +xT
    @test (rem(1+xT,1))[0] == 0
    @test mod(1+xT,1.0) == +xT
    @test (rem(1+xT,1.0))[0] == 0
    @test abs(1-xT)  == 1-xT
    @test abs(-1-xT)  == 1+xT
    @test abs2(im*xT) == abs2(xT)
    @test abs(im*(1+xT)) == abs(1+xT)
    @test isapprox(abs2(exp(im*xT)), one(xT))
    @test isapprox(abs(exp(im*xT)), one(xT))
    @test differentiate(yH,1) == differentiate(xH, :x₂)
    @test differentiate(mod2pi(2pi+yT^3),2) == derivative(yT^3, :x₂)
    @test differentiate(yT^3, :x₂) == differentiate(yT^3, (0,1))
    @test differentiate(yT) == zeroT == differentiate(yT, (1,0))
    @test differentiate((0,1), yT) == 1
    @test -xT/3im == im*xT/3
    @test (xH/3im)' == im*xH/3
    @test xT/BigInt(3) == TaylorN(BigFloat,1)/3
    @test xT/complex(0,BigInt(3)) == -im*xT/BigInt(3)
    @test (xH/complex(0,BigInt(3)))' ==
        im*HomogeneousPolynomial([BigInt(1),0])/3
    @test evaluate(xH) == zero(eltype(xH))
    @test xH() == zero(TS.numtype(xH))
    @test xH([1,1]) == evaluate(xH, [1,1])
    @test xH((1,1)) == xH(1, 1.0) == evaluate(xH, (1, 1.0)) == 1
    hp = -5.4xH+6.89yH
    @test hp([1,1]) == evaluate(hp, [1,1])
    vr = rand(2)
    @test hp(vr) == evaluate(hp, vr)

    ctab = deepcopy(xT.space.coeff_table)
    @test integrate(yH,1) == integrate(xH, :x₂)
    p = (xT-yT)^6
    @test integrate(differentiate(p, 1), 1, yT^6) == p
    @test integrate(differentiate(p, :x₁), :x₁, yT^6) == p
    @test differentiate(integrate(p, 2), 2) == p
    @test differentiate(integrate(p, :x₂), :x₂) == p
    @test differentiate(TaylorN(1.0, order())) == TaylorN(0.0, order())
    @test integrate(TaylorN(6.0, order()), 1) == 6xT
    @test integrate(TaylorN(0.0, order()), 2) == TaylorN(0.0, order())
    @test integrate(TaylorN(0.0, order()), 2, xT) == xT
    @test integrate(TaylorN(0.0, order()), :x₂, xT) == xT
    @test integrate(xT^17, 2) == TaylorN(0.0, order())
    @test integrate(xT^17, 1, yT) == yT
    @test integrate(xT^17, 1, 2.0) == TaylorN(2.0, order())
    @test integrate(xT^17, :x₁, 2.0) == TaylorN(2.0, order())
    @test ctab == TS.@isonethread(xT.space.coeff_table)
    @test_throws AssertionError integrate(xT, 1, xT)
    @test_throws AssertionError integrate(xT, :x₁, xT)
    @test_throws AssertionError differentiate(xT, (1,))
    @test_throws AssertionError differentiate(xT, (1,2,3))
    @test_throws AssertionError differentiate(xT, (-1,2))
    @test_throws AssertionError differentiate((1,), xT)
    @test_throws AssertionError differentiate((1,2,3), xT)
    @test_throws AssertionError differentiate((-1,2), xT)


    @test differentiate(2xT*yT^2, (8,8)) == 0
    @test differentiate((8,8), 2xT*yT^2) == 0
    @test differentiate(2xT*yT^2, 1) == 2yT^2
    @test differentiate((1,0), 2xT*yT^2) == 0
    @test differentiate(2xT*yT^2, (1,2)) == 4*one(yT)
    @test differentiate((1,2), 2xT*yT^2) == 4
    @test xT*xT^3 == xT^4
    txy = 1.0 + xT*yT - 0.5*xT^2*yT + (1/3)*xT^3*yT + 0.5*xT^2*yT^2
    @test getindex((1+TaylorN(1))^TaylorN(2),0:4) == txy.coeffs[1:5]
    @test ( (1+TaylorN(1))^TaylorN(2) )[:] == ( (1+TaylorN(1))^TaylorN(2) ).coeffs[:]
    @test txy.coeffs[:] == txy[:]
    @test txy.coeffs[:] == txy[0:end]
    txy[:] .= ( -1.0 + 3xT*yT - xT^2*yT + (4/3)*xT^3*yT + (1/3)*xT*yT^3 + 0.5*xT^2*yT^2 + 0.5*xT*yT^3 )[:]
    @test txy[:] == ( -1.0 + 3xT*yT - xT^2*yT + (4/3)*xT^3*yT + (1/3)*xT*yT^3 + 0.5*xT^2*yT^2 + 0.5*xT*yT^3 )[:]
    txy[2:end-1] .= ( 1.0 - xT*yT + 0.5*xT^2*yT - (2/3)*xT*yT^3 - 0.5*xT^2*yT^2  + 7*xT^3*yT )[2:end-1]
    @test txy[2:end-1] == ( 1.0 - xT*yT + 0.5*xT^2*yT - (2/3)*xT*yT^3 - 0.5*xT^2*yT^2  + 7*xT^3*yT )[2:end-1]

    # Build the identity and map from the same space/order. Earlier default
    # variables keep their original space when the default JetSpace changes.
    ident = [1.0*xT, 1.0*yT]
    pN = [ident[1]+ident[2], ident[1]-ident[2]]
    @test evaluate.(inverse_map(pN), Ref(pN)) == ident
    @test evaluate.(pN, Ref(inverse_map(pN))) == ident
    pN = [exp(xT)-1, log(1+yT)]
    @test inverse_map(pN) ≈ [log(1+xT), exp(yT)-1]
    @test evaluate.(pN, Ref(inverse_map(pN))) ≈ ident
    pN = [tan(xT), atan(yT)]
    @test evaluate.(inverse_map(pN), Ref(pN)) ≈ ident
    @test evaluate.(pN, Ref(inverse_map(pN))) ≈ ident
    pN = [sin(xT), asin(yT)]
    @test evaluate.(inverse_map(pN), Ref(pN)) ≈ ident
    @test evaluate.(pN, Ref(inverse_map(pN))) ≈ ident

    a = -5.0 + sin(xT+yT^2)
    b = deepcopy(a)
    @test a[:] == a[0:end]
    @test a[:] == b[:]
    @test a[1:end] == b[1:end]
    @test a[end][:] == b[end][:]
    @test a[end][1:end] == b[end][1:end]
    a[end][:] .= rand.()
    rv = a[end][:]
    @test a[end][:] == rv
    @test a[end][:] != b[end][:]
    a[end][1:end] .= rand.()
    rv = a[end][1:end]
    @test a[end][1:end] == rv
    @test a[end][1:end] != b[end][1:end]
    @test a[0:2:end] == a.coeffs[1:2:end]
    a[0:1:end] .= 0.0
    @test a == zero(a)

    hp = HomogeneousPolynomial(1)^8
    rv1 = rand( length(hp) )
    hp[:] = rv1
    @test rv1 == hp[:]
    rv2 = rand( length(hp)-2 )
    hp[1:end-2] .= rv2
    @test hp[1:end-2] == rv2
    @test hp[end-1:end] == rv1[end-1:end]
    hp[3:4] .= 0.0
    @test hp[1:2] == rv2[1:2]
    @test hp[3:4] == zeros(2)
    @test hp[5:end-2] == rv2[5:end]
    @test hp[end-1:end] == rv1[end-1:end]
    hp[:] = 0.0
    @test hp[:] == zero(rv1)
    @test all(hp[end-1:1:end] .== 0.0)

    pol = sin(xT+yT*xT)+yT^2-(1-xT)^3
    q = deepcopy(pol)
    q[:] = 0.0
    @test order.(q[:]) == collect(0:order(q))
    @test q[:] == zero(q[:])
    q[:] .= pol.coeffs
    @test q == pol
    @test q[:] == pol[:]
    q[2:end-1] .= 0.0
    @test q[2:end-1] == zero.(q[2:end-1])
    @test q[1] == pol[1]
    @test q[end] == pol[end]
    # q[:] = pol.coeffs
    # zH0 = zero(HomogeneousPolynomial{Float64})
    q[:] = 1.0
    @test q[1] == HomogeneousPolynomial([1,0])
    @test q[2] == HomogeneousPolynomial([1,0,0])
    q[:] .= pol.coeffs
    q[2:end-1] = one.(q[2:end-1])
    @test q[2:end-1] == one.(q[2:end-1])
    @test q[2] == HomogeneousPolynomial([1,1,1])
    @test q[1] == pol[1]
    @test q[end] == pol[end]
    q[:] .= pol.coeffs
    zHall = zeros(HomogeneousPolynomial{Float64}, order(q)+1)
    q[:] .= zHall
    @test q[:] == zHall
    q[:] .= pol.coeffs
    q[1:end-1] .= zHall[2:end-1]
    @test q[1:end-1] == zHall[2:end-1]
    q[:] .= pol.coeffs
    @test q[:] != zeros(order(q)+1)
    q[:] .= zeros(order(q)+1)
    @test q[:] == zeros(order(q)+1)
    q[:] .= pol.coeffs
    q[1:end-1] .= zeros(order(q)+1)[2:end-1]
    @test q != pol
    @test all(q[1:1:end-1] .== 0.0)
    @test q[1:end-1] == zeros(order(q)+1)[2:end-1]
    @test q[0] == pol[0]
    @test q[end] == pol[end]
    q[:] .= pol.coeffs
    pol2 = cos(sin(xT)-yT^3*xT)-3yT^2+sqrt(1-xT)
    q[2:end-2] .= pol2.coeffs[3:end-2]
    @test q[0:1] == pol[0:1]
    @test q[2:end-2] == pol2[2:end-2]
    @test q[end-1:end] == pol[end-1:end]
    @test q[2:2:end-2] == pol2[2:2:end-2]
    @test q[end-1:1:end] == pol[end-1:1:end]
    q[end-2:2:end] .= [0.0, 0.0]
    @test q[end-2] == 0.0
    @test_throws AssertionError q[end-2:2:end] = [0.0, 0.0, 0.0]
    q[end-2:2:end] .= pol.coeffs[end-2:2:end]
    @test q[end-2] == pol[end-2]
    q[end-2:2:end] .= pol.coeffs[end-2:2:end]
    @test_throws AssertionError q[end-2:2:end] = pol.coeffs[end-1:2:end]

    @test_throws AssertionError yT^(-2)
    @test_throws DomainError yT^(-2.0)
    @test (1+xT)^(3//2) == ((1+xT)^0.5)^3
    @test real(xH) == xH
    @test imag(xH) == zero(xH)
    @test (@inferred conj(im*yH)) == (@inferred adjoint(im*yH))
    @test (@inferred conj(im*yT)) == (@inferred adjoint(im*yT))
    @test real( exp(1im * xT)) == cos(xT)
    @test getcoeff(convert(TaylorN{Rational{Int}},cos(xT)),(4,0)) ==
        1//factorial(4)
    cr = convert(TaylorN{Rational{Int}},cos(xT))
    @test getcoeff(cr,(4,0)) == 1//factorial(4)
    @test imag((exp(yT))^(-1im)') == sin(yT)
    exy = exp( xT+yT )
    @test evaluate(exy) == 1
    @test exy(0.1im, 0.01im) == exp(0.11im)
    @test evaluate(exy,(0.1im, 0.01im)) == exp(0.11im)
    @test exy((0.1im, 0.01im)) == exp(0.11im)
    @test exy(true, (0.1im, 0.01im)) == exp(0.11im)
    @test evaluate(exy, (0.1im, 0.01im), sorting=false) == exy(false, (0.1im, 0.01im))
    @test evaluate(exy, (0.1im, 0.01im), sorting=false) == exy(false, 0.1im, 0.01im)
    @test evaluate(exy,[0.1im, 0.01im]) == exp(0.11im)
    @test exy([0.1im, 0.01im]) == exp(0.11im)
    @test isapprox(evaluate(exy, (1,1)), eeuler^2)
    @test exy(:x₁, 0.0) == exp(yT)
    exym1 = expm1(1.0e-16+xT+yT)
    @test exym1[0] == expm1(1.0e-16)
    @test evaluate(exym1, [1.0e-16, 0.0]) ≈ expm1(2.0e-16)
    txy = tan(xT+yT)
    @test getcoeff(txy,(8,7)) == 929569/99225
    ptxy = xT + yT + (1/3)*( xT^3 + yT^3 ) + xT^2*yT + xT*yT^2
    @test getindex(tan(TaylorN(1)+TaylorN(2)),0:4) == ptxy.coeffs[1:5]
    @test tan(1+xT+yT) ≈ sin(1+xT+yT)/cos(1+xT+yT)
    @test cot(1+xT+yT) ≈ 1/tan(1+xT+yT)
    @test evaluate(xH*yH, 1.0, 2.0) == (xH*yH)(1.0, 2.0) == 2.0
    @test evaluate(xH*yH, (1.0, 2.0)) == 2.0
    @test evaluate(xH*yH, [1.0, 2.0]) == 2.0
    @test ptxy(:x₁, -1.0) == -1 + yT + (-1.0+yT^3)/3 + yT - yT^2
    @test ptxy(:x₁ => -1.0) == -1 + yT + (-1.0+yT^3)/3 + yT - yT^2
    @test evaluate(ptxy, :x₁ => -1.0) == -1 + yT + (-1.0+yT^3)/3 + yT - yT^2
    @test evaluate(ptxy, :x₁, -1.0) == -1 + yT + (-1.0+yT^3)/3 + yT - yT^2
    @test isa(evaluate(ptxy, :x₁, 1), TaylorN{Float64})
    @test evaluate(ptxy, :x₁, xT) == ptxy
    @test evaluate(ptxy, 1, 1-yT) ≈ 4/3 + zero(yT)
    v = zeros(Int, 2)
    xyT = [xT, yT]
    ones_int = ones(Int, 2)
    @test isnothing(evaluate!(xyT, ones_int, v))
    @test v == ones(2)
    @test isnothing(evaluate!(xyT, ones_int, v; sorting=false))
    eval_allocs(x, vals, dest) = @allocated evaluate!(x, vals, dest; sorting=false)
    @test eval_allocs(xyT, ones_int, v) == 0
    @test isnothing(evaluate!(xyT[1:2], ones_int, v))
    @test v == ones(2)
    A_TN = [xT 2xT 3xT; yT 2yT 3yT]
    @test evaluate(A_TN, ones(2)) == [1.0 2.0 3.0; 1.0 2.0 3.0]
    @test evaluate(A_TN, (1.0, 2.0)) == [1.0 2.0 3.0; 2.0 4.0 6.0]
    A_TN_dest = zeros(2, 3)
    @test isnothing(evaluate!(A_TN, ones(2), A_TN_dest))
    @test A_TN_dest == evaluate(A_TN, ones(2))
    @test isnothing(evaluate!(A_TN, ones(2), A_TN_dest; sorting=false))
    @test A_TN_dest == evaluate(A_TN, ones(2); sorting=false)
    @test evaluate(A_TN) == [0.0 0.0 0.0; 0.0 0.0 0.0]
    @test A_TN() == [0.0  0.0  0.0; 0.0  0.0  0.0]
    @test (view(A_TN,:,:))() == [0.0 0.0 0.0; 0.0 0.0 0.0]
    t = Taylor1(10)
    @test A_TN([t,t^2]) == [t 2t 3t; t^2 2t^2 3t^2]
    @test view(A_TN, :, :)(ones(2)) == A_TN(ones(2))
    @test view(A_TN, :, 1)(ones(2)) == A_TN[:,1](ones(2))

    @test evaluate(sin(asin(xT+yT)), [1.0,0.5]) == 1.5
    @test evaluate(asin(sin(xT+yT)), [1.0,0.5]) == 1.5
    @test tan(atan(xT+yT)) == xT+yT
    @test atan(tan(xT+yT)) == xT+yT
    @test atan(sin(1+xT+yT), cos(1+xT+yT)) == atan(sin(1+xT+yT)/cos(1+xT+yT))
    @test constant_term(atan(sin(3pi/4+xT+yT), cos(3pi/4+xT+yT))) == 3pi/4
    @test asin(xT+yT) + acos(xT+yT) == pi/2

    @test -sinh(xT+yT) + cosh(xT+yT) == exp(-(xT+yT))
    @test  sinh(xT+yT) + cosh(xT+yT) == exp(xT+yT)
    @test evaluate(- sinh(xT+yT)^2 + cosh(xT+yT)^2 , rand(2)) == 1
    @test evaluate(- sinh(xT+yT)^2 + cosh(xT+yT)^2 , zeros(2)) == 1
    @test tanh(xT + yT + 0im) == -1im * tan((xT+yT)*1im)
    @test cosh(xT+yT) == real(cos(im*(xT+yT)))
    @test sinh(xT+yT) == imag(sin(im*(xT+yT)))

    xx = 1.0*zeroT
    TS.add!(xx, 1.0*xT, 2yT, 1)
    @test xx[1] == HomogeneousPolynomial([1,2])
    TS.add!(xx, 5.0, 0)
    @test xx[0] == HomogeneousPolynomial([5.0])
    TS.add!(xx, -5.0, 1)
    @test xx[1] == zero(xx[1])
    TS.subst!(xx, 1.0*xT, yT, 1)
    @test xx[1] == HomogeneousPolynomial([1,-1])
    TS.subst!(xx, 5.0, 0)
    @test xx[0] == HomogeneousPolynomial([-5.0])
    TS.subst!(xx, -5.0, 1)
    @test xx[1] == zero(xx[end])
    TS.div!(xx, 1.0+xT, 1.0+xT, 0)
    @test xx[0] == HomogeneousPolynomial([1.0])
    TS.pow!(xx, 1.0+xT, xx, 0.5, 1)
    @test xx[1] == HomogeneousPolynomial([0.5,0.0])
    xx = 1.0*zeroT
    TS.pow!(xx, 1.0+xT, xx, 1.5, 0)
    @test xx[0] == HomogeneousPolynomial([1.0])
    TS.pow!(xx, 1.0+xT, xx, 1.5, 1)
    @test xx[1] == HomogeneousPolynomial([1.5,0.0])
    xx = 1.0*zeroT
    TS.pow!(xx, 1.0+xT, xx, 0, 0)
    @test xx[0] == HomogeneousPolynomial([1.0])
    TS.pow!(xx, 1.0+xT, xx, 1, 1)
    @test xx[1] == HomogeneousPolynomial([1.0,0.0])
    xx = 1.0*zeroT
    TS.pow!(xx, 1.0+xT, xx, 2, 0)
    @test xx[0] == HomogeneousPolynomial([1.0])
    TS.pow!(xx, 1.0+xT, xx, 2, 1)
    @test xx[1] == HomogeneousPolynomial([2.0,0.0])
    xx = 1.0*zeroT
    TS.sqrt!(xx, 1.0+xT, zero(xx), 0)
    TS.sqrt!(xx, 1.0+xT, zero(xx), 1)
    @test xx[0] == 1.0
    @test xx[1] == HomogeneousPolynomial([0.5,0.0])
    xx = 1.0*zeroT
    TS.exp!(xx, 1.0*xT, 0)
    TS.exp!(xx, 1.0*xT, 1)
    @test xx[0] == 1.0
    @test xx[1] == HomogeneousPolynomial([1.0,0.0])
    xx = 1.0e-16 + 1.0*zeroT
    TS.expm1!(xx, 1.0e-16 + 1.0*xT, 0)
    TS.expm1!(xx, 1.0e-16 + 1.0*xT, 1)
    @test xx[0] == expm1(1.0e-16)
    @test xx[1] == HomogeneousPolynomial([1.0,0.0])
    xx = 1.0*zeroT
    TS.log!(xx, 1.0+xT, 0)
    TS.log!(xx, 1.0+xT, 1)
    @test xx[0] == 0.0
    @test xx[1] == HomogeneousPolynomial(1.0,1)
    xx = 1.0*zeroT
    TS.log1p!(xx, 0.25+xT, 0)
    TS.log1p!(xx, 0.25+xT, 1)
    @test xx[0] == log1p(0.25)
    @test xx[1] == HomogeneousPolynomial(1/1.25,1)
    xx = 1.0*zeroT
    cxx = zero(xx)
    TS.sincos!(xx, cxx, 1.0*xT, 0)
    TS.sincos!(xx, cxx, 1.0*xT, 1)
    @test xx[0] == 0.0
    @test xx[1] == HomogeneousPolynomial(1.0,1)
    @test cxx[0] == 1.0
    @test cxx[1] == HomogeneousPolynomial(0.0,1)
    xx = 1.0*zeroT
    cxx = zero(xx)
    TS.tan!(xx, 1.0*xT, cxx, 0)
    TS.tan!(xx, 1.0*xT, cxx, 1)
    @test xx[0] == 0.0
    @test xx[1] == HomogeneousPolynomial(1.0,1)
    @test cxx[0] == 0.0
    @test cxx[1] == HomogeneousPolynomial(0.0,1)
    xx = 1.0*zeroT
    cxx = zero(xx)
    TS.asin!(xx, 1.0*xT, cxx, 0)
    TS.asin!(xx, 1.0*xT, cxx, 1)
    @test xx[0] == 0.0
    @test xx[1] == HomogeneousPolynomial(1.0,1)
    @test cxx[0] == 1.0
    @test cxx[1] == HomogeneousPolynomial(0.0,1)
    xx = 1.0*zeroT
    cxx = zero(xx)
    TS.acos!(xx, 1.0*xT, cxx, 0)
    TS.acos!(xx, 1.0*xT, cxx, 1)
    @test xx[0] == acos(0.0)
    @test xx[1] == HomogeneousPolynomial(-1.0,1)
    @test cxx[0] == 1.0
    @test cxx[1] == HomogeneousPolynomial(0.0,1)
    xx = 1.0*zeroT
    cxx = zero(xx)
    TS.atan!(xx, 1.0*xT, cxx, 0)
    TS.atan!(xx, 1.0*xT, cxx, 1)
    @test xx[0] == 0.0
    @test xx[1] == HomogeneousPolynomial(1.0,1)
    @test cxx[0] == 1.0
    @test cxx[1] == HomogeneousPolynomial(0.0,1)
    xx = 1.0*zeroT
    cxx = zero(xx)
    TS.sinhcosh!(xx, cxx, 1.0*xT, 0)
    TS.sinhcosh!(xx, cxx, 1.0*xT, 1)
    @test xx[0] == 0.0
    @test xx[1] == HomogeneousPolynomial(1.0,1)
    @test cxx[0] == 1.0
    @test cxx[1] == HomogeneousPolynomial(0.0,1)
    xx = 1.0*zeroT
    cxx = zero(xx)
    TS.tanh!(xx, 1.0*xT, cxx, 0)
    TS.tanh!(xx, 1.0*xT, cxx, 1)
    @test xx[0] == 0.0
    @test xx[1] == HomogeneousPolynomial(1.0,1)
    @test cxx[0] == 0.0
    @test cxx[1] == HomogeneousPolynomial(0.0,1)

    g1(x, y) = x^3 + 3y^2 - 2x^2 * y - 7x + 2
    g2(x, y) = y + x^2 - x^4
    f1 = g1(xT, yT)
    f2 = g2(xT, yT)
    @test TS.gradient(f1) == [ 3*xT^2-4*xT*yT-TaylorN(7,0), 6*yT-2*xT^2 ]
    @test ∇(f2) == [2*xT - 4*xT^3, TaylorN(1,0)]
    @test TS.jacobian([f1,f2], [2,1]) == TS.jacobian( [g1(xT+2,yT+1), g2(xT+2,yT+1)] )
    jac = Array{Int}(undef, 2, 2)
    TS.jacobian!(jac, [g1(xT+2,yT+1), g2(xT+2,yT+1)])
    @test jac == TS.jacobian( [g1(xT+2,yT+1), g2(xT+2,yT+1)] )
    TS.jacobian!(jac, [f1,f2], [2,1])
    @test jac == TS.jacobian([f1,f2], [2,1])
    @test evaluate.(TS.jacobianmatrix([f1,f2]), Ref([xT+2, yT+1])) ==
        TS.jacobianmatrix( [g1(xT+2,yT+1), g2(xT+2,yT+1)] )
    @test TS.hessian( f1*f2 ) ==
        [differentiate((2,0), f1*f2) differentiate((1,1), (f1*f2));
         differentiate((1,1), f1*f2) differentiate((0,2), (f1*f2))] == [4 -7; -7 0]
    @test TS.hessian( f1*f2, [xT, yT] ) ==
        [differentiate(f1*f2, (2,0)) differentiate((f1*f2), (1,1));
         differentiate(f1*f2, (1,1)) differentiate((f1*f2), (0,2))]
    @test [xT yT]*TS.hessian(f1*f2)*[xT, yT] == [ 2*TaylorN((f1*f2)[2]) ]
    @test TS.hessian(f1^2)/2 == [ [49,0] [0,12] ]
    @test TS.hessian(f1-f2-2*f1*f2) == (TS.hessian(f1-f2-2*f1*f2))'
    @test TS.hessian(f1-f2,[1,-1]) == TS.hessian(g1(xT+1,yT-1)-g2(xT+1,yT-1))
    hes = Array{Int}(undef, 2, 2)
    TS.hessian!(hes, f1*f2)
    @test hes == TS.hessian(f1*f2)
    @test [xT yT]*hes*[xT, yT] == [ 2*TaylorN((f1*f2)[2]) ]
    TS.hessian!(hes, f1^2)
    @test hes/2 == [ [49,0] [0,12] ]
    TS.hessian!(hes, f1-f2-2*f1*f2)
    @test hes == hes'
    hes1 = Array{Int}(undef, 2, 2)
    TS.hessian!(hes1, f1-f2,[1,-1])
    TS.hessian!(hes, g1(xT+1,yT-1)-g2(xT+1,yT-1))
    @test hes1 == hes
    @test TS.hessianmatrix( f1*f2 )() == TS.hessian( f1*f2 )
    @test TS.hessianmatrix( f1*f2 ) == TS.hessian( f1*f2, [xT, yT] )
    @test ([xT yT]*TS.hessianmatrix(f1*f2)*[xT, yT])[1][2] == 2*TaylorN((f1*f2)[2])
    @test constant_term.(TS.hessianmatrix(f1^2)/2) == TS.hessian(f1^2)/2
    @test TS.hessianmatrix(f1-f2-2*f1*f2) == (TS.hessianmatrix(f1-f2-2*f1*f2))'
    @test evaluate.(TS.hessianmatrix(f1-f2), Ref([xT+1,yT-1])) ==
          TS.hessianmatrix(g1(xT+1,yT-1)-g2(xT+1,yT-1))

    use_show_default(true)
    aa = sqrt(2) * xH
    ab = sqrt(2) * TaylorN(2, order=1)
    @test string(aa) ==
        "HomogeneousPolynomial{Float64}([1.4142135623730951, 0.0], 1)"
    @test string(ab) ==
        "TaylorN{Float64}(HomogeneousPolynomial{Float64}" *
        "[HomogeneousPolynomial{Float64}([0.0], 0), " *
        "HomogeneousPolynomial{Float64}([0.0, 1.4142135623730951], 1)])"
    @test string([aa, aa]) ==
        "HomogeneousPolynomial{Float64}[HomogeneousPolynomial{Float64}" *
        "([1.4142135623730951, 0.0], 1), HomogeneousPolynomial{Float64}" *
        "([1.4142135623730951, 0.0], 1)]"
    @test string([ab, ab]) == "TaylorN{Float64}[TaylorN{Float64}" *
        "(HomogeneousPolynomial{Float64}[HomogeneousPolynomial{Float64}([0.0], 0), " *
        "HomogeneousPolynomial{Float64}([0.0, 1.4142135623730951], 1)]), " *
        "TaylorN{Float64}(HomogeneousPolynomial{Float64}[HomogeneousPolynomial{Float64}" *
        "([0.0], 0), HomogeneousPolynomial{Float64}([0.0, 1.4142135623730951], 1)])]"
    use_show_default(false)
    @test string(aa) == " 1.4142135623730951 x₁"
    @test string(ab) == " 1.4142135623730951 x₂ + 𝒪(‖x‖²)"
    displayBigO(false)
    @test string(-xH) == " - 1 x₁"
    @test string(xT^2) == " 1 x₁²"
    @test string(1im*yT) == " ( 0 + 1im ) x₂"
    @test string(xT-im*yT) == " ( 1 + 0im ) x₁ - ( 0 + 1im ) x₂"
    @test string([ab, ab]) ==
        "TaylorN{Float64}[ 1.4142135623730951 x₂,  1.4142135623730951 x₂]"
    displayBigO(true)
    @test string(-xH) == " - 1 x₁"
    @test string(xT^2) == " 1 x₁² + 𝒪(‖x‖¹⁸)"
    @test string(1im*yT) == " ( 0 + 1im ) x₂ + 𝒪(‖x‖¹⁸)"
    @test string(xT-im*yT) == " ( 1 + 0im ) x₁ - ( 0 + 1im ) x₂ + 𝒪(‖x‖¹⁸)"

    @test_throws DomainError abs(xT)
    @test_throws AssertionError 1/x
    @test_throws AssertionError zero(x)/zero(x)
    @test_throws DomainError sqrt(x)
    @test_throws AssertionError x^(-2)
    @test_throws DomainError log(x)
    @test_throws DomainError log1p(-2+x)
    @test_throws AssertionError cos(x)/sin(y)
    @test_throws BoundsErrorLight xH[20]
    @test_throws BoundsErrorLight xT[20]

    a = 3x + 4y +6x^2 + 8x*y
    @test typeof( norm(x) ) == Float64
    @test norm(x) > 0
    @test norm(a) == norm([3,4,6,8.0])
    @test norm(a, 4) == sum([3,4,6,8.0].^4)^(1/4.)
    @test norm(a, Inf) == 8.0
    @test norm((3.0 + 4im)*x) == abs(3.0 + 4im)

    @test TS.rtoldefault(TaylorN{Int}) == 0
    @test TS.rtoldefault(TaylorN{Float64}) == sqrt(eps(Float64))
    @test TS.rtoldefault(TaylorN{BigFloat}) == sqrt(eps(BigFloat))
    @test TS.real(TaylorN{Float64}) == TaylorN{Float64}
    @test TS.real(TaylorN{Complex{Float64}}) == TaylorN{Float64}
    @test isfinite(a)
    @test a[0] ≈ a[0]
    @test a[1] ≈ a[1]
    @test a[2] ≈ a[2]
    @test a[3] ≈ a[3]
    @test a ≈ a
    @test a .≈ a
    b = deepcopy(a)
    b[2][3] = Inf
    @test !isfinite(b)
    b[2][3] = NaN
    @test !isfinite(b)
    b[2][3] = a[2][3]+eps()
    @test isapprox(a[2], b[2], rtol=eps())
    @test a ≈ b
    b[2][2] = a[2][2]+sqrt(eps())
    @test a[2] ≈ b[2]
    @test a ≈ b

    f11(a,b) = (a+b)^a - cos(a*b)*b
    f22(a) = (a[1] + a[2])^a[1] - cos(a[1]*a[2])*a[2]
    @test taylor_expand(f11, 1.0,2.0) == taylor_expand(f22, [1,2.0])
    @test evaluate(taylor_expand(x->x[1] + x[2], [1,2])) == 3.0
    f33(x,y) = 3x+y
    @test eltype(taylor_expand(f33,1,1)) == TaylorN{eltype(1)}
    @test TS.numtype(taylor_expand(f33,1,1)) == eltype(1)
    x,y = variables()
    xysq = x^2 + y^2
    update!(xysq,[1.0,-2.0])
    @test xysq == (x+1.0)^2 + (y-2.0)^2
    update!(xysq,[-1,2])
    @test xysq == x^2 + y^2

    #test function-like behavior for TaylorN
    @test exy() == 1
    @test exy([0.1im,0.01im]) == exp(0.11im)
    @test isapprox(exy([1,1]), eeuler^2)
    @test sin(asin(xT+yT))([1.0,0.5]) == 1.5
    @test asin(sin(xT+yT))([1.0,0.5]) == 1.5
    @test ( -sinh(xT+yT)^2 + cosh(xT+yT)^2 )(rand(2)) == 1
    @test ( -sinh(xT+yT)^2 + cosh(xT+yT)^2 )(zeros(2)) == 1
    #number of variables changed to 4...
    dx = variables!("x", numvars=4, order=10, nowarn=true)
    P = sin.(dx)
    v = [1.0,2,3,4]
    for i in 1:4
        @test P[i](v) == evaluate(P[i], v)
    end
    @test P.(fill(v, 4)) == fill(P(v), 4)
    F(x) = [sin(sin(x[4]+x[3])), sin(cos(x[3]-x[2])), cos(sin(x[1]^2+x[2]^2)), cos(cos(x[2]*x[3]))]
    Q = F(v+dx)
    @test Q.( fill(v, 4) ) == fill(Q(v), 4)
    vr = map(x->rand(4), 1:4)
    @test Q.(vr) == map(x->Q(x), vr)
    for i in 1:4
        @test P[i]() == evaluate(P[i])
        @test Q[i]() == evaluate(Q[i])
    end
    @test P() == evaluate.(P)
    @test P() == evaluate(P)
    @test Q() == evaluate.(Q)
    @test Q() == evaluate(Q)
    @test Q[1:3]() == evaluate(Q[1:3])

    dx = variables!("x", numvars=4, order=10, nowarn=true)
    for i in 1:4
        @test deg2rad(180+dx[i]) == pi + deg2rad(1.0)dx[i]
        @test rad2deg(pi+dx[i]) == 180.0+rad2deg(1.0)dx[i]
    end
    p = sin(exp(dx[1]*dx[2])+dx[3]*dx[2])/(1.0+dx[4]^2)
    q = zero(p)
    TS.deg2rad!(q, p, 0)
    @test q[0] == p[0]*(pi/180)
    # TS.deg2rad!.(q, p, [1,3,5])
    # for i in [0,1,3,5]
    #     @test q[i] == p[i]*(pi/180)
    # end
    TS.rad2deg!(q, p, 0)
    @test q[0] == p[0]*(180/pi)
    # TS.rad2deg!.(q, p, [1,3,5])
    # for i in [0,1,3,5]
    #     @test q[i] == p[i]*(180/pi)
    # end
    xT = 5+TaylorN(Int, 1, order=10)
    yT = TaylorN(2, order=10)
    TS.deg2rad!(yT, xT, 0)
    @test yT[0] == xT[0]*(pi/180)
    TS.rad2deg!(yT, xT, 0)
    @test yT[0] == xT[0]*(180/pi)
    # Lexicographic tests with 4 vars
    @test 1 > dx[1] > dx[2] > dx[3] > dx[4]
    @test dx[4]^2 < dx[3]*dx[4] < dx[3]^2 < dx[2]*dx[4] < dx[2]*dx[3] < dx[2]^2 < dx[1]*dx[4] < dx[1]*dx[3] < dx[1]*dx[2] < dx[1]^2

    @testset "Test Base.float overloads for HomogeneousPolynomial and TaylorN" begin
        @test float(HomogeneousPolynomial(-7, 2)) == HomogeneousPolynomial(-7.0, 2)
        @test float(HomogeneousPolynomial(1+im, 2)) == HomogeneousPolynomial(float(1+im), 2)
        @test float(TaylorN(Int, 2)) == TaylorN(2)
        @test float(TaylorN(Complex{Rational}, 2)) == TaylorN(float(Complex{Rational}), 2)
        @test float(HomogeneousPolynomial{Complex{Int}}) == float(HomogeneousPolynomial{Complex{Float64}})
        @test float(TaylorN{Complex{Rational}}) == float(TaylorN{Complex{Float64}})
    end

    @testset "Test evaluate! method for arrays of TaylorN" begin
        x = variables!("x", order=2, numvars=4, nowarn=true)
        function radntn!(y)
            for k in eachindex(y)
                for l in eachindex(y[k])
                    y[k][l] = randn()
                end
            end
            nothing
        end
        y = zero(x[1])
        radntn!(y)
        n = 10
        v = [zero(x[1]) for _ in 1:n]
        r = [zero(x[1]) for _ in 1:n] # output vector
        radntn!.(v)
        x1 = randn(4) .+ x
        x1_tuple = (x1...,)
        valscache = [zero(val) for val in x1_tuple]
        aux = zero(r[1])
        # warmup
        evaluate!(v, x1_tuple, r)
        evaluate!(v, x1_tuple, r, valscache, aux)
        # call twice to make sure `r` is reset on second call
        evaluate!(v, x1_tuple, r)
        @test (@allocated evaluate!(v, x1_tuple, r, valscache, aux)) == 0
        r2 = evaluate(v, x1)
        @test r2 == evaluate.(v, Ref(x1))
        @test r2 == evaluate(v, x1_tuple)
        @test r == r2
        @test iszero(norm(r-r2, Inf))
        evaluate!(v, x1_tuple, r, valscache, aux; sorting=true)
        @test r == evaluate(v, x1; sorting=true)
        @test_throws DimensionMismatch evaluate!(v[1], (x1[1],), r[1],
            valscache, aux)
        @test_throws DimensionMismatch evaluate!(v, x1_tuple, TaylorN{Float64}[])
        aliased_cache = [zero(val) for val in x1_tuple]
        aliased_cache[1] = x1_tuple[1]
        @test_throws ArgumentError evaluate!(v[1], x1_tuple, r[1],
            aliased_cache, aux)
        @test_throws ArgumentError evaluate!(v[1], x1_tuple, v[1],
            valscache, aux)

    end

end

@testset "Shared pre-allocated evaluation auxiliaries" begin
    sp = JetSpace(order=2, variables=[:u, :v])
    u, v = variables(sp)
    src = [u + v^2, 2u - v]
    vals = (1 + u, 2 + v)
    valscache = [zero(u), zero(v)]
    aux = zero(u)
    dest = [one(u), one(v)]

    for sorting in (false, true)
        @test isnothing(evaluate!(src, vals, dest, valscache, aux; sorting))
        @test dest == evaluate(src, vals; sorting)
        # Repeated calls and array views reuse the same auxiliaries.
        @test isnothing(evaluate!(view(src, :), vals, view(dest, :),
            valscache, aux; sorting))
        @test dest == evaluate(view(src, :), vals; sorting)
        before = deepcopy(dest)
        @test_throws DimensionMismatch evaluate!(src, vals, dest,
            valscache[1:1], aux; sorting)
        @test_throws ArgumentError evaluate!(src, vals, dest,
            [valscache[1], valscache[1]], aux; sorting)
        @test_throws ArgumentError evaluate!(src, vals, dest,
            [vals[2], valscache[2]], aux; sorting)
        @test_throws ArgumentError evaluate!(src, vals, dest,
            valscache, vals[1]; sorting)
        @test_throws DimensionMismatch evaluate!(src, vals, dest,
            valscache, TaylorN(sp, 0.0, 1); sorting)
        @test dest == before

        # An invalid later element must be detected before the first is changed.
        bad_dest = [one(u), TaylorN(sp, 1.0, 1)]
        @test_throws DimensionMismatch evaluate!(src, vals, bad_dest,
            valscache, aux; sorting)
        @test bad_dest[1] == one(u)
        bad_dest = [one(u), vals[1]]
        @test_throws ArgumentError evaluate!(src, vals, bad_dest,
            valscache, aux; sorting)
        @test bad_dest[1] == one(u)
        bad_src = [src[1], valscache[1]]
        @test_throws ArgumentError evaluate!(bad_src, vals, dest,
            valscache, aux; sorting)
        @test dest == before
    end
    @test isnothing(evaluate!(TaylorN{Float64}[], vals, TaylorN{Float64}[],
        valscache, aux))
end

@testset "Integrate for several variables" begin

    t, x, y = variables!("t x y", nowarn=true)

    @test integrate(t, 1) == 0.5*t^2
    @test integrate(t, 2) == t * x
    @test integrate(t, 3) == t * y
    @test integrate(x, 1) == t * x
    @test integrate(x, 2) == 0.5*x^2
    @test integrate(y, 2) == x * y

end

@testset "Consistency of coeff_table" begin
    order = 20
    x, y, z, w = variables!(Int128, "x y z w", numvars=4, order=2order, nowarn=true)
    sp = x.space
    ctab = deepcopy(sp.coeff_table);

    function fun(degree::Int)
        s = x + y + z + w + 1
        return s^degree
    end

    function diffs1(f)
        f1 = differentiate(f, 1)
        f2 = differentiate(f, 2)
        f3 = differentiate(f, 3)
        f4 = differentiate(f, 4)
        return f1 + f2 + f3 + f4
    end

    function diffs2(f)
        vder = zeros(typeof(f), get_numvars())
        Threads.@threads for i = 1:get_numvars()
            vder[i] = differentiate(f, i)
        end
        return sum(vder)
    end

    f = fun(order);
    df_exact = 4*order*fun(order-1);

    df1 = diffs1(f);
    @test ctab == sp.coeff_table
    @test df1 == df_exact

    df2 = diffs2(f);
    @test ctab == sp.coeff_table
    @test df1 == df_exact

    function integ1(f)
        f1 = integrate(f, 1)
        f2 = integrate(f, 2)
        f3 = integrate(f, 3)
        f4 = integrate(f, 4)
        return f1 + f2 + f3 + f4
    end

    function integ2(f)
        T = typeof(integrate(f, 1))
        vinteg = zeros(T, get_numvars())
        Threads.@threads for i = 1:get_numvars()
            vinteg[i] = integrate(f, i)
        end
        return sum(vinteg)
    end

    ii1 = integ1(f);
    ii2 = integ2(f);
    @test ctab == sp.coeff_table
    @test ii1 == ii2

    function ev1(f)
        f1 = f(1, 1.0)
        f2 = f(2, 1.0)
        f3 = f(3, 1.0)
        f4 = f(4, 1.0)
        return f1 + f2 + f3 + f4
    end

    function ev2(f)
        T = typeof(evaluate(f, 1, 1.0))
        veval = zeros(T, get_numvars())
        Threads.@threads for i = 1:get_numvars()
            veval[i] = evaluate(f, i, 1.0)
        end
        return sum(veval)
    end

    ee1 = ev1(f);
    ee2 = ev2(f);
    @test ctab == sp.coeff_table
    @test ee1 == ee2

end
