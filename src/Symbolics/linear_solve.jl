"""
Raised when Bareiss elimination is abandoned because its intermediate polynomials grew past
what is workable.

Elimination over the polynomial ring is exact, so a size limit is the only way the solve gives
up. A dense system in many symbolic atoms, such as the harmonic equations of a van der Pol
oscillator expanded in three harmonics, grows combinatorially even though nothing has gone
wrong. Symbolic LU is no refuge on exactly these systems, since it grows nested fractions
instead. This propagates to the caller, letting one that has a cheaper route
(`add_jacobian!` evaluates the Jacobian implicitly) take it.
"""
struct BareissTooLarge <: Exception
    message::String
end

function Base.showerror(io::IO, error::BareissTooLarge)
    return print(io, error.message)
end

"""
Largest number of monomials an intermediate Bareiss entry may reach before the solve gives
up with a [`BareissTooLarge`](@ref).

The systems this solve handles well stay far below the budget: 10 monomials for a Duffing
oscillator, 28 for a parametron, 344 for a van der Pol with two harmonics.
"""
const BAREISS_TERM_BUDGET = 2_000

"""
Ceiling on the monomial count a single polynomial product may be predicted to reach.

The size checks on finished entries are not enough on their own: one multiplication of two
wide polynomials can exhaust memory before its result can be measured. The number of terms
in a product is at most the product of the factors' term counts, so that bound is checked
before multiplying. It is deliberately far looser than [`BAREISS_TERM_BUDGET`](@ref),
because the bound is pessimistic and systems that solve fine reach it: a van der Pol with
two harmonics multiplies 344-term entries, predicting over a hundred thousand terms for a
result that is much smaller.
"""
const BAREISS_PRODUCT_BUDGET = 4_000_000

"""
    fraction_free_linear_solve(equations, variables)

Solve a square symbolic linear system using pivoted Bareiss–Jordan elimination.

The coefficients are read into a sparse multivariate polynomial ring over ``ℤ`` after
clearing row denominators (see [`RingAtoms`](@ref)). Bareiss elimination then performs only
exact polynomial divisions and produces one determinant denominator per solution, instead of
the nested fractions produced by symbolic LU. Every division is exact, since the ring is an
integral domain, so the solve succeeds on any nonsingular system and only gives up on size
(see [`BareissTooLarge`](@ref)).

The system is first split into independent subsystems (see [`system_blocks`](@ref)) and each
is eliminated on its own: for a harmonic ansatz that is `n` separate `2 × 2` solves instead
of one `2n × 2n`.
"""
function fraction_free_linear_solve(equations, variables)
    coefficients, offsets, islinear = Symbolics.linear_expansion(equations, variables)
    islinear || throw(ArgumentError("the equation system is not linear in the variables"))

    rows, columns = size(coefficients)
    rows == columns == length(offsets) ||
        throw(DimensionMismatch("fraction-free linear solve requires a square system"))

    right_hand_side = -offsets
    solution = Vector{Num}(undef, rows)
    for (block_rows, block_columns) in system_blocks(coefficients)
        solution[block_columns] = bareiss_solve(
            coefficients[block_rows, block_columns], right_hand_side[block_rows]
        )
    end
    return solution
end

"""
    solve_linear_system(equations, variables)

Solve the linear system `equations` for `variables`, the kernel behind every `rearrange!`.

The solve is [`fraction_free_linear_solve`](@ref). SymbolicUtils 4 leaves
`cos(x)^2 + sin(x)^2` standing, and these solutions carry the coefficient determinant in
their denominator, so the Pythagorean identity is collapsed in both numerator and
denominator. Without it the expressions grow every time a system is rearranged.
"""
function solve_linear_system(equations, variables)
    solution = fraction_free_linear_solve(equations, variables)
    return reduce_denominator.(collapse_pythagorean.(solution))
end

"Is `entry` zero on its face, so the row and column it joins are unrelated?"
is_structural_zero(entry::Num) = is_structural_zero(unwrap(entry))
is_structural_zero(entry::SymbolicNode) = isequal(entry, SYMBOLIC_ZERO)

"""
Split a system into the independent subsystems its sparsity pattern allows.

The coefficient matrix of an `n`-harmonic ansatz is `n` uncoupled `2×2` blocks. Solving it
whole is worse than wasteful: a Bareiss entry carries the determinant of everything
eliminated so far, so the solution comes out over the determinant of the full matrix rather
than the one block determinant that survives.

Blocks are the connected components of the bipartite graph joining row `r` to column `c`
where the coefficient is not [`is_structural_zero`](@ref). Returns `(rows, columns)` index
pairs. A system with one component, or with an unbalanced one (structurally singular, left
to the elimination to reject), is returned whole as a single block.
"""
function system_blocks(coefficients::AbstractMatrix)
    n = size(coefficients, 1)
    n <= 1 && return [(collect(1:n), collect(1:n))]
    parent = collect(1:(2n))
    for column in 1:n, row in 1:n
        is_structural_zero(coefficients[row, column]) && continue
        row_root = union_find_root!(parent, row)
        column_root = union_find_root!(parent, n + column)
        row_root == column_root || (parent[row_root] = column_root)
    end

    block_of_root = Dict{Int,Int}()
    block_rows = Vector{Int}[]
    for row in 1:n
        block = get!(block_of_root, union_find_root!(parent, row)) do
            push!(block_rows, Int[])
            return length(block_rows)
        end
        push!(block_rows[block], row)
    end
    length(block_rows) > 1 || return [(collect(1:n), collect(1:n))]

    block_columns = [Int[] for _ in block_rows]
    for column in 1:n
        block = get(block_of_root, union_find_root!(parent, n + column), 0)
        iszero(block) && return [(collect(1:n), collect(1:n))]
        push!(block_columns[block], column)
    end
    for i in eachindex(block_rows, block_columns)
        length(block_rows[i]) == length(block_columns[i]) ||
            return [(collect(1:n), collect(1:n))]
    end

    return collect(zip(block_rows, block_columns))
end

"Root of `index` in the union-find forest `parent`, compressing the path on the way."
function union_find_root!(parent::Vector{Int}, index::Int)
    root = index
    while parent[root] != root
        root = parent[root]
    end
    while parent[index] != root
        parent[index], index = root, parent[index]
    end
    return root
end

"""
The symbolic atoms of a linear system, the generators of the polynomial ring it is solved in.

Every subexpression that is not a sum, a product, a non-negative integer power or an exact
rational constant becomes an atom: symbols, `cos(ωt)`, `exp(x)`, `1/x`, but also floating
point, irrational and complex constants. Keeping inexact constants symbolic leaves the ring
exact; they are put back when the solution is read out.
"""
struct RingAtoms
    index::Dict{SymbolicNode,Int}
    atoms::Vector{SymbolicNode}
end
RingAtoms() = RingAtoms(Dict{SymbolicNode,Int}(), SymbolicNode[])

"Is the constant `value` an exact rational the coefficient field holds?"
is_ring_coefficient(value::Union{Integer,Rational}) = true
is_ring_coefficient(value::Number) = false

"Is the node `exponent` a non-negative integer constant the polynomial ring can raise to?"
function is_ring_exponent(exponent::SymbolicNode)
    isconst(exponent) || return false
    v = unwrap_const(exponent)
    return (v isa Int && v >= 0) || (v isa BigInt && v >= 0) || (v isa Bool)
end

"Is `x` a constant the ring represents, rather than an atom?"
function is_ring_constant(x::SymbolicNode)
    isconst(x) || return false
    v = unwrap_const(x)
    return v isa Int ||
           v isa Rational{Int} ||
           v isa BigInt ||
           v isa Rational{BigInt} ||
           v isa Bool
end

"Record the atoms of `x` in `atoms`, in order of first appearance."
function collect_atoms!(atoms::RingAtoms, x::SymbolicNode)
    is_ring_constant(x) && return atoms
    @match x begin
        BSImpl.AddMul(;) => for argument in arguments(x)
            collect_atoms!(atoms, argument)
        end
        BSImpl.Term(; f, args) && if f === (^) && is_ring_exponent(args[2])
        end => collect_atoms!(atoms, args[1])
        _ => get!(atoms.index, x) do
            push!(atoms.atoms, x)
            return length(atoms.atoms)
        end
    end
    return atoms
end
collect_atoms!(atoms::RingAtoms, x::Num) = collect_atoms!(atoms, unwrap(x))

"The non-negative integer constant `x` as an exponent of the polynomial ring."
ring_exponent(x::SymbolicNode) = with_exact(Int, x)

# --------------------------------------------------------------------------
# Sparse multivariate polynomials over Z[x_1, ..., x_m] in descending deglex
# --------------------------------------------------------------------------

"""
A sparse multivariate polynomial over `Z[x_1, ..., x_m]` with terms stored in strictly
descending degree-lexicographic (`deglex`) order.

Exponents are packed column-major into a flat `Vector{UInt16}` of length `nvars * nterms`
paired with total degrees `degs` and nonzero integer coefficients `coeffs`.
"""
struct SparsePoly{C<:Integer}
    nvars::Int
    exps::Vector{UInt16}
    degs::Vector{UInt32}
    coeffs::Vector{C}
end

Base.length(p::SparsePoly) = length(p.coeffs)
Base.iszero(p::SparsePoly) = isempty(p.coeffs)
leading_coefficient(p::SparsePoly) = p.coeffs[1]
function is_poly_one(p::SparsePoly)
    return length(p.coeffs) == 1 && iszero(p.degs[1]) && isone(p.coeffs[1])
end

function poly_zero(::Type{C}, nvars::Int) where {C<:Integer}
    return SparsePoly{C}(nvars, UInt16[], UInt32[], C[])
end

function poly_const(::Type{C}, nvars::Int, c::C) where {C<:Integer}
    iszero(c) && return poly_zero(C, nvars)
    return SparsePoly{C}(nvars, zeros(UInt16, nvars), UInt32[0], C[c])
end

function poly_var(::Type{C}, nvars::Int, idx::Int) where {C<:Integer}
    exps = zeros(UInt16, nvars)
    exps[idx] = 0x0001
    return SparsePoly{C}(nvars, exps, UInt32[1], C[one(C)])
end

@inline _iadd(a::Int128, b::Int128) = Base.checked_add(a, b)
@inline _isub(a::Int128, b::Int128) = Base.checked_sub(a, b)
@inline _imul(a::Int128, b::Int128) = Base.checked_mul(a, b)
@inline _ineg(a::Int128) = Base.checked_neg(a)
@inline _iadd(a::BigInt, b::BigInt) = a + b
@inline _isub(a::BigInt, b::BigInt) = a - b
@inline _imul(a::BigInt, b::BigInt) = a * b
@inline _ineg(a::BigInt) = -a

function _ilcm(a::C, b::C) where {C<:Integer}
    (iszero(a) || iszero(b)) && return zero(C)
    g = gcd(a, b)
    return abs(_imul(div(a, g), b))
end

function _ipow(base::C, k::Int) where {C<:Integer}
    k == 0 && return one(C)
    k == 1 && return base
    res = one(C)
    b = base
    e = k
    while e > 0
        isodd(e) && (res = _imul(res, b))
        e >>= 1
        e > 0 && (b = _imul(b, b))
    end
    return res
end

@inline function _cmp_monomial(
    e1::Vector{UInt16},
    off1::Int,
    d1::UInt32,
    e2::Vector{UInt16},
    off2::Int,
    d2::UInt32,
    m::Int,
)
    d1 != d2 && return d1 > d2 ? 1 : -1
    @inbounds for k in 1:m
        v1 = e1[off1 + k]
        v2 = e2[off2 + k]
        v1 != v2 && return v1 > v2 ? 1 : -1
    end
    return 0
end

@inline function _hash_monomial(e::Vector{UInt16}, off::Int, m::Int)
    h = 0xcbf29ce484222325
    @inbounds for k in 1:m
        h = xor(h, UInt64(e[off + k])) * 0x00000100000001b3
    end
    return h
end

@inline function _eq_monomial(
    e1::Vector{UInt16}, off1::Int, e2::Vector{UInt16}, off2::Int, m::Int
)
    @inbounds for k in 1:m
        e1[off1 + k] == e2[off2 + k] || return false
    end
    return true
end

function poly_neg(p::SparsePoly{C}) where {C<:Integer}
    iszero(p) && return p
    cs = Vector{C}(undef, length(p.coeffs))
    @inbounds for i in eachindex(cs, p.coeffs)
        cs[i] = _ineg(p.coeffs[i])
    end
    return SparsePoly{C}(p.nvars, copy(p.exps), copy(p.degs), cs)
end

function poly_scale(p::SparsePoly{C}, s::C) where {C<:Integer}
    iszero(s) && return poly_zero(C, p.nvars)
    isone(s) && return p
    iszero(p) && return p
    cs = Vector{C}(undef, length(p.coeffs))
    @inbounds for i in eachindex(cs, p.coeffs)
        cs[i] = _imul(p.coeffs[i], s)
    end
    return SparsePoly{C}(p.nvars, copy(p.exps), copy(p.degs), cs)
end

function poly_div_scalar(p::SparsePoly{C}, s::C) where {C<:Integer}
    isone(s) && return p
    iszero(p) && return p
    cs = Vector{C}(undef, length(p.coeffs))
    @inbounds for i in eachindex(cs, p.coeffs)
        cs[i] = div(p.coeffs[i], s)
    end
    return SparsePoly{C}(p.nvars, copy(p.exps), copy(p.degs), cs)
end

function poly_content(p::SparsePoly{C}) where {C<:Integer}
    g = zero(C)
    @inbounds for c in p.coeffs
        g = gcd(g, c)
        isone(g) && return g
    end
    return abs(g)
end

function _poly_merge(a::SparsePoly{C}, b::SparsePoly{C}, subtract::Bool) where {C<:Integer}
    iszero(b) && return a
    if iszero(a)
        return subtract ? poly_neg(b) : b
    end
    m = a.nvars
    la, lb = length(a), length(b)
    cap = la + lb
    exps = Vector{UInt16}(undef, m * cap)
    degs = Vector{UInt32}(undef, cap)
    coeffs = Vector{C}(undef, cap)
    ia, ib, out = 1, 1, 0
    @inbounds while ia <= la && ib <= lb
        offa = (ia - 1) * m
        offb = (ib - 1) * m
        cmp = _cmp_monomial(a.exps, offa, a.degs[ia], b.exps, offb, b.degs[ib], m)
        if cmp > 0
            out += 1
            offo = (out - 1) * m
            for k in 1:m
                exps[offo + k] = a.exps[offa + k]
            end
            degs[out] = a.degs[ia]
            coeffs[out] = a.coeffs[ia]
            ia += 1
        elseif cmp < 0
            out += 1
            offo = (out - 1) * m
            for k in 1:m
                exps[offo + k] = b.exps[offb + k]
            end
            degs[out] = b.degs[ib]
            coeffs[out] = subtract ? _ineg(b.coeffs[ib]) : b.coeffs[ib]
            ib += 1
        else
            c = if subtract
                _isub(a.coeffs[ia], b.coeffs[ib])
            else
                _iadd(a.coeffs[ia], b.coeffs[ib])
            end
            if !iszero(c)
                out += 1
                offo = (out - 1) * m
                for k in 1:m
                    exps[offo + k] = a.exps[offa + k]
                end
                degs[out] = a.degs[ia]
                coeffs[out] = c
            end
            ia += 1
            ib += 1
        end
    end
    @inbounds while ia <= la
        out += 1
        offa = (ia - 1) * m
        offo = (out - 1) * m
        for k in 1:m
            exps[offo + k] = a.exps[offa + k]
        end
        degs[out] = a.degs[ia]
        coeffs[out] = a.coeffs[ia]
        ia += 1
    end
    @inbounds while ib <= lb
        out += 1
        offb = (ib - 1) * m
        offo = (out - 1) * m
        for k in 1:m
            exps[offo + k] = b.exps[offb + k]
        end
        degs[out] = b.degs[ib]
        coeffs[out] = subtract ? _ineg(b.coeffs[ib]) : b.coeffs[ib]
        ib += 1
    end
    resize!(exps, m * out)
    resize!(degs, out)
    resize!(coeffs, out)
    return SparsePoly{C}(m, exps, degs, coeffs)
end

poly_add(a::SparsePoly{C}, b::SparsePoly{C}) where {C<:Integer} = _poly_merge(a, b, false)
poly_sub(a::SparsePoly{C}, b::SparsePoly{C}) where {C<:Integer} = _poly_merge(a, b, true)

function _poly_mul_monomial(a::SparsePoly{C}, b::SparsePoly{C}, ib::Int) where {C<:Integer}
    m = a.nvars
    la = length(a)
    cb = b.coeffs[ib]
    db = b.degs[ib]
    offb = (ib - 1) * m
    exps = Vector{UInt16}(undef, m * la)
    degs = Vector{UInt32}(undef, la)
    coeffs = Vector{C}(undef, la)
    @inbounds for ia in 1:la
        offa = (ia - 1) * m
        for k in 1:m
            exps[offa + k] = a.exps[offa + k] + b.exps[offb + k]
        end
        degs[ia] = a.degs[ia] + db
        coeffs[ia] = _imul(a.coeffs[ia], cb)
    end
    return SparsePoly{C}(m, exps, degs, coeffs)
end

function poly_mul(a::SparsePoly{C}, b::SparsePoly{C}) where {C<:Integer}
    (iszero(a) || iszero(b)) && return poly_zero(C, a.nvars)
    la, lb = length(a), length(b)
    lb == 1 && return _poly_mul_monomial(a, b, 1)
    la == 1 && return _poly_mul_monomial(b, a, 1)

    m = a.nvars
    # Open-addressed hash accumulator keyed by monomial exponents
    init_est = min(la * lb, max(16, 4 * (la + lb)))
    cap = nextpow(2, max(16, 2 * init_est))
    mask = UInt64(cap - 1)
    slots = zeros(Int, cap)
    hashes = Vector{UInt64}(undef, cap)

    acc_exps = UInt16[]
    acc_degs = UInt32[]
    acc_coeffs = C[]
    sizehint!(acc_exps, m * init_est)
    sizehint!(acc_degs, init_est)
    sizehint!(acc_coeffs, init_est)
    tmp = Vector{UInt16}(undef, m)
    n_unique = 0

    @inbounds for ia in 1:la
        ca = a.coeffs[ia]
        da = a.degs[ia]
        offa = (ia - 1) * m
        for ib in 1:lb
            c_prod = _imul(ca, b.coeffs[ib])
            d_prod = da + b.degs[ib]
            offb = (ib - 1) * m
            h = 0xcbf29ce484222325
            for k in 1:m
                ek = a.exps[offa + k] + b.exps[offb + k]
                tmp[k] = ek
                h = xor(h, UInt64(ek)) * 0x00000100000001b3
            end

            pos = Int(h & mask) + 1
            while true
                idx = slots[pos]
                if idx == 0
                    # Insert new monomial
                    n_unique += 1
                    append!(acc_exps, tmp)
                    push!(acc_degs, d_prod)
                    push!(acc_coeffs, c_prod)
                    slots[pos] = n_unique
                    hashes[pos] = h
                    if 2 * n_unique >= cap
                        # Rehash
                        cap *= 2
                        mask = UInt64(cap - 1)
                        new_slots = zeros(Int, cap)
                        new_hashes = Vector{UInt64}(undef, cap)
                        for s in eachindex(slots)
                            old_idx = slots[s]
                            old_idx == 0 && continue
                            oh = hashes[s]
                            np = Int(oh & mask) + 1
                            while new_slots[np] != 0
                                np = (np & (cap - 1)) + 1
                            end
                            new_slots[np] = old_idx
                            new_hashes[np] = oh
                        end
                        slots = new_slots
                        hashes = new_hashes
                    end
                    break
                elseif hashes[pos] == h &&
                    acc_degs[idx] == d_prod &&
                    _eq_monomial(acc_exps, (idx - 1) * m, tmp, 0, m)
                    acc_coeffs[idx] = _iadd(acc_coeffs[idx], c_prod)
                    break
                end
                pos = (pos & (cap - 1)) + 1
            end
        end
    end

    # Collect nonzero terms and sort in descending deglex order
    order = Int[]
    sizehint!(order, n_unique)
    @inbounds for idx in 1:n_unique
        iszero(acc_coeffs[idx]) || push!(order, idx)
    end
    isempty(order) && return poly_zero(C, m)

    sort!(
        order;
        lt=(i, j) ->
            _cmp_monomial(
                acc_exps, (i - 1) * m, acc_degs[i], acc_exps, (j - 1) * m, acc_degs[j], m
            ) > 0,
    )

    nout = length(order)
    out_exps = Vector{UInt16}(undef, m * nout)
    out_degs = Vector{UInt32}(undef, nout)
    out_coeffs = Vector{C}(undef, nout)
    @inbounds for (oi, idx) in enumerate(order)
        off_src = (idx - 1) * m
        off_dst = (oi - 1) * m
        for k in 1:m
            out_exps[off_dst + k] = acc_exps[off_src + k]
        end
        out_degs[oi] = acc_degs[idx]
        out_coeffs[oi] = acc_coeffs[idx]
    end
    return SparsePoly{C}(m, out_exps, out_degs, out_coeffs)
end

function poly_pow(p::SparsePoly{C}, k::Int) where {C<:Integer}
    k == 0 && return poly_const(C, p.nvars, one(C))
    k == 1 && return p
    res = poly_const(C, p.nvars, one(C))
    base = p
    e = k
    while e > 0
        isodd(e) && (res = poly_mul(res, base))
        e >>= 1
        e > 0 && (base = poly_mul(base, base))
    end
    return res
end

"""
Compute `rem - c_q * x^{e_q} * den` in a single `O(length(rem) + length(den))` merge pass,
skipping both leading terms (which cancel identically during exact multivariate division).
"""
function _sub_scaled_shifted(
    rem::SparsePoly{C}, den::SparsePoly{C}, c_q::C, e_q::Vector{UInt16}, d_q::UInt32
) where {C<:Integer}
    m = rem.nvars
    lr, ld = length(rem), length(den)
    cap = (lr - 1) + (ld - 1)
    exps = Vector{UInt16}(undef, m * cap)
    degs = Vector{UInt32}(undef, cap)
    coeffs = Vector{C}(undef, cap)
    tmp = Vector{UInt16}(undef, m)

    ir, id, out = 2, 2, 0
    have_shifted = false
    d_shifted = UInt32(0)

    @inbounds while ir <= lr && id <= ld
        if !have_shifted
            offd = (id - 1) * m
            for k in 1:m
                tmp[k] = den.exps[offd + k] + e_q[k]
            end
            d_shifted = den.degs[id] + d_q
            have_shifted = true
        end
        offr = (ir - 1) * m
        cmp = _cmp_monomial(rem.exps, offr, rem.degs[ir], tmp, 0, d_shifted, m)
        if cmp > 0
            out += 1
            offo = (out - 1) * m
            for k in 1:m
                exps[offo + k] = rem.exps[offr + k]
            end
            degs[out] = rem.degs[ir]
            coeffs[out] = rem.coeffs[ir]
            ir += 1
        elseif cmp < 0
            out += 1
            offo = (out - 1) * m
            for k in 1:m
                exps[offo + k] = tmp[k]
            end
            degs[out] = d_shifted
            coeffs[out] = _ineg(_imul(c_q, den.coeffs[id]))
            id += 1
            have_shifted = false
        else
            c = _isub(rem.coeffs[ir], _imul(c_q, den.coeffs[id]))
            if !iszero(c)
                out += 1
                offo = (out - 1) * m
                for k in 1:m
                    exps[offo + k] = rem.exps[offr + k]
                end
                degs[out] = rem.degs[ir]
                coeffs[out] = c
            end
            ir += 1
            id += 1
            have_shifted = false
        end
    end
    @inbounds while ir <= lr
        out += 1
        offr = (ir - 1) * m
        offo = (out - 1) * m
        for k in 1:m
            exps[offo + k] = rem.exps[offr + k]
        end
        degs[out] = rem.degs[ir]
        coeffs[out] = rem.coeffs[ir]
        ir += 1
    end
    @inbounds while id <= ld
        out += 1
        offd = (id - 1) * m
        offo = (out - 1) * m
        for k in 1:m
            exps[offo + k] = den.exps[offd + k] + e_q[k]
        end
        degs[out] = den.degs[id] + d_q
        coeffs[out] = _ineg(_imul(c_q, den.coeffs[id]))
        id += 1
    end
    resize!(exps, m * out)
    resize!(degs, out)
    resize!(coeffs, out)
    return SparsePoly{C}(m, exps, degs, coeffs)
end

"Exact division `num / den` in `Z[x_1, ..., x_m]`, guaranteed exact by Sylvester's identity."
function poly_divexact(num::SparsePoly{C}, den::SparsePoly{C}) where {C<:Integer}
    iszero(num) && return num
    is_poly_one(den) && return num
    m = num.nvars
    if length(den) == 1
        cd = den.coeffs[1]
        dd = den.degs[1]
        ln = length(num)
        exps = Vector{UInt16}(undef, m * ln)
        degs = Vector{UInt32}(undef, ln)
        coeffs = Vector{C}(undef, ln)
        @inbounds for i in 1:ln
            off = (i - 1) * m
            for k in 1:m
                exps[off + k] = num.exps[off + k] - den.exps[k]
            end
            degs[i] = num.degs[i] - dd
            coeffs[i] = div(num.coeffs[i], cd)
        end
        return SparsePoly{C}(m, exps, degs, coeffs)
    end

    q_exps = UInt16[]
    q_degs = UInt32[]
    q_coeffs = C[]
    e_q = Vector{UInt16}(undef, m)
    c_den = den.coeffs[1]
    d_den = den.degs[1]
    rem = num

    @inbounds while !iszero(rem)
        c_q = div(rem.coeffs[1], c_den)
        d_q = rem.degs[1] - d_den
        for k in 1:m
            e_q[k] = rem.exps[k] - den.exps[k]
        end
        append!(q_exps, e_q)
        push!(q_degs, d_q)
        push!(q_coeffs, c_q)
        rem = _sub_scaled_shifted(rem, den, c_q, e_q, d_q)
    end
    return SparsePoly{C}(m, q_exps, q_degs, q_coeffs)
end

# --------------------------------------------------------------------------
# Symbolic <-> SparsePoly{C} conversion
# --------------------------------------------------------------------------

function _exact_num_den(::Type{C}, x::SymbolicNode)::Tuple{C,C} where {C<:Integer}
    v = unwrap_const(x)
    v isa Int && return (C(v), one(C))
    v isa Rational{Int} && return (C(numerator(v)), C(denominator(v)))
    v isa BigInt && return (C(v), one(C))
    v isa Rational{BigInt} && return (C(numerator(v)), C(denominator(v)))
    v isa Bool && return (C(v), one(C))
    return throw(ArgumentError("$x is not an exact rational constant."))
end

function _frac_add(
    p1::SparsePoly{C}, d1::C, p2::SparsePoly{C}, d2::C
)::Tuple{SparsePoly{C},C} where {C<:Integer}
    iszero(p1) && return (p2, d2)
    iszero(p2) && return (p1, d1)
    if d1 == d2
        return (poly_add(p1, p2), d1)
    end
    g = gcd(d1, d2)
    s1 = div(d2, g)
    s2 = div(d1, g)
    return (poly_add(poly_scale(p1, s1), poly_scale(p2, s2)), _imul(div(d1, g), d2))
end

function _frac_mul(
    p1::SparsePoly{C}, d1::C, p2::SparsePoly{C}, d2::C
)::Tuple{SparsePoly{C},C} where {C<:Integer}
    (iszero(p1) || iszero(p2)) && return (poly_zero(C, p1.nvars), one(C))
    p = poly_mul(p1, p2)
    d = _imul(d1, d2)
    if !isone(d)
        g = gcd(poly_content(p), d)
        if !isone(g)
            p = poly_div_scalar(p, g)
            d = div(d, g)
        end
    end
    return (p, d)
end

"`x` as `(numerator_poly, positive_int_denominator)` over `Z[atoms]`."
function to_ring_frac(
    ::Type{C}, atoms::RingAtoms, x::SymbolicNode
)::Tuple{SparsePoly{C},C} where {C<:Integer}
    m = length(atoms.atoms)
    if is_ring_constant(x)
        n, d = _exact_num_den(C, x)
        return (poly_const(C, m, n), d)
    end
    return @match x begin
        BSImpl.AddMul(; variant) => if variant === AddMulVariant.ADD
            p = poly_zero(C, m)
            d = one(C)
            for argument in arguments(x)
                pa, da = to_ring_frac(C, atoms, argument)
                p, d = _frac_add(p, d, pa, da)
            end
            (p, d)
        else
            p = poly_const(C, m, one(C))
            d = one(C)
            for argument in arguments(x)
                pa, da = to_ring_frac(C, atoms, argument)
                p, d = _frac_mul(p, d, pa, da)
            end
            (p, d)
        end
        BSImpl.Term(; f, args) && if f === (^) && is_ring_exponent(args[2])
        end => begin
            pa, da = to_ring_frac(C, atoms, args[1])
            k = ring_exponent(args[2])
            (poly_pow(pa, k), _ipow(da, k))
        end
        _ => (poly_var(C, m, atoms.index[x]), one(C))
    end
end
function to_ring_frac(::Type{C}, atoms::RingAtoms, x::Num) where {C<:Integer}
    return to_ring_frac(C, atoms, unwrap(x))
end

"The integer `value` as a symbolic constant in the narrowest machine type that holds it."
function symbolic_integer(value::Int128)
    typemin(Int) <= value <= typemax(Int) && return Const{NUM_VARTYPE}(Int(value))
    return Const{NUM_VARTYPE}(BigInt(value))
end
function symbolic_integer(value::BigInt)
    typemin(Int) <= value <= typemax(Int) && return Const{NUM_VARTYPE}(Int(value))
    return Const{NUM_VARTYPE}(value)
end

"""
Rebuild a symbolic expression from a polynomial of the solution ring.

A solved entry carries thousands of monomials, so the sum and the per-monomial product go to
`add_worker`/`mul_worker` whole rather than through `+=`/`*=`. See [`apply_termwise`](@ref).
"""
function from_ring(polynomial::SparsePoly{C}, atoms::RingAtoms) where {C<:Integer}
    nterms = length(polynomial)
    nterms == 0 && return Num(SYMBOLIC_ZERO)
    m = polynomial.nvars
    addends = Vector{SymbolicNode}(undef, nterms)
    factors = SymbolicNode[]
    @inbounds for i in 1:nterms
        empty!(factors)
        c = polynomial.coeffs[i]
        off = (i - 1) * m
        has_vars = !iszero(polynomial.degs[i])
        if !has_vars || !isone(c)
            push!(factors, symbolic_integer(c))
        end
        if has_vars
            for k in 1:m
                e = polynomial.exps[off + k]
                if e == 1
                    push!(factors, atoms.atoms[k])
                elseif e > 1
                    push!(factors, atoms.atoms[k]^Int(e))
                end
            end
        end
        addends[i] =
            length(factors) == 1 ? factors[1] : mul_worker(NUM_VARTYPE, copy(factors))
    end
    return Num(nterms == 1 ? addends[1] : add_worker(NUM_VARTYPE, addends))
end

function _readout_entry(
    numerator::SparsePoly{C}, denominator::SparsePoly{C}, atoms::RingAtoms
) where {C<:Integer}
    iszero(numerator) && return Num(SYMBOLIC_ZERO)
    g = gcd(poly_content(numerator), poly_content(denominator))
    if !isone(g)
        numerator = poly_div_scalar(numerator, g)
        denominator = poly_div_scalar(denominator, g)
    end
    if leading_coefficient(denominator) < 0
        numerator = poly_neg(numerator)
        denominator = poly_neg(denominator)
    end
    is_poly_one(denominator) && return from_ring(numerator, atoms)
    return from_ring(numerator, atoms) / from_ring(denominator, atoms)
end

@noinline function _bareiss_solve_bigint(
    atoms::RingAtoms, coefficients::AbstractMatrix, right_hand_side::AbstractVector
)
    return bareiss_solve_typed(BigInt, atoms, coefficients, right_hand_side)
end

"Solve one block `coefficients * x = right_hand_side` by Bareiss–Jordan elimination."
function bareiss_solve(coefficients::AbstractMatrix, right_hand_side::AbstractVector)
    atoms = RingAtoms()
    foreach(entry -> collect_atoms!(atoms, entry), coefficients)
    foreach(entry -> collect_atoms!(atoms, entry), right_hand_side)
    try
        return bareiss_solve_typed(Int128, atoms, coefficients, right_hand_side)
    catch e
        e isa OverflowError || rethrow()
        return _bareiss_solve_bigint(atoms, coefficients, right_hand_side)
    end
end

function bareiss_solve_typed(
    ::Type{C},
    atoms::RingAtoms,
    coefficients::AbstractMatrix,
    right_hand_side::AbstractVector,
) where {C<:Integer}
    n = size(coefficients, 1)
    augmented = Matrix{SparsePoly{C}}(undef, n, n + 1)
    row_dens = Vector{C}(undef, n + 1)
    for row in 1:n
        L = one(C)
        for column in 1:n
            p, d = to_ring_frac(C, atoms, coefficients[row, column])
            augmented[row, column] = p
            row_dens[column] = d
            L = _ilcm(L, d)
        end
        p, d = to_ring_frac(C, atoms, right_hand_side[row])
        augmented[row, n + 1] = p
        row_dens[n + 1] = d
        L = _ilcm(L, d)
        if !isone(L)
            for column in 1:(n + 1)
                s = div(L, row_dens[column])
                isone(s) || (augmented[row, column] = poly_scale(augmented[row, column], s))
            end
        end
    end

    solution = Vector{Num}(undef, n)
    if n == 1
        den = augmented[1, 1]
        iszero(den) && throw(LinearAlgebra.SingularException(1))
        solution[1] = _readout_entry(augmented[1, 2], den, atoms)
        return solution
    elseif n == 2
        a11, a12, b1 = augmented[1, 1], augmented[1, 2], augmented[1, 3]
        a21, a22, b2 = augmented[2, 1], augmented[2, 2], augmented[2, 3]
        det = poly_sub(bareiss_product(a11, a22, 1, 2), bareiss_product(a12, a21, 1, 2))
        iszero(det) && throw(LinearAlgebra.SingularException(2))
        num1 = poly_sub(bareiss_product(b1, a22, 1, 2), bareiss_product(a12, b2, 1, 2))
        num2 = poly_sub(bareiss_product(a11, b2, 1, 2), bareiss_product(b1, a21, 1, 2))
        solution[1] = _readout_entry(num1, det, atoms)
        solution[2] = _readout_entry(num2, det, atoms)
        return solution
    end

    bareiss_jordan!(augmented)
    for row in 1:n
        solution[row] = _readout_entry(augmented[row, n + 1], augmented[row, row], atoms)
    end
    return solution
end

"""
Bring the augmented matrix `[A | b]` to diagonal form in place by fraction-free
Gauss–Jordan elimination.

Afterwards every diagonal entry is `det(A)` and the last column holds `det(A) * x`. Each step
divides by the previous pivot, which Sylvester's identity guarantees to be exact, so the
entries stay polynomials. Row `pivot_index` is only read during its step, so the update runs
in place without a copy.
"""
function bareiss_jordan!(augmented::Matrix{SparsePoly{C}}) where {C<:Integer}
    n = size(augmented, 1)
    m = augmented[1, 1].nvars
    previous_pivot = poly_const(C, m, one(C))
    zero_p = poly_zero(C, m)
    for pivot_index in 1:n
        pivot_row = bareiss_pivot_row(augmented, pivot_index)
        iszero(augmented[pivot_row, pivot_index]) &&
            throw(LinearAlgebra.SingularException(pivot_index))
        if pivot_row != pivot_index
            for column in axes(augmented, 2)
                augmented[pivot_index, column], augmented[pivot_row, column] = augmented[
                    pivot_row, column
                ],
                augmented[pivot_index, column]
            end
        end

        pivot = augmented[pivot_index, pivot_index]
        for row in 1:n
            row == pivot_index && continue
            factor = augmented[row, pivot_index]
            factor_is_zero = iszero(factor)
            for column in axes(augmented, 2)
                column == pivot_index && continue
                lhs = bareiss_product(pivot, augmented[row, column], pivot_index, n)
                numerator = if factor_is_zero
                    lhs
                else
                    poly_sub(
                        lhs,
                        bareiss_product(
                            factor, augmented[pivot_index, column], pivot_index, n
                        ),
                    )
                end
                entry = poly_divexact(numerator, previous_pivot)
                length(entry) > BAREISS_TERM_BUDGET && throw(
                    BareissTooLarge(
                        "Bareiss entry reached $(length(entry)) terms at pivot " *
                        "$(pivot_index) of $(n), over the $(BAREISS_TERM_BUDGET) term budget",
                    ),
                )
                augmented[row, column] = entry
            end
            augmented[row, pivot_index] = zero_p
        end
        previous_pivot = pivot
    end
    return augmented
end

"""
Row at or below `pivot_index` whose entry in column `pivot_index` has the fewest terms, so the
products that follow stay small. Every candidate is zero when the matrix is singular, and
the row returned then holds a zero.
"""
function bareiss_pivot_row(
    augmented::Matrix{SparsePoly{C}}, pivot_index::Int
) where {C<:Integer}
    best_row = pivot_index
    best_size = typemax(Int)
    for row in pivot_index:size(augmented, 1)
        candidate = augmented[row, pivot_index]
        iszero(candidate) && continue
        if length(candidate) < best_size
            best_row = row
            best_size = length(candidate)
        end
    end
    return best_row
end

"Multiply two Bareiss entries, refusing products predicted to be unmanageably wide."
function bareiss_product(
    left::SparsePoly{C}, right::SparsePoly{C}, pivot_index::Int, n::Int
) where {C<:Integer}
    predicted = length(left) * length(right)
    predicted > BAREISS_PRODUCT_BUDGET && throw(
        BareissTooLarge(
            "Bareiss product predicted at $(predicted) terms at pivot $(pivot_index) of " *
            "$(n), over the $(BAREISS_PRODUCT_BUDGET) term product budget",
        ),
    )
    return poly_mul(left, right)
end
