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
    coefficients, right_hand_side = _extract_linear_system(equations, variables)
    rows, columns = size(coefficients)
    rows == columns == length(right_hand_side) ||
        throw(DimensionMismatch("fraction-free linear solve requires a square system"))

    solution = Vector{Num}(undef, rows)
    for (block_rows, block_columns) in system_blocks(coefficients)
        if length(block_rows) == 1
            r = @inbounds block_rows[1]
            c = @inbounds block_columns[1]
            a = @inbounds coefficients[r, c]
            rhs = @inbounds right_hand_side[r]
            if isequal(a, SYMBOLIC_ONE)
                @inbounds solution[c] = Num(rhs)
                continue
            elseif isequal(a, SYMBOLIC_NEG_ONE)
                @inbounds solution[c] = Num(_negate_node(rhs))
                continue
            elseif isequal(rhs, SYMBOLIC_ZERO) &&
                (issym(a) || (isconst(a) && !is_structural_zero(a)))
                @inbounds solution[c] = Num(SYMBOLIC_ZERO)
                continue
            end
        end
        solution[block_columns] = bareiss_solve(
            coefficients[block_rows, block_columns], right_hand_side[block_rows]
        )
    end
    return solution
end

const SYMBOLIC_NEG_ONE = Const{NUM_VARTYPE}(-1)

@noinline function _fallback_linear_expansion(equations, variables)
    coefficients, offsets, islinear = Symbolics.linear_expansion(equations, variables)
    islinear || throw(ArgumentError("the equation system is not linear in the variables"))
    rows, columns = size(coefficients)
    A = Matrix{SymbolicNode}(undef, rows, columns)
    b = Vector{SymbolicNode}(undef, length(offsets))
    @inbounds for j in 1:columns, i in 1:rows
        A[i, j] = unwrap(coefficients[i, j])
    end
    @inbounds for i in eachindex(offsets)
        b[i] = unwrap(-offsets[i])
    end
    return A, b
end

function _contains_target_var(x::SymbolicNode, var_index::Dict{SymbolicNode,Int})::Bool
    haskey(var_index, x) && return true
    return @match x begin
        BSImpl.Const(;) || BSImpl.Sym(;) => false
        BSImpl.AddMul(; dict) => any(k -> _contains_target_var(k, var_index), keys(dict))
        BSImpl.Div(; num, den) =>
            _contains_target_var(num, var_index) || _contains_target_var(den, var_index)
        BSImpl.Term(; args) => any(a -> _contains_target_var(a, var_index), args)
        _ => iscall(x) && any(a -> _contains_target_var(a, var_index), arguments(x))
    end
end

@inline function _mul_nodes(a::SymbolicNode, b::SymbolicNode)::SymbolicNode
    isequal(a, SYMBOLIC_ONE) && return b
    isequal(b, SYMBOLIC_ONE) && return a
    (isequal(a, SYMBOLIC_ZERO) || isequal(b, SYMBOLIC_ZERO)) && return SYMBOLIC_ZERO
    return a * b
end

@inline function _scale_by_number(scale::SymbolicNode, @nospecialize(weight))::SymbolicNode
    _isone_val(weight) && return scale
    _iszero_val(weight) && return SYMBOLIC_ZERO
    isequal(scale, SYMBOLIC_ONE) && return _constant_node(weight)
    isequal(scale, SYMBOLIC_NEG_ONE) && return _neg_constant_node_val(weight)
    return scale * _constant_node(weight)
end

@inline function _negate_node(x::SymbolicNode)::SymbolicNode
    isequal(x, SYMBOLIC_ZERO) && return SYMBOLIC_ZERO
    isequal(x, SYMBOLIC_ONE) && return SYMBOLIC_NEG_ONE
    isequal(x, SYMBOLIC_NEG_ONE) && return SYMBOLIC_ONE
    return -x
end

@inline function _push_row_term!(
    row_single::Vector{SymbolicNode},
    row_multi::Vector{Vector{SymbolicNode}},
    row_counts::Vector{Int},
    col::Int,
    term::SymbolicNode,
)
    isequal(term, SYMBOLIC_ZERO) && return nothing
    @inbounds c = row_counts[col]
    if c == 0
        @inbounds row_single[col] = term
        @inbounds row_counts[col] = 1
    elseif c == 1
        @inbounds bucket = row_multi[col]
        empty!(bucket)
        @inbounds push!(bucket, row_single[col], term)
        @inbounds row_counts[col] = 2
    else
        @inbounds push!(row_multi[col], term)
        @inbounds row_counts[col] = c + 1
    end
    return nothing
end

function _extract_linear!(
    row_single::Vector{SymbolicNode},
    row_multi::Vector{Vector{SymbolicNode}},
    row_counts::Vector{Int},
    node::SymbolicNode,
    scale::SymbolicNode,
    var_index::Dict{SymbolicNode,Int},
    rhs_col::Int,
)::Bool
    col = get(var_index, node, 0)
    if col != 0
        _push_row_term!(row_single, row_multi, row_counts, col, scale)
        return true
    end
    return @match node begin
        BSImpl.Const(;) || BSImpl.Sym(;) => begin
            _push_row_term!(
                row_single,
                row_multi,
                row_counts,
                rhs_col,
                _mul_nodes(_negate_node(scale), node),
            )
            true
        end
        BSImpl.AddMul(; coeff, dict, variant) => if variant === AddMulVariant.ADD
            if !_iszero_val(coeff)
                _push_row_term!(
                    row_single,
                    row_multi,
                    row_counts,
                    rhs_col,
                    _scale_by_number(_negate_node(scale), coeff),
                )
            end
            for (summand, weight) in dict
                sub_scale = _scale_by_number(scale, weight)
                _extract_linear!(
                    row_single,
                    row_multi,
                    row_counts,
                    summand,
                    sub_scale,
                    var_index,
                    rhs_col,
                ) || return false
            end
            true
        else
            has_var = false
            var_base = SYMBOLIC_ZERO
            var_exp_is_one = false
            for (base, exponent) in dict
                _contains_target_var(base, var_index) || continue
                has_var && return false
                has_var = true
                var_base = base
                var_exp_is_one = _isone_val(exponent)
            end
            if !has_var
                _push_row_term!(
                    row_single,
                    row_multi,
                    row_counts,
                    rhs_col,
                    _mul_nodes(_negate_node(scale), node),
                )
                return true
            end
            var_exp_is_one || return false
            n_other = length(dict) - 1
            scaled = _scale_by_number(scale, coeff)
            other_scale = if n_other == 0
                scaled
            elseif n_other == 1
                ofac = SYMBOLIC_ONE
                for (base, exponent) in dict
                    base === var_base && continue
                    ofac = _isone_val(exponent) ? base : base^_constant_node(exponent)
                    break
                end
                _mul_nodes(scaled, ofac)
            else
                factors = SymbolicNode[]
                sizehint!(factors, n_other + 1)
                isequal(scaled, SYMBOLIC_ONE) || push!(factors, scaled)
                for (base, exponent) in dict
                    base === var_base && continue
                    push!(
                        factors,
                        _isone_val(exponent) ? base : base^_constant_node(exponent),
                    )
                end
                length(factors) == 1 ? factors[1] : mul_worker(NUM_VARTYPE, factors)
            end
            _extract_linear!(
                row_single,
                row_multi,
                row_counts,
                var_base,
                other_scale,
                var_index,
                rhs_col,
            )
        end
        BSImpl.Div(; num, den) => begin
            _contains_target_var(den, var_index) && return false
            if !_contains_target_var(num, var_index)
                _push_row_term!(
                    row_single,
                    row_multi,
                    row_counts,
                    rhs_col,
                    _mul_nodes(_negate_node(scale), node),
                )
                return true
            end
            _extract_linear!(
                row_single, row_multi, row_counts, num, scale / den, var_index, rhs_col
            )
        end
        BSImpl.Term(;) => begin
            _contains_target_var(node, var_index) && return false
            _push_row_term!(
                row_single,
                row_multi,
                row_counts,
                rhs_col,
                _mul_nodes(_negate_node(scale), node),
            )
            true
        end
        _ => false
    end
end

function _extract_linear_system(equations, variables)
    rows = length(equations)
    columns = length(variables)
    var_index = Dict{SymbolicNode,Int}()
    sizehint!(var_index, columns)
    for (col, v) in enumerate(variables)
        u = unwrap(v)
        u isa SymbolicNode || return _fallback_linear_expansion(equations, variables)
        var_index[u] = col
    end
    length(var_index) == columns || return _fallback_linear_expansion(equations, variables)

    rhs_col = columns + 1
    A = Matrix{SymbolicNode}(undef, rows, columns)
    b = Vector{SymbolicNode}(undef, rows)
    row_single = Vector{SymbolicNode}(undef, rhs_col)
    row_multi = [SymbolicNode[] for _ in 1:rhs_col]
    row_counts = zeros(Int, rhs_col)

    @inbounds for row in 1:rows
        fill!(row_counts, 0)
        eq = equations[row]
        ok = if eq isa Equation
            lhs = unwrap(eq.lhs)
            rhs = unwrap(eq.rhs)
            lhs isa SymbolicNode &&
                rhs isa SymbolicNode &&
                _extract_linear!(
                    row_single,
                    row_multi,
                    row_counts,
                    lhs,
                    SYMBOLIC_ONE,
                    var_index,
                    rhs_col,
                ) &&
                _extract_linear!(
                    row_single,
                    row_multi,
                    row_counts,
                    rhs,
                    SYMBOLIC_NEG_ONE,
                    var_index,
                    rhs_col,
                )
        else
            u = unwrap(eq)
            u isa SymbolicNode && _extract_linear!(
                row_single,
                row_multi,
                row_counts,
                u,
                SYMBOLIC_ONE,
                var_index,
                rhs_col,
            )
        end
        ok || return _fallback_linear_expansion(equations, variables)
        for col in 1:columns
            c = row_counts[col]
            A[row, col] = if c == 0
                SYMBOLIC_ZERO
            elseif c == 1
                row_single[col]
            else
                add_worker(NUM_VARTYPE, copy(row_multi[col]))
            end
        end
        rc = row_counts[rhs_col]
        b[row] = if rc == 0
            SYMBOLIC_ZERO
        elseif rc == 1
            row_single[rhs_col]
        else
            add_worker(NUM_VARTYPE, copy(row_multi[rhs_col]))
        end
    end
    return A, b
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
    den_cache = nothing
    @inbounds for i in eachindex(solution)
        s = unwrap(solution[i])
        solution[i] = @match s begin
            BSImpl.Div(; num, den) => begin
                num2 = collapse_pythagorean(num)
                if den_cache === nothing
                    den_cache = Dict{SymbolicNode,SymbolicNode}()
                end
                den2 = get!(den_cache, den) do
                    d1 = collapse_pythagorean(den)
                    return _trig_complexity(d1) >= 2 ? unwrap(trig_reduce(Num(d1))) : d1
                end
                if isequal(den2, SYMBOLIC_ONE)
                    Num(num2)
                elseif num2 === num && den2 === den
                    Num(s)
                else
                    Num(num2 / den2)
                end
            end
            _ => Num(collapse_pythagorean(s))
        end
    end
    return solution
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

@inline function _record_atom!(atoms::RingAtoms, x::SymbolicNode)
    get!(atoms.index, x) do
        push!(atoms.atoms, x)
        return length(atoms.atoms)
    end
    return atoms
end

"Record the atoms of `x` in `atoms`, in order of first appearance."
function collect_atoms!(atoms::RingAtoms, x::SymbolicNode)
    is_ring_constant(x) && return atoms
    @match x begin
        BSImpl.AddMul(; coeff, dict, variant) => if variant === AddMulVariant.ADD
            if !_iszero_val(coeff) && !_is_ring_coeff_val(coeff)
                _record_atom!(atoms, _constant_node(coeff))
            end
            for (k, v) in dict
                collect_atoms!(atoms, k)
                if !_is_ring_coeff_val(v)
                    _record_atom!(atoms, _constant_node(v))
                end
            end
        else
            if !_isone_val(coeff) && !_is_ring_coeff_val(coeff)
                _record_atom!(atoms, _constant_node(coeff))
            end
            for (k, v) in dict
                if _is_nonneg_int(v)
                    collect_atoms!(atoms, k)
                else
                    _record_atom!(atoms, k^_constant_node(v))
                end
            end
        end
        BSImpl.Term(; f, args) && if f === (^) && is_ring_exponent(args[2])
        end => collect_atoms!(atoms, args[1])
        _ => _record_atom!(atoms, x)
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

const _EMPTY_EXPS = UInt16[]
const _EMPTY_DEGS = UInt32[]
const _EMPTY_INT128 = Int128[]
const _EMPTY_BIGINT = BigInt[]

@inline _empty_coeffs(::Type{Int128}) = _EMPTY_INT128
@inline _empty_coeffs(::Type{BigInt}) = _EMPTY_BIGINT
@inline _empty_coeffs(::Type{C}) where {C<:Integer} = C[]

function poly_zero(::Type{C}, nvars::Int) where {C<:Integer}
    return SparsePoly{C}(nvars, _EMPTY_EXPS, _EMPTY_DEGS, _empty_coeffs(C))
end

"Reusable scratch buffers for `poly_mul` and `poly_divexact` across a Bareiss solve."
mutable struct PolyWorkspace{C<:Integer}
    slots::Vector{Int32}
    hashes::Vector{UInt32}
    acc_exps::Vector{UInt16}
    acc_degs::Vector{UInt32}
    acc_coeffs::Vector{C}
    tmp::Vector{UInt16}
    order::Vector{Int}
    e_q::Vector{UInt16}
    buf_exps_a::Vector{UInt16}
    buf_degs_a::Vector{UInt32}
    buf_coeffs_a::Vector{C}
    buf_exps_b::Vector{UInt16}
    buf_degs_b::Vector{UInt32}
    buf_coeffs_b::Vector{C}
end

function PolyWorkspace{C}(nvars::Int) where {C<:Integer}
    return PolyWorkspace{C}(
        Int32[],
        UInt32[],
        UInt16[],
        UInt32[],
        C[],
        Vector{UInt16}(undef, nvars),
        Int[],
        UInt16[],
        UInt16[],
        UInt32[],
        C[],
        UInt16[],
        UInt32[],
        C[],
    )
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

function poly_mul(
    a::SparsePoly{C}, b::SparsePoly{C}, ws::PolyWorkspace{C}=PolyWorkspace{C}(a.nvars)
) where {C<:Integer}
    (iszero(a) || iszero(b)) && return poly_zero(C, a.nvars)
    la, lb = length(a), length(b)
    lb == 1 && return _poly_mul_monomial(a, b, 1)
    la == 1 && return _poly_mul_monomial(b, a, 1)

    m = a.nvars
    acc_exps = empty!(ws.acc_exps)
    acc_degs = empty!(ws.acc_degs)
    acc_coeffs = empty!(ws.acc_coeffs)
    tmp = ws.tmp
    length(tmp) < m && resize!(tmp, m)
    n_unique = 0

    if la * lb <= 8
        @inbounds for ia in 1:la
            ca = a.coeffs[ia]
            da = a.degs[ia]
            offa = (ia - 1) * m
            for ib in 1:lb
                c_prod = _imul(ca, b.coeffs[ib])
                d_prod = da + b.degs[ib]
                offb = (ib - 1) * m
                for k in 1:m
                    tmp[k] = a.exps[offa + k] + b.exps[offb + k]
                end
                found = 0
                for idx in 1:n_unique
                    if acc_degs[idx] == d_prod &&
                        _eq_monomial(acc_exps, (idx - 1) * m, tmp, 0, m)
                        found = idx
                        break
                    end
                end
                if found == 0
                    n_unique += 1
                    for k in 1:m
                        push!(acc_exps, tmp[k])
                    end
                    push!(acc_degs, d_prod)
                    push!(acc_coeffs, c_prod)
                else
                    acc_coeffs[found] = _iadd(acc_coeffs[found], c_prod)
                end
            end
        end
    else
        # Open-addressed hash accumulator keyed by monomial exponents, reusing `ws` buffers.
        init_est = min(la * lb, max(16, 4 * (la + lb)))
        cap = nextpow(2, max(16, 2 * init_est))
        slots = ws.slots
        hashes = ws.hashes
        if length(slots) < cap
            resize!(slots, cap)
            resize!(hashes, cap)
        end
        @inbounds for s in 1:cap
            slots[s] = Int32(0)
        end
        mask = UInt32(cap - 1)

        @inbounds for ia in 1:la
            ca = a.coeffs[ia]
            da = a.degs[ia]
            offa = (ia - 1) * m
            for ib in 1:lb
                c_prod = _imul(ca, b.coeffs[ib])
                d_prod = da + b.degs[ib]
                offb = (ib - 1) * m
                h = 0x811c9dc5
                for k in 1:m
                    ek = a.exps[offa + k] + b.exps[offb + k]
                    tmp[k] = ek
                    h = xor(h, UInt32(ek)) * 0x01000193
                end

                pos = Int(h & mask) + 1
                while true
                    idx = Int(slots[pos])
                    if idx == 0
                        # Insert new monomial
                        n_unique += 1
                        for k in 1:m
                            push!(acc_exps, tmp[k])
                        end
                        push!(acc_degs, d_prod)
                        push!(acc_coeffs, c_prod)
                        slots[pos] = Int32(n_unique)
                        hashes[pos] = h
                        if 2 * n_unique >= cap
                            # Rehash
                            old_cap = cap
                            cap *= 2
                            mask = UInt32(cap - 1)
                            new_slots = zeros(Int32, cap)
                            new_hashes = Vector{UInt32}(undef, cap)
                            for s in 1:old_cap
                                old_idx = slots[s]
                                old_idx == Int32(0) && continue
                                oh = hashes[s]
                                np = Int(oh & mask) + 1
                                while new_slots[np] != Int32(0)
                                    np = (np & (cap - 1)) + 1
                                end
                                new_slots[np] = old_idx
                                new_hashes[np] = oh
                            end
                            slots = new_slots
                            hashes = new_hashes
                            ws.slots = slots
                            ws.hashes = hashes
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
    end

    # Collect nonzero terms and sort in descending deglex order
    order = empty!(ws.order)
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
Compute `rem - c_q * x^{e_q} * den` in a single `O(rem_len + length(den))` merge pass into
the preallocated destination buffers `(dst_exps, dst_degs, dst_coeffs)`, skipping both
leading terms (which cancel identically during exact multivariate division). Returns the
number of surviving terms written to `dst_*`.
"""
function _sub_scaled_shifted_into!(
    dst_exps::Vector{UInt16},
    dst_degs::Vector{UInt32},
    dst_coeffs::Vector{C},
    tmp::Vector{UInt16},
    rem_exps::Vector{UInt16},
    rem_degs::Vector{UInt32},
    rem_coeffs::Vector{C},
    lr::Int,
    den::SparsePoly{C},
    c_q::C,
    e_q::Vector{UInt16},
    d_q::UInt32,
) where {C<:Integer}
    m = den.nvars
    ld = length(den)
    cap = (lr - 1) + (ld - 1)
    length(dst_exps) < m * cap && resize!(dst_exps, m * cap)
    length(dst_degs) < cap && resize!(dst_degs, cap)
    length(dst_coeffs) < cap && resize!(dst_coeffs, cap)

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
        cmp = _cmp_monomial(rem_exps, offr, rem_degs[ir], tmp, 0, d_shifted, m)
        if cmp > 0
            out += 1
            offo = (out - 1) * m
            for k in 1:m
                dst_exps[offo + k] = rem_exps[offr + k]
            end
            dst_degs[out] = rem_degs[ir]
            dst_coeffs[out] = rem_coeffs[ir]
            ir += 1
        elseif cmp < 0
            out += 1
            offo = (out - 1) * m
            for k in 1:m
                dst_exps[offo + k] = tmp[k]
            end
            dst_degs[out] = d_shifted
            dst_coeffs[out] = _ineg(_imul(c_q, den.coeffs[id]))
            id += 1
            have_shifted = false
        else
            c = _isub(rem_coeffs[ir], _imul(c_q, den.coeffs[id]))
            if !iszero(c)
                out += 1
                offo = (out - 1) * m
                for k in 1:m
                    dst_exps[offo + k] = rem_exps[offr + k]
                end
                dst_degs[out] = rem_degs[ir]
                dst_coeffs[out] = c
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
            dst_exps[offo + k] = rem_exps[offr + k]
        end
        dst_degs[out] = rem_degs[ir]
        dst_coeffs[out] = rem_coeffs[ir]
        ir += 1
    end
    @inbounds while id <= ld
        out += 1
        offd = (id - 1) * m
        offo = (out - 1) * m
        for k in 1:m
            dst_exps[offo + k] = den.exps[offd + k] + e_q[k]
        end
        dst_degs[out] = den.degs[id] + d_q
        dst_coeffs[out] = _ineg(_imul(c_q, den.coeffs[id]))
        id += 1
    end
    return out
end

"Exact division `num / den` in `Z[x_1, ..., x_m]`, guaranteed exact by Sylvester's identity."
function poly_divexact(
    num::SparsePoly{C}, den::SparsePoly{C}, ws::PolyWorkspace{C}=PolyWorkspace{C}(num.nvars)
) where {C<:Integer}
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

    ln = length(num)
    ld = length(den)
    q_est = max(4, div(ln, ld) + 2)
    q_exps = sizehint!(UInt16[], m * q_est)
    q_degs = sizehint!(UInt32[], q_est)
    q_coeffs = sizehint!(C[], q_est)
    e_q = ws.e_q
    tmp = ws.tmp
    length(e_q) < m && resize!(e_q, m)
    length(tmp) < m && resize!(tmp, m)
    c_den = den.coeffs[1]
    d_den = den.degs[1]

    buf_exps_a = ws.buf_exps_a
    buf_degs_a = ws.buf_degs_a
    buf_coeffs_a = ws.buf_coeffs_a
    buf_exps_b = ws.buf_exps_b
    buf_degs_b = ws.buf_degs_b
    buf_coeffs_b = ws.buf_coeffs_b

    # First step reads directly from `num` into buffer A.
    @inbounds begin
        c_q = div(num.coeffs[1], c_den)
        d_q = num.degs[1] - d_den
        for k in 1:m
            ek = num.exps[k] - den.exps[k]
            e_q[k] = ek
            push!(q_exps, ek)
        end
        push!(q_degs, d_q)
        push!(q_coeffs, c_q)
    end
    rem_len = _sub_scaled_shifted_into!(
        buf_exps_a,
        buf_degs_a,
        buf_coeffs_a,
        tmp,
        num.exps,
        num.degs,
        num.coeffs,
        ln,
        den,
        c_q,
        e_q,
        d_q,
    )
    use_a_as_src = true

    @inbounds while rem_len > 0
        if use_a_as_src
            c_q = div(buf_coeffs_a[1], c_den)
            d_q = buf_degs_a[1] - d_den
            for k in 1:m
                ek = buf_exps_a[k] - den.exps[k]
                e_q[k] = ek
                push!(q_exps, ek)
            end
            push!(q_degs, d_q)
            push!(q_coeffs, c_q)
            rem_len = _sub_scaled_shifted_into!(
                buf_exps_b,
                buf_degs_b,
                buf_coeffs_b,
                tmp,
                buf_exps_a,
                buf_degs_a,
                buf_coeffs_a,
                rem_len,
                den,
                c_q,
                e_q,
                d_q,
            )
        else
            c_q = div(buf_coeffs_b[1], c_den)
            d_q = buf_degs_b[1] - d_den
            for k in 1:m
                ek = buf_exps_b[k] - den.exps[k]
                e_q[k] = ek
                push!(q_exps, ek)
            end
            push!(q_degs, d_q)
            push!(q_coeffs, c_q)
            rem_len = _sub_scaled_shifted_into!(
                buf_exps_a,
                buf_degs_a,
                buf_coeffs_a,
                tmp,
                buf_exps_b,
                buf_degs_b,
                buf_coeffs_b,
                rem_len,
                den,
                c_q,
                e_q,
                d_q,
            )
        end
        use_a_as_src = !use_a_as_src
    end
    return SparsePoly{C}(m, q_exps, q_degs, q_coeffs)
end

# --------------------------------------------------------------------------
# Symbolic <-> SparsePoly{C} conversion
# --------------------------------------------------------------------------

@inline function _exact_num_den_val(
    ::Type{C}, @nospecialize(v)
)::Tuple{C,C} where {C<:Integer}
    v isa Int && return (C(v), one(C))
    v isa Rational{Int} && return (C(numerator(v)), C(denominator(v)))
    v isa BigInt && return (C(v), one(C))
    v isa Rational{BigInt} && return (C(numerator(v)), C(denominator(v)))
    v isa Bool && return (C(v), one(C))
    return throw(ArgumentError("$v is not an exact rational constant."))
end

function _exact_num_den(::Type{C}, x::SymbolicNode)::Tuple{C,C} where {C<:Integer}
    return _exact_num_den_val(C, unwrap_const(x))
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
    p1::SparsePoly{C}, d1::C, p2::SparsePoly{C}, d2::C, ws::PolyWorkspace{C}
)::Tuple{SparsePoly{C},C} where {C<:Integer}
    (iszero(p1) || iszero(p2)) && return (poly_zero(C, p1.nvars), one(C))
    p = poly_mul(p1, p2, ws)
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

function _frac_scale_exact(
    p::SparsePoly{C}, d::C, vn::C, vd::C
)::Tuple{SparsePoly{C},C} where {C<:Integer}
    iszero(p) && return (p, one(C))
    iszero(vn) && return (poly_zero(C, p.nvars), one(C))
    p2 = isone(vn) ? p : poly_scale(p, vn)
    d2 = _imul(d, vd)
    if !isone(d2)
        g = gcd(poly_content(p2), d2)
        if !isone(g)
            p2 = poly_div_scalar(p2, g)
            d2 = div(d2, g)
        end
    end
    return (p2, d2)
end

"`x` as `(numerator_poly, positive_int_denominator)` over `Z[atoms]`."
function to_ring_frac(
    ::Type{C},
    atoms::RingAtoms,
    x::SymbolicNode,
    ws::PolyWorkspace{C}=PolyWorkspace{C}(length(atoms.atoms)),
)::Tuple{SparsePoly{C},C} where {C<:Integer}
    m = length(atoms.atoms)
    if is_ring_constant(x)
        n, d = _exact_num_den(C, x)
        return (poly_const(C, m, n), d)
    end
    return @match x begin
        BSImpl.AddMul(; coeff, dict, variant) => if variant === AddMulVariant.ADD
            p, d = if _iszero_val(coeff)
                (poly_zero(C, m), one(C))
            elseif _is_ring_coeff_val(coeff)
                cn, cd = _exact_num_den_val(C, coeff)
                (poly_const(C, m, cn), cd)
            else
                (poly_var(C, m, atoms.index[_constant_node(coeff)]), one(C))
            end
            for (k, v) in dict
                pk, dk = to_ring_frac(C, atoms, k, ws)
                if !_isone_val(v)
                    if _is_ring_coeff_val(v)
                        vn, vd = _exact_num_den_val(C, v)
                        pk, dk = _frac_scale_exact(pk, dk, vn, vd)
                    else
                        pv = poly_var(C, m, atoms.index[_constant_node(v)])
                        pk, dk = _frac_mul(pk, dk, pv, one(C), ws)
                    end
                end
                p, d = _frac_add(p, d, pk, dk)
            end
            (p, d)
        else
            has_init = false
            p = poly_zero(C, m)
            d = one(C)
            if !_isone_val(coeff)
                has_init = true
                if _is_ring_coeff_val(coeff)
                    cn, cd = _exact_num_den_val(C, coeff)
                    p = poly_const(C, m, cn)
                    d = cd
                else
                    p = poly_var(C, m, atoms.index[_constant_node(coeff)])
                end
            end
            for (k, v) in dict
                pk, dk = if _isone_val(v)
                    to_ring_frac(C, atoms, k, ws)
                elseif _is_nonneg_int(v)
                    pa, da = to_ring_frac(C, atoms, k, ws)
                    e = _repetitions(v)
                    (poly_pow(pa, e), _ipow(da, e))
                else
                    (poly_var(C, m, atoms.index[k ^ _constant_node(v)]), one(C))
                end
                if !has_init
                    p, d = pk, dk
                    has_init = true
                else
                    p, d = _frac_mul(p, d, pk, dk, ws)
                end
            end
            has_init ? (p, d) : (poly_const(C, m, one(C)), one(C))
        end
        BSImpl.Term(; f, args) && if f === (^) && is_ring_exponent(args[2])
        end => begin
            pa, da = to_ring_frac(C, atoms, args[1], ws)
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

@inline function _narrow_int(value::Int128)
    typemin(Int) <= value <= typemax(Int) && return Int(value)
    return BigInt(value)
end
@inline function _narrow_int(value::BigInt)
    typemin(Int) <= value <= typemax(Int) && return Int(value)
    return value
end

function _is_plain_atom(x::SymbolicNode)::Bool
    return @match x begin
        BSImpl.Sym(;) => true
        BSImpl.Term(; f) => f !== (^)
        _ => false
    end
end

function _atom_hash_order(atom_vec::Vector{SymbolicNode})
    m = length(atom_vec)
    atom_hashes = Vector{UInt}(undef, m)
    atom_order = Vector{Int}(undef, m)
    @inbounds for k in 1:m
        atom_hashes[k] = hash(atom_vec[k])::UInt
        atom_order[k] = k
    end
    # Insertion sort on m (small number of ring atoms)
    @inbounds for i in 2:m
        idx = atom_order[i]
        hi = atom_hashes[idx]
        j = i - 1
        while j >= 1 && atom_hashes[atom_order[j]] > hi
            atom_order[j + 1] = atom_order[j]
            j -= 1
        end
        atom_order[j + 1] = idx
    end
    return atom_hashes, atom_order
end

function _build_plain_monomial(
    exps::Vector{UInt16},
    off::Int,
    m::Int,
    atom_vec::Vector{SymbolicNode},
    atom_hashes::Vector{UInt},
    atom_order::Vector{Int},
)::SymbolicNode
    nnz = 0
    k1 = 0
    e1 = UInt16(0)
    @inbounds for k in 1:m
        e = exps[off + k]
        if e != 0
            nnz += 1
            if nnz == 1
                k1 = k
                e1 = e
            end
        end
    end
    if nnz == 1
        @inbounds a = atom_vec[k1]
        return e1 == 1 ? a : a^Int(e1)
    end
    kh = Vector{UInt}(undef, nnz)
    ks = Vector{SymbolicNode}(undef, nnz)
    vs = Vector{Number}(undef, nnz)
    pos = 0
    @inbounds for idx in 1:m
        k = atom_order[idx]
        e = exps[off + k]
        if e != 0
            pos += 1
            kh[pos] = atom_hashes[k]
            ks[pos] = atom_vec[k]
            vs[pos] = Int(e)
        end
    end
    return SymbolicUtils.Mul{NUM_VARTYPE}(
        1, SymbolicUtils.ACDict{NUM_VARTYPE}(kh, ks, vs); type=Real
    )
end

function _from_ring_fallback(polynomial::SparsePoly{C}, atoms::RingAtoms) where {C<:Integer}
    nterms = length(polynomial)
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

function _from_ring_plain(
    polynomial::SparsePoly{C},
    atoms::RingAtoms,
    atom_hashes::Vector{UInt},
    atom_order::Vector{Int},
)::Num where {C<:Integer}
    nterms = length(polynomial)
    nterms == 0 && return Num(SYMBOLIC_ZERO)
    m = polynomial.nvars
    atom_vec = atoms.atoms
    if nterms == 1
        @inbounds c = polynomial.coeffs[1]
        @inbounds if iszero(polynomial.degs[1])
            return Num(symbolic_integer(c))
        end
        if isone(c)
            return Num(
                _build_plain_monomial(
                    polynomial.exps, 0, m, atom_vec, atom_hashes, atom_order
                ),
            )
        end
        nnz = 0
        @inbounds for k in 1:m
            polynomial.exps[k] != 0 && (nnz += 1)
        end
        kh = Vector{UInt}(undef, nnz)
        ks = Vector{SymbolicNode}(undef, nnz)
        vs = Vector{Number}(undef, nnz)
        pos = 0
        @inbounds for idx in 1:m
            k = atom_order[idx]
            e = polynomial.exps[k]
            if e != 0
                pos += 1
                kh[pos] = atom_hashes[k]
                ks[pos] = atom_vec[k]
                vs[pos] = Int(e)
            end
        end
        return Num(
            SymbolicUtils.Mul{NUM_VARTYPE}(
                _narrow_int(c), SymbolicUtils.ACDict{NUM_VARTYPE}(kh, ks, vs); type=Real
            ),
        )
    end

    # Constant term (degree 0), if present, is always last in descending deglex order.
    @inbounds has_const = iszero(polynomial.degs[nterms])
    n_nonconst = has_const ? nterms - 1 : nterms
    @inbounds const_coeff = has_const ? _narrow_int(polynomial.coeffs[nterms]) : 0

    kh = Vector{UInt}(undef, n_nonconst)
    ks = Vector{SymbolicNode}(undef, n_nonconst)
    vs = Vector{Number}(undef, n_nonconst)
    @inbounds for i in 1:n_nonconst
        mon = _build_plain_monomial(
            polynomial.exps, (i - 1) * m, m, atom_vec, atom_hashes, atom_order
        )
        ks[i] = mon
        kh[i] = hash(mon)::UInt
        vs[i] = _narrow_int(polynomial.coeffs[i])
    end
    _sort_vecdict_arrays!(kh, ks, vs)
    ad = SymbolicUtils.ACDict{NUM_VARTYPE}(kh, ks, vs)
    return Num(SymbolicUtils.Add{NUM_VARTYPE}(const_coeff, ad; type=Real))
end

"""
Rebuild a symbolic expression from a polynomial of the solution ring.

When every atom is a plain symbol or non-power call, builds `SymbolicUtils.Mul` and
`SymbolicUtils.Add` directly through `ACDict` without going through `mul_worker`/`add_worker`.
Otherwise falls back to `mul_worker`/`add_worker` so constants, divisions, and powers fold.
"""
function from_ring(
    polynomial::SparsePoly{C},
    atoms::RingAtoms,
    plain_atoms::Bool=all(_is_plain_atom, atoms.atoms),
)::Num where {C<:Integer}
    length(polynomial) == 0 && return Num(SYMBOLIC_ZERO)
    plain_atoms || return _from_ring_fallback(polynomial, atoms)
    atom_hashes, atom_order = _atom_hash_order(atoms.atoms)
    return _from_ring_plain(polynomial, atoms, atom_hashes, atom_order)
end

function _readout_entry(
    numerator::SparsePoly{C},
    denominator::SparsePoly{C},
    atoms::RingAtoms,
    plain_atoms::Bool=all(_is_plain_atom, atoms.atoms),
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
    if !plain_atoms
        is_poly_one(denominator) && return _from_ring_fallback(numerator, atoms)
        return _from_ring_fallback(numerator, atoms) /
               _from_ring_fallback(denominator, atoms)
    end
    atom_hashes, atom_order = _atom_hash_order(atoms.atoms)
    is_poly_one(denominator) &&
        return _from_ring_plain(numerator, atoms, atom_hashes, atom_order)
    return _from_ring_plain(numerator, atoms, atom_hashes, atom_order) /
           _from_ring_plain(denominator, atoms, atom_hashes, atom_order)
end

function _readout_block!(
    solution::Vector{Num},
    numerators::AbstractVector{SparsePoly{C}},
    det::SparsePoly{C},
    atoms::RingAtoms,
) where {C<:Integer}
    plain_atoms = all(_is_plain_atom, atoms.atoms)
    atom_hashes, atom_order = if plain_atoms
        _atom_hash_order(atoms.atoms)
    else
        (UInt[], Int[])
    end
    flip_sign = leading_coefficient(det) < 0
    if flip_sign
        det = poly_neg(det)
    end
    det_c = poly_content(det)
    det_is_one = is_poly_one(det)
    has_det_sym = false
    det_sym = Num(SYMBOLIC_ONE)

    @inline function _read(p::SparsePoly{C})
        return if plain_atoms
            _from_ring_plain(p, atoms, atom_hashes, atom_order)
        else
            _from_ring_fallback(p, atoms)
        end
    end

    @inbounds for row in eachindex(solution, numerators)
        num = numerators[row]
        if iszero(num)
            solution[row] = Num(SYMBOLIC_ZERO)
            continue
        end
        flip_sign && (num = poly_neg(num))
        g = isone(det_c) ? one(C) : gcd(poly_content(num), det_c)
        if isone(g)
            if det_is_one
                solution[row] = _read(num)
            else
                if !has_det_sym
                    det_sym = _read(det)
                    has_det_sym = true
                end
                solution[row] = _read(num) / det_sym
            end
        else
            num_r = poly_div_scalar(num, g)
            den_r = poly_div_scalar(det, g)
            solution[row] = if is_poly_one(den_r)
                _read(num_r)
            else
                _read(num_r) / _read(den_r)
            end
        end
    end
    return solution
end

@noinline function _bareiss_solve_bigint(
    atoms::RingAtoms, coefficients::AbstractMatrix, right_hand_side::AbstractVector
)::Vector{Num}
    return Base.invokelatest(
        bareiss_solve_typed, BigInt, atoms, coefficients, right_hand_side
    )::Vector{Num}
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
    ws = PolyWorkspace{C}(length(atoms.atoms))
    augmented = Matrix{SparsePoly{C}}(undef, n, n + 1)
    row_dens = Vector{C}(undef, n + 1)
    for row in 1:n
        L = one(C)
        for column in 1:n
            p, d = to_ring_frac(C, atoms, coefficients[row, column], ws)
            augmented[row, column] = p
            row_dens[column] = d
            L = _ilcm(L, d)
        end
        p, d = to_ring_frac(C, atoms, right_hand_side[row], ws)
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
        det = poly_sub(
            bareiss_product(a11, a22, 1, 2, ws), bareiss_product(a12, a21, 1, 2, ws)
        )
        iszero(det) && throw(LinearAlgebra.SingularException(2))
        num1 = poly_sub(
            bareiss_product(b1, a22, 1, 2, ws), bareiss_product(a12, b2, 1, 2, ws)
        )
        num2 = poly_sub(
            bareiss_product(a11, b2, 1, 2, ws), bareiss_product(b1, a21, 1, 2, ws)
        )
        return _readout_block!(solution, SparsePoly{C}[num1, num2], det, atoms)
    end

    det = bareiss_jordan!(augmented, ws)
    return _readout_block!(solution, @view(augmented[:, n + 1]), det, atoms)
end

"""
Bring the augmented matrix `[A | b]` to diagonal form in place by fraction-free
Gauss–Jordan elimination, returning the common determinant `det(A)`.

Columns `1:pivot_index` are never read after step `pivot_index`, so only columns
`(pivot_index + 1):(n + 1)` are updated. At completion the last column holds `det(A) * x`
and the final pivot is `det(A)`. Each step divides by the previous pivot, which Sylvester's
identity guarantees to be exact, so the entries stay polynomials.
"""
function bareiss_jordan!(
    augmented::Matrix{SparsePoly{C}},
    ws::PolyWorkspace{C}=PolyWorkspace{C}(augmented[1, 1].nvars),
) where {C<:Integer}
    n = size(augmented, 1)
    ncols = size(augmented, 2)
    m = augmented[1, 1].nvars
    previous_pivot = poly_const(C, m, one(C))
    for pivot_index in 1:n
        pivot_row = bareiss_pivot_row(augmented, pivot_index)
        iszero(augmented[pivot_row, pivot_index]) &&
            throw(LinearAlgebra.SingularException(pivot_index))
        if pivot_row != pivot_index
            for column in pivot_index:ncols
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
            for column in (pivot_index + 1):ncols
                lhs = bareiss_product(pivot, augmented[row, column], pivot_index, n, ws)
                numerator = if factor_is_zero
                    lhs
                else
                    poly_sub(
                        lhs,
                        bareiss_product(
                            factor, augmented[pivot_index, column], pivot_index, n, ws
                        ),
                    )
                end
                entry = poly_divexact(numerator, previous_pivot, ws)
                length(entry) > BAREISS_TERM_BUDGET && throw(
                    BareissTooLarge(
                        "Bareiss entry reached $(length(entry)) terms at pivot " *
                        "$(pivot_index) of $(n), over the $(BAREISS_TERM_BUDGET) term budget",
                    ),
                )
                augmented[row, column] = entry
            end
        end
        previous_pivot = pivot
    end
    return previous_pivot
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
    left::SparsePoly{C},
    right::SparsePoly{C},
    pivot_index::Int,
    n::Int,
    ws::PolyWorkspace{C}=PolyWorkspace{C}(left.nvars),
) where {C<:Integer}
    predicted = length(left) * length(right)
    predicted > BAREISS_PRODUCT_BUDGET && throw(
        BareissTooLarge(
            "Bareiss product predicted at $(predicted) terms at pivot $(pivot_index) of " *
            "$(n), over the $(BAREISS_PRODUCT_BUDGET) term product budget",
        ),
    )
    return poly_mul(left, right, ws)
end
