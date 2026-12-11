"""
$(TYPEDEF)

Holds a set of algebraic equations governing the harmonics of a system of equations of
motion. The system it was derived from is retained in `source_equations` and is retrievable
with [`source`](@ref); its type is the type parameter `T` and is retrievable with
[`source_type`](@ref).

Typically `T` is a [`DifferentialEquation`](@ref), but a `HarmonicEquation` can also be
derived from a
[`QuantumCumulants.MeanfieldEquations`](https://qojulia.github.io/QuantumCumulants.jl/stable/api/#QuantumCumulants.MeanfieldEquations).

How a force on the natural equations enters the harmonic equations is stored in `forcing`.
Its column `j` is the response of the equations,
``-\\partial(\\mathrm{lhs} - \\mathrm{rhs})/\\partial f``, to a force ``f`` added to the
right-hand side of the natural equation of `variables[j]`, along its ansatz:
``f \\cos\\omega t``, ``f \\sin\\omega t`` or ``f``. For mean-field equations, the force on
``\\dot a = \\dots + f`` also enters the equations of the higher moments of `a`. It has no
columns when the equations were not derived with this force, and it follows the equations
through [`rearrange!`](@ref) and [`substitute_all`](@ref).

Each natural variable is given by the harmonic variables through `ansatz`, as its Fourier
series in the fast time. This is the harmonic ansatz itself, unless the harmonic variables
are averaged ones, such as those of Krylov-Bogoliubov equations beyond first order. For the
complex average ``\\langle a \\rangle = (a_r + i a_i) e^{-i\\omega t}`` of mean-field
equations, the cosine and sine coefficients are `aᵣ` and `aᵢ`. A force on the natural
equations can enter the ansatz directly, as through the near-identity transformation of
Krylov-Bogoliubov equations. Its response is `ansatz_forcing`: entry `[i, j]` of a natural
variable is the derivative of its harmonic `ansatz[x][i]` by the force of the column `j` of
`forcing`.

# Fields
$(TYPEDFIELDS)
"""
mutable struct HarmonicEquation{T}
    """A set of equations governing the harmonics."""
    equations::Vector{Equation}
    """A set of variables describing the harmonics."""
    variables::Vector{HarmonicVariable}
    """The parameters of the equation set."""
    parameters::Vector{Num}
    "The Jacobian of the harmonic equations."
    jacobian::Matrix{Num}
    "The response of the equations to a force on the natural equations, see above."
    forcing::Matrix{Num}
    "Each natural variable by its harmonics, in terms of the harmonic variables, see above."
    ansatz::Dict{Num,Vector{FourierComponent}}
    "The response of the ansatz to a force on the natural equations, see above."
    ansatz_forcing::Dict{Num,Matrix{FourierComponent}}
    "The system of equations of motion the harmonic equations were derived from."
    source_equations::T

    function HarmonicEquation(
        equations::Vector{Equation},
        variables::Vector{HarmonicVariable},
        nat_eq::DifferentialEquation,
    )
        return (
            x=new{DifferentialEquation}(
                equations,
                variables,
                Num[],
                dummy_symbolic_Jacobian(length(variables)),
                zeros(Num, length(equations), 0),
                harmonic_ansatz(variables),
                unforced_ansatz(harmonic_ansatz(variables), 0),
                nat_eq,
            );
            x.parameters=harmonic_parameters(x);
            x
        )
    end
    function HarmonicEquation(
        equations::Vector{Equation},
        variables::Vector{HarmonicVariable},
        parameters::Vector{Num},
        source_equations::DifferentialEquation,
    )
        return new{DifferentialEquation}(
            equations,
            variables,
            parameters,
            dummy_symbolic_Jacobian(length(variables)),
            zeros(Num, length(equations), 0),
            harmonic_ansatz(variables),
            unforced_ansatz(harmonic_ansatz(variables), 0),
            source_equations,
        )
    end
    function HarmonicEquation(
        equations::Vector{Equation},
        variables::Vector{HarmonicVariable},
        parameters::Vector{Num},
        jacobian::Matrix{Num},
        forcing::Matrix{Num},
        ansatz::Dict{Num,Vector{FourierComponent}},
        ansatz_forcing::Dict{Num,Matrix{FourierComponent}},
        source_equations::T,
    ) where {T}
        return new{T}(
            equations,
            variables,
            parameters,
            jacobian,
            forcing,
            ansatz,
            ansatz_forcing,
            source_equations,
        )
    end
end

"""
$(TYPEDSIGNATURES)

The harmonic ansatz of the natural variables of `variables`, as one [`FourierComponent`](@ref)
per harmonic variable.
"""
function harmonic_ansatz(variables::Vector{HarmonicVariable})
    ansatz = Dict{Num,Vector{FourierComponent}}()
    for hv in variables
        hv.kind in (LimitCycleFrequency, Unassigned) && continue
        component = if hv.kind in (CosineQuadrature, RealPart)
            FourierComponent(hv.ω, hv.symbol, Num(0))
        elseif hv.kind in (SineQuadrature, ImaginaryPart)
            FourierComponent(hv.ω, Num(0), hv.symbol)
        else
            FourierComponent(Num(0), hv.symbol, Num(0))
        end
        push!(get!(Vector{FourierComponent}, ansatz, hv.natural_variable), component)
    end
    return ansatz
end

"""
$(TYPEDSIGNATURES)

The `ansatz_forcing` of an `ansatz` that no force enters, with `columns` columns.
"""
function unforced_ansatz(ansatz::Dict{Num,Vector{FourierComponent}}, columns::Int)
    return Dict(
        x => FourierComponent[
            FourierComponent(c.frequency, Num(0), Num(0)) for c in series, _ in 1:columns
        ] for (x, series) in ansatz
    )
end

function substitute_all(c::FourierComponent, rules)
    terms = (c.frequency, c.cosine, c.sine)
    return FourierComponent((Num(substitute_all(unwrap(x), rules)) for x in terms)...)
end

"""
$(TYPEDSIGNATURES)

Return the system of equations of motion `eom` was derived from, e.g. the
[`DifferentialEquation`](@ref) the harmonic ansatz was applied to.

See also [`source_type`](@ref).
"""
source(eom::HarmonicEquation) = eom.source_equations

"""
$(TYPEDSIGNATURES)

Return the type of the system of equations of motion `eom` was derived from. Use this to
dispatch on the origin of a `HarmonicEquation` without materialising the source system.

See also [`source`](@ref).
"""
source_type(eom::HarmonicEquation{T}) where {T} = T

"Get the parameters (not time nor variables) of a HarmonicEquation"
function harmonic_parameters(eom::HarmonicEquation)
    all_symbols = Num[]
    for eq in eom.equations
        for v in collect(Symbolics.get_variables(eq.lhs))
            is_derivative(v) || push!(all_symbols, Num(v))
        end
        for v in collect(Symbolics.get_variables(eq.rhs))
            is_derivative(v) || push!(all_symbols, Num(v))
        end
    end
    return unique(setdiff(all_symbols, get_variables(eom), get_independent_variables(eom)))
end

"""
$(TYPEDSIGNATURES)
Get the internal symbols of the independent variables of `eom`.
"""
function Symbolics.get_variables(eom::HarmonicEquation)::Vector{Num}
    return get_variables.(eom.variables)
end

function Base.show(io::IO, eom::HarmonicEquation)
    println(io, "A set of ", length(eom.equations), " harmonic equations")
    println(io, "Variables: ", join(string.(get_variables(eom)), ", "))
    println(io, "Parameters: ", join(string.(eom.parameters), ", "))
    println(io, "\nHarmonic ansatz: ", show_ansatz(eom))
    println(io, "\nHarmonic equations:")
    return [println(io, "\n", eq) for eq in eom.equations]
end

"""Gives the full harmonic ansatz used to construct `eom`."""
function show_ansatz(eom::HarmonicEquation)
    natural_variables = unique(Num[hv.natural_variable for hv in eom.variables])
    lines = map(natural_variables) do nat_var
        own = filter(eom.variables) do hv
            return isequal(nat_var, hv.natural_variable) && hv.kind != LimitCycleFrequency
        end
        # an imaginary part shows with its real part, or alone if a limit cycle fixed that
        paired(v) = any(own) do hv
            return hv.kind == RealPart && isequal(hv.ω, v.ω)
        end
        terms = String[
            if hv.kind == RealPart
                show_ansatz(hv, own[imaginary_partner(own, hv)])
            else
                show_ansatz(hv)
            end for hv in own if !(hv.kind == ImaginaryPart && paired(hv))
        ]
        return "\n" * string(nat_var) * " = " * join(terms, " + ")
    end
    return join(lines)
end

Base.show(eom::HarmonicEquation) = show_fields(eom)

"""
$(TYPEDSIGNATURES)

Return a copy of `eom` whose containers and variables are fresh, so mutating it leaves `eom`
untouched. Symbolic expressions are immutable and shared; unlike `deepcopy`, this does not
rebuild every expression tree.
"""
function Base.copy(eom::HarmonicEquation)
    return HarmonicEquation(
        copy(eom.equations),
        map(copy, eom.variables),
        copy(eom.parameters),
        copy(eom.jacobian),
        copy(eom.forcing),
        Dict(x => copy(series) for (x, series) in eom.ansatz),
        Dict(x => copy(series) for (x, series) in eom.ansatz_forcing),
        copy_source(eom.source_equations),
    )
end

copy_source(source::DifferentialEquation) = copy(source)
copy_source(source) = deepcopy(source)

"Apply `rules` to both `equations` and `variables` field of `eom`"
function substitute_all(eom::HarmonicEquation, rules::Union{Dict,Pair})::HarmonicEquation
    new_eom = copy(eom)
    new_eom.equations = expand_derivatives.(substitute_all(eom.equations, rules))
    new_eom.forcing = Num[Num(substitute_all(unwrap(f), rules)) for f in eom.forcing]
    new_eom.ansatz = Dict(
        x => FourierComponent[substitute_all(c, rules) for c in series] for
        (x, series) in eom.ansatz
    )
    new_eom.ansatz_forcing = Dict(
        x => FourierComponent[substitute_all(c, rules) for c in series] for
        (x, series) in eom.ansatz_forcing
    )
    return new_eom
end

function drop_powers(eom::HarmonicEquation, terms::Vector{Num}, deg::Int)
    new_eom = copy(eom)
    new_eom.equations = drop_powers(eom.equations, terms, deg)
    return new_eom
end

"""
$(TYPEDSIGNATURES)
Return the independent variables (typically time) of `eom`.
"""
function get_independent_variables(eom::HarmonicEquation)
    return unique(
        Num[Num(arg) for hv in eom.variables for arg in arguments(unwrap(hv.symbol))]
    )
end

remove_brackets(var::Num) = declare_variable(var_name(var))
remove_brackets(vars::Vector{Num}) = remove_brackets.(vars)
remove_brackets(hv::HarmonicVariable) = remove_brackets(hv.symbol)

"Returns the equation system in `eom`, dropping all argument brackets (i.e., u(T) becomes u)."
function remove_brackets(eom::HarmonicEquation)
    variable_rules = [var => remove_brackets(var) for var in get_variables(eom)]
    equations_lhs = Num.(getfield.(eom.equations, :lhs) - getfield.(eom.equations, :rhs))
    return substitute_all(equations_lhs, variable_rules)
end

function remove_brackets(eqs::Vector{Num}, vars::Vector{Num})
    vars_ = remove_brackets.(vars)
    variable_rules = Dict(zip(vars, vars_))
    return substitute_all(eqs, variable_rules), vars_
end

"""
$(TYPEDSIGNATURES)

Rearrange the equations in `eom` such that the expressions in `new_rhs` appear isolated on the
right-hand sides. Modifies `eom` in place and returns it.

Harmonic equations keep the solved-for expressions on the right, `f(u) ~ du/dT`, the opposite
of the `DifferentialEquation` method, because downstream code reads the vector field from the
left-hand sides.
"""
function rearrange!(eom::HarmonicEquation, new_rhs::Vector{Num})
    # the equations are linear in `new_rhs`, `A ẋ + r = 0`, and solve to `ẋ = -A⁻¹ r`. A force
    # turns `r` into `r - F f`, so that the forcing `F` turns into `-A⁻¹ F`
    still = Dict{Num,Num}(x => 0 for x in new_rhs)
    homogeneous = Num[
        eq.lhs - eq.rhs - Num(substitute_all(unwrap(eq.lhs - eq.rhs), still)) for
        eq in eom.equations
    ]
    columns = map(axes(eom.forcing, 2)) do j
        forced = Equation[h - F ~ 0 for (h, F) in zip(homogeneous, eom.forcing[:, j])]
        return -solve_linear_system(forced, new_rhs)
    end
    eom.forcing = Num[
        columns[j][i] for i in eachindex(eom.equations), j in eachindex(columns)
    ]
    eom.equations = solve_linear_system(eom.equations, new_rhs) .~ new_rhs
    return eom
end

"""
$(TYPEDSIGNATURES)

Non-mutating version of [`rearrange!`](@ref).
"""
rearrange(eom::HarmonicEquation, new_rhs::Vector{Num}) = rearrange!(copy(eom), new_rhs)

"""
$(TYPEDSIGNATURES)

Rearrange `eom` to the standard form, where the highest derivative of each variable, at
least the first, appears isolated on the right-hand side. Modifies `eom` in place and
returns it.
"""
function rearrange_standard!(eom::HarmonicEquation)
    return rearrange!(eom, highest_derivatives(eom))
end

"""
$(TYPEDSIGNATURES)

The order of the highest slow-time derivative of the harmonic variable `var` in `eom`.
"""
derivative_order(eom::HarmonicEquation, var::Num) = derivative_orders(eom)[var]

"The order of the highest slow-time derivative of each harmonic variable of `eom`."
function derivative_orders(eom::HarmonicEquation)
    return derivative_orders(eom.equations, get_variables(eom))
end

"The highest slow-time derivative of each variable of `eom`, at least the first."
function highest_derivatives(eom::HarmonicEquation)
    T = get_independent_variables(eom)[1]
    return Num[d(u, T, max(n, 1)) for (u, n) in derivative_orders(eom)]
end

"""
$(TYPEDSIGNATURES)

Non-mutating version of [`rearrange_standard!`](@ref).
"""
rearrange_standard(eom::HarmonicEquation) = rearrange_standard!(copy(eom))

"""
$(TYPEDSIGNATURES)
Check if `eom` is rearranged to the standard form, such that the highest derivatives of the variables are on one side.
"""
function is_rearranged(eom::HarmonicEquation)
    dvar = highest_derivatives(eom)
    lhs = getfield.(eom.equations, :lhs)
    rhs = getfield.(eom.equations, :rhs)

    HB_bool = isequal(rhs, dvar)
    hopf_bool = any(hv -> hv.kind == LimitCycleFrequency, eom.variables)
    MF_bool = !any(occurs_in(dv, l) for dv in dvar, l in lhs)

    return HB_bool || hopf_bool || MF_bool
end

"""
$(TYPEDSIGNATURES)

(Re)-declare the variables of `eom` in module scope.
"""
function declare_variables(eom::HarmonicEquation)
    vars_orig = get_variables(eom)
    return declare_variable.(var_name.(vars_orig))
end
