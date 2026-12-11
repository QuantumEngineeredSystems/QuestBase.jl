"""
$(TYPEDEF)

Holds differential equation(s) of motion and a set of harmonics to expand each variable.
This is the primary input for `HarmonicBalance.jl`. After inputting the equations,
the harmonics ansatz needs to be specified using `add_harmonic!`.

Each variable has an equation of its own order, any order, and is real or complex. A
complex variable `a`, declared as `@variables a(t)::Complex`, is held by its real and
imaginary parts `aᵣ(t)` and `aᵢ(t)`, which replace `real(a)` and `imag(a)` everywhere and
carry the real and imaginary parts of its equation. `complex_variables` assigns them to `a`.

# Fields
$(TYPEDFIELDS)

## Example
```julia-repl
julia> @variables t, x(t), y(t), ω0, ω, F, k;

# equivalent ways to enter the simple harmonic oscillator
julia> DifferentialEquation(d(x,t,2) + ω0^2 * x - F * cos(ω*t), x);
julia> DifferentialEquation(d(x,t,2) + ω0^2 * x ~ F * cos(ω*t), x);

# two coupled oscillators, one of them driven
julia> DifferentialEquation(
    [d(x,t,2) + ω0^2 * x - k*y, d(y,t,2) + ω0^2 * y - k*x] .~ [F * cos(ω*t), 0], [x,y]
);

# a first-order logistic equation with a modulated growth rate
julia> DifferentialEquation(d(x,t) ~ (1 + F * cos(ω*t)) * x - x^2, x);

# a driven Kerr cavity, a complex first-order equation
julia> @variables a(t)::Complex, κ;
julia> DifferentialEquation(d(a,t) ~ -im * ω0 * a - κ/2 * a - im * k * conj(a) * a * a + F, a);
```
"""
mutable struct DifferentialEquation
    """Assigns to each variable an equation of motion."""
    equations::OrderedDict{Num,Equation}
    """Assigns to each variable a set of harmonics."""
    harmonics::OrderedDict{Num,OrderedSet{Num}}
    """Assigns to each complex variable its real and imaginary parts, see above."""
    complex_variables::OrderedDict{Num,Tuple{Num,Num}}

    function DifferentialEquation(eqs)
        return new(
            eqs,
            OrderedDict(var => OrderedSet() for var in keys(eqs)),
            OrderedDict{Num,Tuple{Num,Num}}(),
        )
    end

    function DifferentialEquation()
        return new(
            OrderedDict{Num,Equation}(),
            OrderedDict{Num,OrderedSet{Num}}(),
            OrderedDict{Num,Tuple{Num,Num}}(),
        )
    end

    function DifferentialEquation(eqs::Vector{Equation}, vars::Vector{Num})
        if length(eqs) != length(vars)
            throw(ArgumentError("The number of equations and variables are not the same."))
        end
        return DifferentialEquation(OrderedDict(zip(vars, eqs)))
    end

    function DifferentialEquation(exprs::Vector{Num}, vars::Vector{Num})
        return DifferentialEquation(exprs .~ Int(0), vars)
    end

    function DifferentialEquation(eq::Equation, var::Num)
        typerhs = typeof(eq.rhs)
        typelhs = typeof(eq.lhs)
        if eq.rhs isa AbstractVector || eq.lhs isa AbstractVector
            throw(
                ArgumentError(
                    "The equation is of the form $(typerhs)~$(typelhs) is not supported.
                    Commenly one forgot to broadcast the equation symbol `~`."
                ),
            )
        end
        return DifferentialEquation([eq], [var])
    end
    function DifferentialEquation(eq::Equation, vars::Vector{Num})
        typerhs = typeof(eq.rhs)
        typelhs = typeof(eq.lhs)
        return throw(
            ArgumentError(
                "The variables are of type $(typeof(vars)). Whereas you gave one equation of
                type $(typerhs)~$(typelhs). Commenly one forgot to broadcast the equation symbol `~`.",
            ),
        )
    end
    DifferentialEquation(lhs::Num, var::Num) = DifferentialEquation([lhs ~ Int(0)], [var])
end

"""
$(TYPEDSIGNATURES)

The system of the equations `eqs` of the variables `vars`, real or complex. The equation of a
complex variable, such as `d(a, t) ~ -im * Δ * a + F`, holds its real and imaginary parts, as
does that of a real variable that involves complex ones, such as `g * conj(a) * a`; the
imaginary part of the latter must vanish.
"""
function DifferentialEquation(eqs::AbstractVector, vars::AbstractVector)
    length(eqs) == length(vars) ||
        throw(ArgumentError("The number of equations and variables are not the same."))
    diff_eq = DifferentialEquation()
    rules = Dict{Num,Num}()
    split = [complex_equation(eq) for eq in eqs]
    highest = maximum(Iterators.flatten(split); init=0) do e
        return maximum(count_derivatives, Symbolics.get_variables(e); init=0)
    end
    for var in vars
        var isa Complex{Num} && !isequal(var.im, 0) || continue
        natural = Num(only(arguments(unwrap(var.re))))
        t = only(arguments(unwrap(natural)))
        name = var_name(natural)
        parts = (declare_variable(name * "ᵣ", Num(t)), declare_variable(name * "ᵢ", Num(t)))
        diff_eq.complex_variables[natural] = parts
        # `substitute` does not reach into derivatives, which therefore have rules of their own
        for (part, symbol) in zip((var.re, var.im), parts), k in 0:highest
            rules[d(part, Num(t), k)] = d(symbol, Num(t), k)
        end
    end
    for (eq, var) in zip(split, vars)
        # folding evaluates the constants the split leaves, such as `exp(0)` from `exp(-iωt)`,
        # and the parity of cosine and sine those of `exp(-iωt)`, such as `sin(-ωt)`
        real_parts = map(eq) do e
            folded = Symbolics.substitute(e, rules; fold=Val(true))
            return trig_parity(folded.lhs) ~ trig_parity(folded.rhs)
        end
        if var isa Complex{Num} && !isequal(var.im, 0)
            length(real_parts) == 2 || throw(
                ArgumentError("The equation of the complex variable $var is real: $eq.")
            )
            natural = Num(only(arguments(unwrap(var.re))))
            for (part, e) in zip(diff_eq.complex_variables[natural], real_parts)
                diff_eq.equations[part] = e
                diff_eq.harmonics[part] = OrderedSet{Num}()
            end
        else
            x = var isa Complex{Num} ? var.re : var
            imaginary = real_parts[2:end]
            all(e -> isequal(Num(Symbolics.expand(e.lhs - e.rhs)), Num(0)), imaginary) ||
                throw(
                    ArgumentError(
                        "The equation of the real variable $x has an imaginary part: \
                    $(only(imaginary))."
                    ),
                )
            diff_eq.equations[x] = first(real_parts)
            diff_eq.harmonics[x] = OrderedSet{Num}()
        end
    end
    return diff_eq
end

DifferentialEquation(eq, var::Complex{Num}) = DifferentialEquation([eq], [var])

"`expr` with cosines and sines of negative arguments, such as `sin(-ωt)`, made even and odd."
function trig_parity(expr)
    flip = Postwalk() do x
        iscall(x) && operation(x) in (cos, sin) || return x
        arg = only(arguments(x))
        iscall(arg) && operation(arg) === (*) || return x
        any(a -> (v=unwrap_const(a); v isa Real && v < 0), arguments(arg)) || return x
        return operation(x) === cos ? cos(-arg) : -sin(-arg)
    end
    return wrap(flip(unwrap(expr)))
end

"The real and imaginary parts of an equation, or only its real part if it is real."
complex_equation(eq::Equation) = Equation[eq]
complex_equation(eq::AbstractVector{Equation}) = Equation[eq...]
complex_equation(eq::Num) = Equation[eq ~ 0]
complex_equation(eq::Complex{Num}) = Equation[real(eq) ~ 0, imag(eq) ~ 0]

function Base.copy(diff_eq::DifferentialEquation)
    new_eq = DifferentialEquation()
    new_eq.equations = copy(diff_eq.equations)
    new_eq.harmonics = OrderedDict{Num,OrderedSet{Num}}(
        var => copy(harmonics) for (var, harmonics) in diff_eq.harmonics
    )
    new_eq.complex_variables = copy(diff_eq.complex_variables)
    return new_eq
end

"show method of the type `DifferentialEquation`"
function Base.show(io::IO, diff_eq::DifferentialEquation)
    println(io, "System of ", length(keys(diff_eq.equations)), " differential equations")
    println(io, "Variables:       ", join(keys(diff_eq.equations), ", "))
    for (a, (re, im)) in diff_eq.complex_variables
        println(io, "Complex:         ", a, " = ", re, " + i ", im)
    end
    print(io, "Harmonic ansatz: ")
    imaginary_parts = [last(parts) for parts in values(diff_eq.complex_variables)]
    for var in keys(diff_eq.harmonics)
        any(isequal(var), imaginary_parts) && continue
        i = findfirst(parts -> isequal(first(parts), var), diff_eq.complex_variables)
        name = isnothing(i) ? string(var) : string(i)
        print(io, name, " => ", join(string.(diff_eq.harmonics[var]), ", "))
        print(io, ";   ")
    end
    println(io, "\n")
    return [println(io, eq) for eq in values(diff_eq.equations)]
end

"""
$(TYPEDSIGNATURES)

Return the dependent variables of `diff_eom`.
"""
Symbolics.get_variables(diff_eom::DifferentialEquation)::Vector{Num} =
    collect(keys(diff_eom.equations))

"""
$(TYPEDSIGNATURES)

Check if all equations in `diff_eom` are harmonic with respect to `t`. The function takes a
differential equation system `diff_eom` and a variable `t`, and returns `true` if all equations
are harmonic with respect to `t`, otherwise it returns `false`.
"""
QuestBase.is_harmonic(diff_eom::DifferentialEquation, t::Num)::Bool =
    all([is_harmonic(eq, t) for eq in values(diff_eom.equations)])

"""
$(TYPEDSIGNATURES)

Return the terms of `diff_eom` which are not polynomial in its variables, see
[`nonpolynomial_terms`](@ref). An empty result means every equation is a polynomial in the
variables and their derivatives, which averaging requires.
"""
function nonpolynomial_terms(diff_eom::DifferentialEquation)
    vars = get_variables(diff_eom)
    return unique(
        reduce(
            vcat,
            [nonpolynomial_terms(eq, vars) for eq in values(diff_eom.equations)];
            init=BasicSymbolic[],
        ),
    )
end

"""
$(TYPEDSIGNATURES)

Return the independent dependent variables of `diff_eom`.
"""
function get_independent_variables(diff_eom::DifferentialEquation)
    return Num.(flatten(unique([arguments(unwrap(x)) for x in keys(diff_eom.equations)])))
end

"""
$(TYPEDSIGNATURES)

Add the harmonic `ω` to the harmonic ansatz used to expand the variable `var` in `diff_eom`.

## Example

# define the simple harmonic oscillator and specify that x(t) oscillates with frequency ω
```julia-repl
julia> @variables t, x(t), y(t), ω0, ω, F, k;
julia> diff_eq = DifferentialEquation(d(x,t,2) + ω0^2 * x ~ F * cos(ω*t), x);
julia> add_harmonic!(diff_eq, x, ω) # expand x using ω

System of 1 differential equations
Variables:       x(t)
Harmonic ansatz: x(t) => ω;

(ω0^2)*x(t) + Differential(t)(Differential(t)(x(t))) ~ F*cos(t*ω)
```
"""
function add_harmonic!(diff_eom::DifferentialEquation, var::Num, ω)
    push!.(Ref(diff_eom.harmonics[var]), ω)
    return nothing
end

"""
$(TYPEDSIGNATURES)

Add the harmonic `ω` to the complex variable `var` of `diff_eom`, as the term
`(u + i v) e^{-iωt}` of its harmonic ansatz.
"""
function add_harmonic!(diff_eom::DifferentialEquation, var::Complex{Num}, ω)
    natural = Num(only(arguments(unwrap(var.re))))
    haskey(diff_eom.complex_variables, natural) ||
        throw(ArgumentError("$natural is not a complex variable of the system."))
    for part in diff_eom.complex_variables[natural]
        push!.(Ref(diff_eom.harmonics[part]), ω)
    end
    return nothing
end

"""
$(TYPEDSIGNATURES)

The order of the highest derivative of `var` in the equations of `diff_eom`.
"""
function derivative_order(diff_eom::DifferentialEquation, var::Num)
    return derivative_orders(diff_eom)[var]
end

"The order of the highest derivative of each variable of `diff_eom` in its equations."
function derivative_orders(diff_eom::DifferentialEquation)
    return derivative_orders(collect(values(diff_eom.equations)), get_variables(diff_eom))
end

"The order of the highest derivative of each of `vars` in the equations `eqs`, in one pass."
function derivative_orders(eqs::Vector{Equation}, vars::Vector{Num})
    orders = OrderedDict{Num,Int}(x => 0 for x in vars)
    for eq in eqs, node in Symbolics.get_variables(eq.lhs - eq.rhs)
        is_derivative(node) || continue
        x = Num(only(arguments(node)))
        haskey(orders, x) && (orders[x] = max(orders[x], count_derivatives(node)))
    end
    return orders
end

"""
$(TYPEDSIGNATURES)

Return the equations of `eom`.
"""
get_equations(eom::DifferentialEquation) = collect(values(eom.equations))

"""
$(TYPEDSIGNATURES)

Checks if the differential equations in `eom` are arranged in standard form, where the highest
derivative of each variable appears isolated on the left-hand side: the derivative of order
`degree` for every variable, or without `degree` that of its highest order in the system.
"""
function is_rearranged_standard(eom::DifferentialEquation, degree::Int)
    tvar = get_independent_variables(eom)[1]
    D = Differential(tvar)^degree
    return isequal(getfield.(values(eom.equations), :lhs), D.(get_variables(eom)))
end
function is_rearranged_standard(eom::DifferentialEquation)
    return isequal(getfield.(values(eom.equations), :lhs), highest_derivatives(eom))
end

"The highest derivative of each variable of `eom` in its equations."
function highest_derivatives(eom::DifferentialEquation)
    t = get_independent_variables(eom)[1]
    return Num[d(x, t, n) for (x, n) in derivative_orders(eom)]
end

"""
$(TYPEDSIGNATURES)

Rearrange the equations in `eom` such that the expressions in `new_lhs` appear isolated on the
left-hand sides. Modifies `eom` in place and returns it.
"""
function rearrange!(eom::DifferentialEquation, new_lhs::Vector{Num})
    soln = solve_linear_system(get_equations(eom), new_lhs)
    eom.equations = OrderedDict(zip(collect(keys(eom.equations)), new_lhs .~ soln))
    return eom
end

"""
$(TYPEDSIGNATURES)

Non-mutating version of [`rearrange!`](@ref).
"""
function rearrange(eom::DifferentialEquation, new_lhs::Vector{Num})
    return rearrange!(copy(eom), new_lhs)
end

"""
$(TYPEDSIGNATURES)

Rearrange `eom` to standard form, where the highest derivative of each variable appears
isolated on the left-hand side: the derivative of order `degree` for every variable, or
without `degree` that of its highest order in the system. Modifies `eom` in place and
returns it.
"""
function rearrange_standard!(eom::DifferentialEquation, degree::Int)
    tvar = get_independent_variables(eom)[1]
    D = Differential(tvar)^degree
    return rearrange!(eom, D.(get_variables(eom)))
end

"""
$(TYPEDSIGNATURES)

Rearrange `eom` to standard form, with the highest derivative of each variable in the system
isolated on the left-hand side. Modifies `eom` in place and returns it.
"""
function rearrange_standard!(eom::DifferentialEquation)
    return rearrange!(eom, highest_derivatives(eom))
end

"""
$(TYPEDSIGNATURES)

Non-mutating version of [`rearrange_standard!`](@ref).
"""
rearrange_standard(eom::DifferentialEquation) = rearrange_standard!(copy(eom))
function rearrange_standard(eom::DifferentialEquation, degree::Int)
    return rearrange_standard!(copy(eom), degree)
end

function get_variables_nums(vars::Vector{Num})
    return unique(flatten([Num.(get_variables(x)) for x in vars]))
end
