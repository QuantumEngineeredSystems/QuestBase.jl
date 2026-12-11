```@meta
CollapsedDocStrings = true
```

# API

```@contents
Pages = ["API.md"]
Depth = 2:3
```

## Classical harmonic systems

### Classical equations of motion in lab frame

```@docs
QuestBase.DifferentialEquation
QuestBase.rearrange_standard(::QuestBase.DifferentialEquation)
QuestBase.rearrange_standard!(::QuestBase.DifferentialEquation)
QuestBase.rearrange!
QuestBase.is_rearranged_standard
QuestBase.derivative_order
QuestBase.derivative_orders
QuestBase.get_equations
QuestBase.get_independent_variables(::QuestBase.DifferentialEquation)
QuestBase.get_variables(::QuestBase.DifferentialEquation)
QuestBase.natural_variables
QuestBase.natural_variable
QuestBase.parts
```

### Harmonics

```@docs
QuestBase.HarmonicVariable
QuestBase.HarmonicKind
QuestBase.kind_label
QuestBase.add_harmonic!
```

### Effective stroboscopic equations of motion in a rotating frame

```@docs
QuestBase.HarmonicEquation
QuestBase.source
QuestBase.source_type
QuestBase.get_independent_variables(::QuestBase.HarmonicEquation)
QuestBase.get_variables(::QuestBase.HarmonicEquation)
QuestBase.rearrange_standard(::QuestBase.HarmonicEquation)
QuestBase.rearrange_standard!(::QuestBase.HarmonicEquation)
QuestBase.rearrange
QuestBase.is_rearranged
QuestBase.substitute_all
```

## Symbolic Utilities

QuestBase contains a number of symbolic utilities to help with the symbolic manipulation of the equations of motion. These are function on the top of the Symbolics.jl package and are considered **non-public**.

```@docs
QuestBase.d
QuestBase.nonpolynomial_terms
QuestBase.is_polynomial
```

### Trigonometrics

```@docs
QuestBase.trig_reduce
QuestBase.is_trig
```

### Fourier projection

```@docs
QuestBase.fourier_terms
QuestBase.fourier_series
QuestBase.FourierComponent
```