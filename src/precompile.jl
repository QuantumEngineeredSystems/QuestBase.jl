@compile_workload begin
    let
        symbolic_pipeline =
            () -> begin
                t = declare_variable("t")
                ω = declare_variable("ω")
                x = declare_variable("x", t)
                de = DifferentialEquation(d(x, t, 2) + ω^2 * x ~ cos(ω * t), x)
                add_harmonic!(de, x, ω)
                rearrange_standard!(de)
                fourier_series((cos(ω * t) + sin(ω * t))^2, t)
                fourier_terms(cos(ω * t)^2, t, [(ω, cos), (ω, sin)])
                drop_powers((x + ω)^3, [x], 2)
            end
        precompile(symbolic_pipeline, ())
    end
end
