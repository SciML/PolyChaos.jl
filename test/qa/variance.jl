using JET, PolyChaos

basis = MultiOrthoPoly([GaussOrthoPoly(2; Nrec = 4), GaussOrthoPoly(2; Nrec = 4)], 2)
coefficients = ones(dim(basis))
# Error construction in evaluate's assertion paths is not on the variance hot path.
check_calls(f) = f !== AssertionError
JET.@test_opt target_modules = (PolyChaos,) function_filter = check_calls var(coefficients, basis)
