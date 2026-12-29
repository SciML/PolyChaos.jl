using JET, PolyChaos, Test

basis = MultiOrthoPoly([GaussOrthoPoly(2; Nrec = 4), GaussOrthoPoly(2; Nrec = 4)], 2)
coefficients = ones(dim(basis))
# Error construction in evaluate's assertion paths is not on the variance hot path.
check_calls(f) = f !== AssertionError
JET.@test_opt target_modules = (PolyChaos,) function_filter = check_calls var(coefficients, basis)
# The two linear, two pure quadratic, and one mixed norm sum to 1 + 1 + 2 + 2 + 1.
@test (@inferred var(coefficients, basis)) == 7.0

mixed_basis = MultiOrthoPoly([LegendreOrthoPoly(2; Nrec = 4), GaussOrthoPoly(2; Nrec = 4)], 2)
mixed_coefficients = ones(dim(mixed_basis))
# Legendre squared norms: 2, 2/3, 8/45. Gaussian squared norms: 1, 1, 2.
@test (@inferred var(mixed_coefficients, mixed_basis)) ≈ 2 + 4 + 2 * (2 / 3) + 8 / 45
