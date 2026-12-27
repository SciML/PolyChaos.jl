using JET, PolyChaos

JET.@test_opt target_modules = (PolyChaos,) fejer2(64)
JET.@test_opt target_modules = (PolyChaos,) clenshaw_curtis(64)
