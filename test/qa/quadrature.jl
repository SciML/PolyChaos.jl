using JET, PolyChaos, Test

JET.@test_opt target_modules = (PolyChaos,) fejer2(64)
JET.@test_opt target_modules = (PolyChaos,) clenshaw_curtis(64)

if Sys.WORD_SIZE == 64
    @testset "Large-order quadrature allocations" begin
        fejer2(65_536)
        clenshaw_curtis(65_536)
        @test (@allocated fejer2(65_536)) <= 7_750_000
        @test (@allocated clenshaw_curtis(65_536)) <= 9_800_000
    end
end
