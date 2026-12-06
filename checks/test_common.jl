# Unit tests for typed measurement and operator-class invariants in checks/common.jl.
# Run: julia --project=checks checks/test_common.jl

using Test
include(joinpath(@__DIR__, "common.jl"))

@testset "OperatorClass dispatch" begin
    @test supports_cg(TrapezoidHPD()) === true
    @test supports_cg(StageNonNormal()) === false
    @test required_krylov(TrapezoidHPD()) === :cg_or_gmres
    @test required_krylov(StageNonNormal()) === :gmres
    @test assert_solver_compatible(TrapezoidHPD(), :cg)
    @test assert_solver_compatible(TrapezoidHPD(), :gmres)
    @test assert_solver_compatible(StageNonNormal(), :gmres)
    @test_throws ArgumentError assert_solver_compatible(StageNonNormal(), :cg)
    @test_throws ArgumentError assert_solver_compatible(TrapezoidHPD(), :minres)
    @test_throws ArgumentError assert_solver_compatible(StageNonNormal(), :minres)
end

@testset "Safe-shift window" begin
    E0 = -2.5
    dt = 1.0
    c = dt / 2
    @test safe_shift_margin(E0, E0, c) == 1.0
    @test is_hpd_shift(E0, E0, c)
    @test is_dominance_safe_shift(E0, E0, dt)
    @test is_dominance_safe_shift(E0 + 1.9, E0, dt)
    @test !is_hpd_shift(E0 + 2.0, E0, c)
    @test !is_dominance_safe_shift(E0 + 2.0, E0, dt)
    @test !is_dominance_safe_shift(E0 - 0.1, E0, dt)
end

@testset "Typed tolerances prevent raw tol vs cutoff comparison" begin
    t = AbsResidualTol(1e-12)
    c = RelDiscardedWeightCutoff(1e-10)
    @test isapprox(amplitude_error_scale(c), 1e-5; rtol = 1e-14)
    bal = balanced_gmres_tol(c, 5.0)
    @test bal isa AbsResidualTol
    @test isapprox(bal.value, 5e-5; rtol = 1e-14)
    @test_throws MethodError (t < c)
    @test_throws MethodError (c < t)
    @test_throws DomainError AbsResidualTol(-1e-12)
    @test_throws DomainError RelDiscardedWeightCutoff(-1e-10)
end

@testset "Direct residual avoids quadratic cancellation" begin
    A = [2.0 0.0; 0.0 3.0]
    x_true = [1.0, 1.0]
    b = A * x_true
    x_pert = x_true + [1e-10, -1e-10]
    r_dir = direct_residual(A, x_pert, b)
    @test r_dir > 1e-10
    @test isapprox(r_dir, norm(A * (x_pert - x_true)); rtol = 1e-12)
    @test isapprox(relative_residual(A, x_pert, b), r_dir / norm(b); rtol = 1e-12)
    @test direct_eigen_residual(A, [1.0, 0.0], 2.0) == 0.0
end

@testset "DualQuantity and convergence guard" begin
    dq = DualQuantity("residual", 1e-12, 3e-7)
    s = format_dual(dq)
    @test occursin("reported=", s) && occursin("recomputed=", s)
    @test check_converged!((; converged = 1)) === true
    @test check_converged!((; converged = true)) === true
    @test_throws ErrorException check_converged!((; converged = 0))
    @test check_converged!((; converged = 0); allow_unconverged = true) === false
end
