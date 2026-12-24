# common.jl — shared helpers for the chapter checks.
#
# Every check script in `checks/` starts with
#
#     include(joinpath(dirname(Base.active_project()), "common.jl"))
#
# and prints a markdown-ish transcript that is pasted into the chapter's
# "Checks" block and stored under `checks/output/`.
#
# Nothing here computes physics; it only formats output and records the
# environment so that a transcript is self-describing.

using LinearAlgebra
using Printf
using Random

const CHECK_SEED = 20_261_029

"""Print a banner with julia and package versions, then the seed."""
function banner(name)
    println("# ", name)
    println()
    println("- Julia ", VERSION)
    for p in ("ITensors", "ITensorMPS", "KrylovKit")
        isdefined(@__MODULE__, Symbol(p)) || continue
        m = getfield(@__MODULE__, Symbol(p))
        println("- ", p, " ", pkgversion(m))
    end
    println("- BLAS threads ", BLAS.get_num_threads(), "; seed ", CHECK_SEED)
    println()
    Random.seed!(CHECK_SEED)
    return nothing
end

"""Section header."""
function sec(title)
    println()
    println("## ", title)
    println()
    return nothing
end

"""One row of a table: label, value, optional note."""
function row(label, value, note = "")
    s = @sprintf("%-46s %-24s", label, value)
    println(rstrip(note == "" ? s : string(s, "  ", note)))
    return nothing
end

"""Format a float in scientific notation with a fixed width."""
fmt(x::Real) = @sprintf("%.6e", float(x))
fmt(x) = string(x)

"""Relative difference |a-b|/max(|a|,|b|), with the zero case handled."""
function reldiff(a, b)
    s = max(abs(a), abs(b))
    return s == 0 ? 0.0 : abs(a - b) / s
end

"""Frobenius norm of a dense tensor reshaped as a vector."""
tnorm(A) = norm(vec(collect(A)))

"""Signed log10 of a positive number, for compact reporting of very small
quantities. Returns -Inf for zero."""
slog10(x) = x == 0 ? -Inf : log10(abs(x))

"""Return `(value, unit)` so that `value` is O(1) when printed with `unit`."""
function sci(x)
    x == 0 && return (0.0, 1.0)
    e = floor(Int, log10(abs(x)))
    return (x / 10.0^e, 10.0^e)
end

"""Print a summary line separating sections of a long transcript."""
function sep()
    println("\n---")
    return nothing
end

# ---------------------------------------------------------------------------
# Typed measurement and operator-class invariants (enforcing Table 2.4 and
# residual/tolerance measurement rules via Julia's type system).
# ---------------------------------------------------------------------------

abstract type OperatorClass end
struct TrapezoidHPD <: OperatorClass end
struct StageNonNormal <: OperatorClass end

supports_cg(::TrapezoidHPD) = true
supports_cg(::StageNonNormal) = false

required_krylov(::TrapezoidHPD) = :cg_or_gmres
required_krylov(::StageNonNormal) = :gmres

"""Validate that `solver` (`:cg`, `:gmres`, `:minres`) is valid for `cls`
under the pinned KrylovKit 0.10.4 stack (no MINRES)."""
function assert_solver_compatible(cls::OperatorClass, solver::Symbol)
    if solver === :minres
        throw(ArgumentError("KrylovKit 0.10.4 does not provide MINRES; use :gmres (or :cg for TrapezoidHPD)."))
    elseif solver === :cg && !supports_cg(cls)
        throw(ArgumentError("CG is invalid for $(typeof(cls)); use :gmres for non-normal stage operators."))
    elseif solver !== :cg && solver !== :gmres
        throw(ArgumentError("Unsupported solver :$solver; expected :cg or :gmres."))
    end
    return true
end

"""HPD margin `1 - c*(s - E0)` for the trapezoid operator `I + c*(H - s*I)`."""
safe_shift_margin(s::Real, E0::Real, c::Real) = 1.0 - float(c) * (float(s) - float(E0))
is_hpd_shift(s::Real, E0::Real, c::Real) = safe_shift_margin(s, E0, c) > 0.0
is_dominance_safe_shift(s::Real, E0::Real, dt::Real) =
    (float(s) >= float(E0)) && (float(s) < float(E0) + 2.0 / float(dt))

abstract type ToleranceSpec end
struct AbsResidualTol <: ToleranceSpec
    value::Float64
    function AbsResidualTol(v::Real)
        v >= 0 || throw(DomainError(v, "tolerance must be non-negative"))
        return new(float(v))
    end
end
struct RelResidualTol <: ToleranceSpec
    value::Float64
    function RelResidualTol(v::Real)
        v >= 0 || throw(DomainError(v, "tolerance must be non-negative"))
        return new(float(v))
    end
end
struct RelDiscardedWeightCutoff <: ToleranceSpec
    value::Float64
    function RelDiscardedWeightCutoff(v::Real)
        v >= 0 || throw(DomainError(v, "cutoff must be non-negative"))
        return new(float(v))
    end
end

"""Convert a relative discarded-weight `cutoff` into its O(sqrt(cutoff)) state-amplitude scale."""
amplitude_error_scale(c::RelDiscardedWeightCutoff) = sqrt(c.value)

"""Worst-case truncation-induced absolute residual floor `||b||_2 * kappa * sqrt(cutoff)`.
This is the residual floor caused by SVD truncation at `cutoff`, NOT a safe inner solver tolerance."""
function truncation_residual_floor(
    c::RelDiscardedWeightCutoff,
    kappa::Real;
    b_norm::Real = 1.0,
)
    kappa >= 1.0 || throw(DomainError(kappa, "condition number kappa must be >= 1"))
    b_norm > 0.0 || throw(DomainError(b_norm, "b_norm must be positive"))
    return AbsResidualTol(float(b_norm) * float(kappa) * amplitude_error_scale(c))
end

"""Safe inner linear-solver absolute residual tolerance `||b||_2 * sqrt(cutoff) / kappa`.
Guarantees solver-induced state error `<= ||A^-1|| * tol_abs` stays below the O(sqrt(cutoff)) truncation floor."""
function balanced_gmres_tol(
    c::RelDiscardedWeightCutoff,
    kappa::Real;
    b_norm::Real = 1.0,
)
    kappa >= 1.0 || throw(DomainError(kappa, "condition number kappa must be >= 1"))
    b_norm > 0.0 || throw(DomainError(b_norm, "b_norm must be positive"))
    return AbsResidualTol(float(b_norm) * amplitude_error_scale(c) / float(kappa))
end

"""Dimensionally consistent absolute GMRES tolerance bound for the stage system:
`||b||_2 * sqrt(cutoff) / (kappa_2(K_leg) * gamma_end)` where `gamma_end = max(1, h*DeltaE)`
for `:quadrature` endpoint reconstruction and `1.0` for `:modal`, `:hw`, and `:radau`.
Scales linearly with `b_norm` and is invariant under `K -> alpha*K, b -> alpha*b` (when `b_norm` scales as `alpha`)."""
function balanced_stage_tol(
    c::RelDiscardedWeightCutoff,
    kappa::Real,
    h_DeltaE::Real;
    b_norm::Real = 1.0,
    endpoint::Symbol = :quadrature,
)
    kappa >= 1.0 || throw(DomainError(kappa, "condition number kappa must be >= 1"))
    b_norm > 0.0 || throw(DomainError(b_norm, "b_norm must be positive"))
    gamma_end = if endpoint === :quadrature
        max(1.0, float(h_DeltaE))
    elseif endpoint in (:modal, :hw, :radau)
        1.0
    else
        throw(ArgumentError("endpoint must be :quadrature, :modal, :hw, or :radau, got :$endpoint"))
    end
    return AbsResidualTol(float(b_norm) * amplitude_error_scale(c) / (float(kappa) * gamma_end))
end

"""Compute residual directly as `norm(b - A * x)` (never the expanded quadratic form)."""
direct_residual(A::AbstractMatrix, x::AbstractVector, b::AbstractVector) = norm(b - A * x)
relative_residual(A::AbstractMatrix, x::AbstractVector, b::AbstractVector) =
    direct_residual(A, x, b) / norm(b)
direct_eigen_residual(H::AbstractMatrix, psi::AbstractVector, E::Real) = norm(H * psi - E * psi)

"""Paired reported vs. recomputed diagnostic quantity (never conflated)."""
struct DualQuantity{T<:Real}
    label::String
    reported::T
    recomputed::T
end

format_dual(q::DualQuantity) =
    "$(q.label): reported=$(fmt(q.reported)), recomputed=$(fmt(q.recomputed))"

"""Inspect `info.converged` explicitly; throws unless `allow_unconverged=true`."""
function check_converged!(info; allow_unconverged::Bool = false)
    conv = getproperty(info, :converged)
    ok = conv isa Bool ? conv : (conv > 0)
    if !ok && !allow_unconverged
        throw(ErrorException("Iterative solver did not converge (info.converged=$(conv))."))
    end
    return ok
end
