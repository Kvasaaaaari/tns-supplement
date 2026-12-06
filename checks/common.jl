# common.jl — shared helpers for the chapter checks.
#
# Every check script in `checks/` starts with
#
#     include(joinpath(@__DIR__, "common.jl"))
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
