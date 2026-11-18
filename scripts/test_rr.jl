# --------------------------------------------------------------------------------
#       Relative error of the proposed estimators as a function of the recurrence
#   rate (RR).
#
#   For each system we generate NUM_INITIAL_CONDITIONS time series with
#   DEFAULT_TIMESERIES_LENGTH points:
#   - Gaussian white noise (GWN)
#   - Hénon map
#   - Lorenz system
#   - Harmonic oscillator
#
#   For each target RR in RR_RANGE, the threshold ε is obtained from the RR via
#   RecurrenceAnalysis' definition of `GlobalRecurrenceRate` (the RR-quantile of the
#   full distance matrix), i.e. exactly `recurrence_threshold(GlobalRecurrenceRate(rr), x)`.
#
#   The script is split in independent stages, each with its own checkpoint (one file
#   per initial condition in `data/raw/<TAG>/`). Re-running the script skips anything
#   already computed, so it can be interrupted and resumed at any time.
#
#     inputs  → time series + thresholds ε(RR)            (fast)
#     ref     → reference values from the full RP          (RecurrenceAnalysis.jl, SLOW)
#     rma     → proposed estimators                        (RecurrenceMicrostatesAnalysis.jl, fast)
#     plot    → aggregate into `data/results_<TAG>.bson` and generate the figures
#
#   `ref` and `rma` only depend on `inputs`, not on each other.
#
#   Usage (from the project root):
#       julia --threads=auto scripts/test_rr.jl            # all stages
#       julia --threads=auto scripts/test_rr.jl ref        # only one (or more) stage(s)
#       julia scripts/test_rr.jl rma plot
#
#   Optional environment variables (handy for quick checks):
#       TEST_RR_NIC  number of initial conditions   (default NUM_INITIAL_CONDITIONS)
#       TEST_RR_LEN  time series length             (default DEFAULT_TIMESERIES_LENGTH)
#       TEST_RR_TAG  name of the output folder/file (default "test_rr")
# --------------------------------------------------------------------------------
using DrWatson
@quickactivate "Length based RMA"
include(projectdir("settings.jl"))
# --------------------------------------------------------------------------------
using BSON
using CairoMakie
using Colors
using Distributions
using DynamicalSystemsBase
using LaTeXStrings
using PredefinedDynamicalSystems
using ProgressMeter
using Random
using RecurrenceAnalysis
using RecurrenceMicrostatesAnalysis
using Statistics
# --------------------------------------------------------------------------------
include(srcdir("measures.jl"))
include(srcdir("rmt.jl"))
# --------------------------------------------------------------------------------
#       Settings
const RR_RANGE = range(0.01, 0.99; length = 99)

const NIC = parse(Int, get(ENV, "TEST_RR_NIC", string(NUM_INITIAL_CONDITIONS)))
const NLEN = parse(Int, get(ENV, "TEST_RR_LEN", string(DEFAULT_TIMESERIES_LENGTH)))
const TAG = get(ENV, "TEST_RR_TAG", "test_rr")
const BASE_SEED = 2026

const SYSTEMS = ["gwn", "henon", "lorenz", "ho"]
const SYSTEM_LABELS = ["GWN", "Hénon", "Lorenz", "Harmonic osc."]
const NSYS = length(SYSTEMS)
const NRR = length(RR_RANGE)

#   Measures: k = 1 → average diagonal length, 2 → trapping time, 3 → mean recurrence time
#   Minimum line length: n = 1 → ℓmin = 1, n = 2 → ℓmin = 2
const MEASURE_NAMES = ["Average diagonal length", "Trapping time", "Mean recurrence time"]

const RAW_DIR = datadir("raw", TAG)
mkpath(RAW_DIR)

input_file(i) = joinpath(RAW_DIR, "input_$(i).bson")
ref_file(i) = joinpath(RAW_DIR, "ref_$(i).bson")
rma_file(i) = joinpath(RAW_DIR, "rma_$(i).bson")
# --------------------------------------------------------------------------------
#       Checkpoint helpers
#   Writes go to a temporary file that is then renamed, so an interrupted run never
#   leaves a half-written checkpoint behind.
function safe_save(path::String, data::Dict{Symbol, Any})
    tmp = path * ".tmp"
    BSON.bson(tmp, data)
    mv(tmp, path; force = true)
    return nothing
end

#   Returns the checkpoint content, or `nothing` if it does not exist / is unreadable
#   (an unreadable file is deleted so that it is recomputed).
function safe_load(path::String)
    isfile(path) || return nothing
    try
        return BSON.load(path)
    catch err
        @warn "Corrupted checkpoint, it will be recomputed." path err
        rm(path; force = true)
        return nothing
    end
end

done(path) = safe_load(path) !== nothing
# --------------------------------------------------------------------------------
#       Time series
function harmonic_oscilator!(du, u, p, _)
    ω = p
    x, v = u
    du[1] = v
    du[2] = -(ω^2) * x
end

function generate_series(i::Int)
    rng = Xoshiro(BASE_SEED + i)

    gwn = StateSpaceSet(rand(rng, Normal(0, 1), NLEN))

    henon = nothing
    while true
        sys = PredefinedDynamicalSystems.henon(rand(rng, Uniform(0, 1), 2); a = henon_params[1], b = henon_params[2])
        henon, _ = trajectory(sys, NLEN; Ttr = TRANSIENT_TIME)
        henon = henon[1:NLEN]
        all(isfinite, Iterators.flatten(henon)) && break
    end

    sys = PredefinedDynamicalSystems.lorenz(rand(rng, Uniform(0, 1), 3); σ = lorenz_params[1], β = lorenz_params[2], ρ = lorenz_params[3])
    lorenz, _ = trajectory(sys, NLEN * 0.2 + 1; Ttr = TRANSIENT_TIME * 0.2, Δt = 0.2)
    lorenz = lorenz[1:NLEN]

    sys = CoupledODEs(harmonic_oscilator!, rand(rng, 2), ho_params)
    ho, _ = trajectory(sys, NLEN * 0.01 + 1; Ttr = TRANSIENT_TIME * 0.01, Δt = 0.01)
    ho = ho[1:NLEN]

    return [gwn, henon, lorenz, ho]
end

load_series(input) = [StateSpaceSet(m) for m in input[:series]]
# --------------------------------------------------------------------------------
#       Thresholds from the recurrence rate.
#   `recurrence_threshold(GlobalRecurrenceRate(rr), x)` computes
#   `quantile(vec(distancematrix(x)), rr)`. Calling it for every RR would rebuild and
#   re-sort the distance matrix NRR times, so we build it once, sort it, and take all
#   quantiles from the sorted vector (same result).
function thresholds_from_rr(x::StateSpaceSet, rrs)
    d = sort!(vec(Matrix(distancematrix(x))))
    return [quantile(d, rr; sorted = true) for rr in rrs]
end

const THRESHOLD_CHECKED = Ref(false)
function check_thresholds(x::StateSpaceSet, ε::Vector{Float64})
    THRESHOLD_CHECKED[] && return
    for j in (1, NRR ÷ 2, NRR)
        ε_ref = recurrence_threshold(GlobalRecurrenceRate(RR_RANGE[j]), x)
        @assert isapprox(ε[j], ε_ref; rtol = 1e-12) "Threshold mismatch with RecurrenceAnalysis: $(ε[j]) ≠ $(ε_ref)."
    end
    THRESHOLD_CHECKED[] = true
end
# ================================================================================
#       Stage 0: inputs (time series + thresholds)
# ================================================================================
function stage_inputs()
    pending = [i for i in 1:NIC if !done(input_file(i))]
    println("[inputs] $(NIC - length(pending))/$(NIC) already done.")
    isempty(pending) && return

    p = Progress(length(pending) * NSYS; desc = "[inputs] ", showspeed = true)
    for i in pending
        series = generate_series(i)
        ε = Matrix{Float64}(undef, NRR, NSYS)
        for s in 1:NSYS
            ε[:, s] = thresholds_from_rr(series[s], RR_RANGE)
            s == 1 && check_thresholds(series[s], ε[:, s])
            next!(p; showvalues = [("IC", "$(i)/$(NIC)"), ("system", SYSTEM_LABELS[s])])
        end
        safe_save(input_file(i), Dict{Symbol, Any}(
            :series => [Matrix(x) for x in series],
            :ε => ε,
            :rr_range => collect(RR_RANGE),
        ))
    end
    finish!(p)
end
# ================================================================================
#       Stage 1: reference values from the recurrence plot (RecurrenceAnalysis.jl)
# ================================================================================
function stage_ref()
    available = [i for i in 1:NIC if done(input_file(i))]
    pending = [i for i in available if !done(ref_file(i))]
    println("[ref] $(length(available) - length(pending))/$(NIC) already done; $(length(pending)) to compute using $(Threads.nthreads()) thread(s).")
    isempty(pending) && return

    inner_parallel = Threads.nthreads() == 1 ? false : (length(pending) < Threads.nthreads())
    p = Progress(length(pending) * NSYS * NRR; desc = "[ref] ", showspeed = true, dt = 1.0)
    ics_done = Threads.Atomic{Int}(length(available) - length(pending))

    Threads.@threads :dynamic for i in pending
        input = safe_load(input_file(i))
        series = load_series(input)
        ε = input[:ε]

        ref = fill(NaN, NRR, NSYS, 3, 2)
        rr_rp = fill(NaN, NRR, NSYS)

        for s in 1:NSYS, j in 1:NRR
            rp = RecurrenceMatrix(series[s], ε[j, s]; parallel = inner_parallel)

            rr_rp[j, s] = recurrencerate(rp; theiler = 0)

            ref[j, s, 1, 1] = dl_average(rp.data; lmin = 1, theiler = 0)
            ref[j, s, 1, 2] = dl_average(rp.data; lmin = 2, theiler = 0)

            ref[j, s, 2, 1] = trappingtime(rp; lmin = 1, theiler = 0)
            ref[j, s, 2, 2] = trappingtime(rp; lmin = 2, theiler = 0)

            ref[j, s, 3, 1] = mean_recurrence_time_v2(rp; wmin = 1)
            ref[j, s, 3, 2] = mean_recurrence_time_v2(rp; wmin = 2)

            next!(p; showvalues = [
                ("ICs finished", "$(ics_done[])/$(NIC)"),
                ("last step", "IC $(i), $(SYSTEM_LABELS[s]), RR = $(round(RR_RANGE[j]; digits = 2))"),
            ])
        end

        safe_save(ref_file(i), Dict{Symbol, Any}(:ref => ref, :rr_rp => rr_rp))
        Threads.atomic_add!(ics_done, 1)
    end
    finish!(p)
end
# ================================================================================
#       Stage 2: proposed estimators (RecurrenceMicrostatesAnalysis.jl + src/)
# ================================================================================
function stage_rma()
    available = [i for i in 1:NIC if done(input_file(i))]
    pending = [i for i in available if !done(rma_file(i))]
    println("[rma] $(length(available) - length(pending))/$(NIC) already done; $(length(pending)) to compute.")
    isempty(pending) && return

    p = Progress(length(pending) * NSYS * NRR; desc = "[rma] ", showspeed = true, dt = 0.5)
    for i in pending
        input = safe_load(input_file(i))
        series = load_series(input)
        ε = input[:ε]

        est = fill(NaN, NRR, NSYS, 3, 2)
        params = fill(NaN, NRR, NSYS, 2)   # 1 → RR, 2 → RME / 9

        for s in 1:NSYS, j in 1:NRR
            x, e = series[s], ε[j, s]

            params[j, s, 1] = complexity(RecurrenceRate(e), x)
            params[j, s, 2] = RecurrenceMicrostatesAnalysis.entropy(RecurrenceMicrostates(e, 3), x) / 9

            est[j, s, 1, 1] = complexity(RecurrenceAverageDiagonal(1, e), x)
            est[j, s, 1, 2] = complexity(RecurrenceAverageDiagonal(2, e), x)

            est[j, s, 2, 1] = complexity(RecurrenceTrappingTime(1, e), x)
            est[j, s, 2, 2] = complexity(RecurrenceTrappingTime(2, e), x)

            est[j, s, 3, 1] = complexity(RecurrenceMeanTime(1, e), x)
            est[j, s, 3, 2] = complexity(RecurrenceMeanTime(2, e), x)

            next!(p; showvalues = [("IC", "$(i)/$(NIC)"), ("system", SYSTEM_LABELS[s]), ("RR", round(RR_RANGE[j]; digits = 2))])
        end

        safe_save(rma_file(i), Dict{Symbol, Any}(:est => est, :params => params))
    end
    finish!(p)
end
# ================================================================================
#       Stage 3: aggregate + figures (same figures as scripts/rr_entropy/plot.jl)
# ================================================================================
const ERROR_CUTOFF = 1.0   # relative errors above this are discarded (as in plot.jl)

function aggregate()
    ics = [i for i in 1:NIC if done(ref_file(i)) && done(rma_file(i))]
    isempty(ics) && error("No initial condition has both `ref` and `rma` results yet.")
    length(ics) < NIC && @warn "Only $(length(ics))/$(NIC) initial conditions are complete; aggregating those."

    nic = length(ics)
    ε = Array{Float64, 3}(undef, nic, NRR, NSYS)
    rr_rp = Array{Float64, 3}(undef, nic, NRR, NSYS)
    ref = Array{Float64, 5}(undef, nic, NRR, NSYS, 3, 2)
    est = Array{Float64, 5}(undef, nic, NRR, NSYS, 3, 2)
    params = Array{Float64, 4}(undef, nic, NRR, NSYS, 2)

    for (m, i) in enumerate(ics)
        ε[m, :, :] = safe_load(input_file(i))[:ε]
        r = safe_load(ref_file(i))
        ref[m, :, :, :, :] = r[:ref]
        rr_rp[m, :, :] = r[:rr_rp]
        e = safe_load(rma_file(i))
        est[m, :, :, :, :] = e[:est]
        params[m, :, :, :] = e[:params]
    end

    rr_range = collect(RR_RANGE)
    BSON.@save datadir("results_$(TAG).bson") rr_range ics ε rr_rp ref est params
    println("[plot] Saved $(datadir("results_$(TAG).bson")) ($(nic) initial conditions).")

    return (; rr_range, ics, ε, rr_rp, ref, est, params)
end

#   Statistics over the finite errors only (a single NaN no longer erases a point).
function error_stats(ref::AbstractVector, est::AbstractVector)
    err = abs.(est .- ref) ./ abs.(ref)
    err = filter(e -> isfinite(e) && e ≤ ERROR_CUTOFF, err)
    isempty(err) && return (NaN, NaN, NaN)
    return (mean(err), quantile(err, 0.1), quantile(err, 0.9))
end

#   `band!` on a log axis breaks (diagonal artifacts) when a bound is ≤ 0 or NaN:
#   log10(0) = -Inf. Draw the band only over contiguous segments with valid bounds.
function safe_band!(ax, x, lo, hi; kwargs...)
    ok = @. isfinite(x) & isfinite(lo) & isfinite(hi) & (lo > 0) & (hi > 0)
    i = 1
    while i ≤ length(ok)
        if ok[i]
            j = i
            while j < length(ok) && ok[j + 1]; j += 1; end
            j > i && band!(ax, x[i:j], lo[i:j], hi[i:j]; kwargs...)
            i = j + 1
        else
            i += 1
        end
    end
end

function stage_plot()
    res = aggregate()
    set_theme!(
        font = "Arial",
        Axis = (
            xgridvisible = false,
            ygridvisible = false,
            topspinevisible = false,
            rightspinevisible = false,
            xgridcolor = (:black, 0.1),
            ygridcolor = (:black, 0.1),
            xgridwidth = 1.0,
            ygridwidth = 1.0,
        )
    )

    # (title, system index in SYSTEMS, row, column)
    panels = [
        (L"\textbf{(A) Gaussian white noise}", 1, 1, 1),
        (L"\textbf{(B) Hénon map}", 2, 1, 2),
        (L"\textbf{(C) Lorenz system}", 3, 2, 1),
        (L"\textbf{(D) Harmonic oscillator, } x", 4, 2, 2),
    ]

    x = res.rr_range
    for k in 1:3
        fig = Figure(size = (1200, 680))

        for (title, s, row, col) in panels
            ax = Axis(fig[row, col], xlabel = L"\text{Recurrence rate}~(RR)", ylabel = L"\text{Relative error}", title = title, yscale = log10)
            vspan!(ax, 0.1, 0.8, color = (:gray, 0.15))

            stats = [[error_stats(res.ref[:, j, s, k, n], res.est[:, j, s, k, n]) for j in eachindex(x)] for n in 1:2]
            y = [getindex.(stats[n], 1) for n in 1:2]
            lo = [getindex.(stats[n], 2) for n in 1:2]
            hi = [getindex.(stats[n], 3) for n in 1:2]

            safe_band!(ax, x, lo[1], hi[1], color = (:blue, 0.08))
            safe_band!(ax, x, lo[2], hi[2], color = (:orangered4, 0.08))

            scatterlines!(ax, x, y[1], label = L"\ell_{min}=1", color = :blue, marker = :utriangle, markersize = 8, strokecolor = :blue, strokewidth = 1, markercolor = (:white, 0.0), linewidth = 0.8)
            scatterlines!(ax, x, y[2], label = L"\ell_{min}=2", color = :orangered4, marker = :rect, markersize = 8, strokecolor = :orangered4, strokewidth = 1, markercolor = (:white, 0.0), linewidth = 0.8)

            hlines!(ax, 0.05, linestyle = :dash, color = :black, label = L"\text{Error} = 5\%")
            xlims!(ax, 0, 1)

            axislegend(ax, position = :rt)
        end

        Label(fig[0, :], MEASURE_NAMES[k], fontsize = 18, font = :bold)

        save(plotsdir("$(TAG)_k=$(k).png"), fig; px_per_unit = 6)
        save(plotsdir("$(TAG)_k=$(k).pdf"), fig)
        println("[plot] Saved $(plotsdir("$(TAG)_k=$(k)")).{png,pdf}")
    end
end
# ================================================================================
#       Main
# ================================================================================
const STAGES = ["inputs", "ref", "rma", "plot"]

function main(args)
    stages = isempty(args) || "all" in args ? STAGES : filter(in(args), STAGES)
    for st in args
        st in STAGES || st == "all" || error("Unknown stage `$(st)`. Valid: $(join(STAGES, ", ")), all.")
    end
    println("TAG = $(TAG), NIC = $(NIC), length = $(NLEN), #RR = $(NRR), threads = $(Threads.nthreads())")

    # `ref` and `rma` need the inputs; generating them is cheap and idempotent.
    if ("ref" in stages || "rma" in stages) && !("inputs" in stages)
        stages = ["inputs"; stages]
    end

    for (n, st) in enumerate(stages)
        printstyled("\n━━━ Stage $(n)/$(length(stages)): $(st) ━━━\n"; color = :cyan, bold = true)
        st == "inputs" && stage_inputs()
        st == "ref" && stage_ref()
        st == "rma" && stage_rma()
        st == "plot" && stage_plot()
    end
end

main(ARGS)
