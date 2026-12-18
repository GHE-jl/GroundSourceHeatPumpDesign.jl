# Simulation cases, in increasing order of complexity. See each function's docstring and the
# "Simulation cases" section of the documentation's modeling theory for what each one covers.
#   1.  Fixed COP/CAP, stationary (constant) flow rate.
#   2.  Temperature-dependent COP/CAP curves, stationary flow rate, with a small fixed-point loop on
#       the source EFT.
# Every case takes the part-load degradation coefficient `Cd` (see `part_load_COP`). With the
# `fluid` keyword (raw-input methods), the effective borehole resistance is recalculated at the mean
# fluid temperature (`_fluid_temperature_loop`).
#
# Each case has two `gshp_simulation` methods: one takes an already-computed ground response (the
# g-function `g` and effective borehole resistance `Rbe`), the other takes the field's raw
# geometry/soil/pipe inputs, computes the ground response once, and delegates to the first.

using GroundHeatExchanger: resistance_ULoop_effective, gfunction, FLSModel,
    fluid_temperature, inlet_temperature, outlet_temperature, fluid_property

"""
    _source_fluid_temperature(t, Qg, nb, H, g, Rbe, C, V, T0; ΔR=nothing)

Source fluid temperature entering (`T_in`) and leaving (`T_out`) a borehole field for a constant
flow rate `V`, from an already-computed g-function `g` and effective borehole resistance `Rbe`, by
stationary (FFT) convolution of the ground load `Qg` with `g`. `ΔR` is the change of the field
resistance `Rbe / (nb·H)` at each time step [K/W], when `Rbe` is recalculated at the fluid
temperature (`fluid` keyword, see [`_fluid_temperature_loop`](@ref)). See
[Conventions](@ref) for the `T_in`/`T_out` nomenclature. Shared by every
[`gshp_simulation`](@ref) method.
"""
function _source_fluid_temperature(t::AbstractVector{<:Real}, Qg::AbstractVector{<:Real},
    nb::Integer, H::Real, g::AbstractVector{<:Real}, Rbe::Real, C::Real, V::Real, T0::Real;
    ΔR=nothing)
    # Define inputs
    L = nb * H
    q = Qg ./ L

    # Compute the mean fluid temperature and the inlet/outlet split
    Tf = fluid_temperature(t, q, g, T0, Rbe)
    ΔR === nothing || (Tf = Tf .+ Qg .* ΔR)
    T_in = inlet_temperature(Tf, q, H, V, C)
    T_out = outlet_temperature(Tf, q, H, V, C)
    return T_in, T_out
end

"""
    _fluid_temperature_loop(simulate, V, nb, H, s, rb, ro, ri, ks, kg, kp, kf, cf, ρf, μf;
        fluid=nothing, η_pump=0.5, tol=0.05, max_iter=5)

Recalculation of the effective borehole resistance `Rb*` at the fluid temperature, and pumping
power, for the raw-input [`gshp_simulation`](@ref) methods. `simulate(ΔR)` runs the simulation
with the change of the field resistance `ΔR` [K/W] at each time step (`nothing` for none), and `V`
is the flow rate per borehole.

Without `fluid`, the simulation is run once with `Rb*` at the given fluid properties. With
`fluid = (name, percentage)` (e.g. `(:MPG, 20)`, see `fluid_property`), the fluid
properties and `Rb*` are recalculated at the mean fluid temperature `(T_in + T_out) / 2` of the
previous pass (linear interpolation on a 0.5 °C grid), and the simulation is repeated until the
mean fluid temperature changes by less than `tol` (at most `max_iter` passes). The fluid heat
capacity `ρf·cf` of the inlet/outlet split stays at the given value.

The pumping power ([`pumping_power`](@ref)) uses the viscosity and density at the same mean fluid
temperature, and is zero when the heat pumps are off (`Qb_hp = 0`). Returns the simulation output
merged with `P_pump` and `n_iter_fluid`.
"""
function _fluid_temperature_loop(simulate, V::Real, nb::Integer, H::Real, s::Real, rb::Real,
    ro::Real, ri::Real, ks::Real, kg::Real, kp::Real, kf::Real, cf::Real, ρf::Real, μf::Real;
    fluid=nothing, η_pump::Real=0.5, tol::Real=0.05, max_iter::Integer=5)
    # Fluid properties at a temperature, and Rb* for these properties
    props(T) = fluid === nothing ? (kf, cf, ρf, μf) :
        fluid_property(T, fluid[1]; percentage=fluid[2])
    Rbe(p) = resistance_ULoop_effective(V, H, s, rb, ro, ri, ks, kg, kp, p...)

    # Linear interpolation of `f(T)` at the temperatures `T`, on a 0.5 °C grid
    function on_grid(f, T)
        T_grid = floor(minimum(T)):0.5:(ceil(maximum(T)) + 0.5)
        f_grid = [f(Tg) for Tg in T_grid]
        k = clamp.(floor.(Int, (T .- T_grid[1]) ./ 0.5) .+ 1, 1, length(T_grid) - 1)
        w = (T .- T_grid[k]) ./ 0.5
        return (1 .- w) .* f_grid[k] .+ w .* f_grid[k .+ 1]
    end

    # First pass with Rb* at the given fluid properties
    res = simulate(nothing)
    T_mean = (res.T_in .+ res.T_out) ./ 2

    # Passes with Rb* at the mean fluid temperature of the previous pass
    n_iter_fluid = 1
    if fluid !== nothing
        converged, ΔT_mean = false, Inf
        for _ in 2:max_iter
            n_iter_fluid += 1
            ΔR = (on_grid(T -> Rbe(props(T)), T_mean) .- Rbe((kf, cf, ρf, μf))) ./ (nb * H)

            res = simulate(ΔR)
            T_mean_prev = T_mean
            T_mean = (res.T_in .+ res.T_out) ./ 2
            ΔT_mean = maximum(abs.(T_mean .- T_mean_prev))
            if ΔT_mean < tol
                converged = true
                break
            end
        end
        converged || @warn "The mean fluid temperature did not converge within $max_iter " *
            "passes of the Rb* recalculation (last change $(round(ΔT_mean; sigdigits=3)) °C)."
    end

    # Pumping power with the fluid properties at the mean fluid temperature, when the heat pumps run
    ρ_t = on_grid(T -> props(T)[3], T_mean)
    μ_t = on_grid(T -> props(T)[4], T_mean)
    P_pump = pumping_power.(V, nb, H, ri, ρ_t, μ_t; η=η_pump) .* (res.Qb_hp .!= 0)
    return merge(res, (; P_pump, n_iter_fluid))
end

"""
    _limit_weight(Tlim_at)

Where the operating limits `Tlim` apply, seen from the ground (not the heat pump), as the weight
`w` of `T = w·T_in + (1 - w)·T_out`: `:inlet` (`w = 1`, the heat-pump leaving fluid temperature,
LFT), `:outlet` (`w = 0`, the heat-pump entering fluid temperature, EFT) or `:mean` (`w = 1/2`).
"""
function _limit_weight(Tlim_at::Symbol)
    Tlim_at === :inlet && return 1.0
    Tlim_at === :outlet && return 0.0
    Tlim_at === :mean && return 0.5
    throw(ArgumentError("Tlim_at must be :inlet, :outlet or :mean, got :$Tlim_at"))
end

"""
    gshp_simulation(t, Qb, COP_heating, COP_cooling, CAP_heating, CAP_cooling, n_HP,
        nb, H, g, Rbe, cf, ρf, V, T0; Cd=0.0, ΔR=nothing)
    gshp_simulation(t, Qb, COP_heating, COP_cooling, CAP_heating, CAP_cooling, n_HP,
        xy, rb, H, D, ks, Cs, s, ro, ri, kg, kp, kf, cf, ρf, μf, V, T0; fluid=nothing,
        η_pump=0.5, kwargs...)

Case 1: The simplest GSHP simulation: building load to ground load with **fixed**
(temperature-independent) COP and CAP and a **stationary** (constant flow rate) ground response.
Any load on the building side beyond the installed capacity is simply unmet (`Qb_unmet`). With
`CAP_heating = CAP_cooling = Inf`, the heat pumps are uncapped (base case). The steps are:
1. capacity limit of the `n_HP` heat pumps ([`ground_load`](@ref));
2. number of active heat pumps and part-load COP ([`n_active_heat_pumps`](@ref),
    [`part_load_COP`](@ref));
3. ground load from the building load delivered by the heat pumps ([`ground_load`](@ref));
4. ground loop temperatures ([`_source_fluid_temperature`](@ref)).
See [Conventions](@ref) for the sign convention and `T_in`/`T_out` nomenclature.

The first method takes an already-computed g-function `g` and effective borehole resistance `Rbe`.
The second method takes the field's raw geometry/soil/pipe inputs, computes `g` and `Rbe` once via
`gfunction`/`resistance_ULoop_effective`, and calls the first method. It also
gives the pumping power and, with `fluid`, recalculates `Rbe` at the mean fluid temperature
([`_fluid_temperature_loop`](@ref)), which makes it a small fixed-point loop.
# Arguments
    - `t`: Time vector [s], uniformly spaced, matching `Qb`
    - `Qb`: Building thermal load [W], `> 0` heating, `< 0` cooling, same length as `t`
    - `COP_heating`, `COP_cooling`: Fixed nominal heating/cooling COP of one heat pump unit
    - `CAP_heating`, `CAP_cooling`: Fixed heating/cooling capacity of one heat pump unit [W]
    - `n_HP`: Number of installed heat pumps [-]
    - `nb`: Number of boreholes [-] (first method only; `size(xy, 1)` in the second)
    - `g`: Pre-computed g-function [°C.m/W], e.g. from `gfunction` (first method only)
    - `Rbe`: Pre-computed effective borehole thermal resistance [m.K/W], e.g. from
        `resistance_ULoop_effective` (first method only)
    - `xy`: Borehole coordinates (nb x 2) [m] (second method only)
    - `rb`: Borehole radius [m] (second method only)
    - `H`, `D`: Borehole depth and buried depth [m] (`D` second method only)
    - `ks`, `Cs`: Ground thermal conductivity [W/mK] and volumetric heat capacity [J/m3K] (second
        method only)
    - `s`: Shank spacing [m] (second method only)
    - `ro`, `ri`: Pipe outer/inner radius [m] (second method only)
    - `kg`, `kp`: Grout and pipe thermal conductivity [W/mK] (second method only)
    - `kf`, `cf`, `ρf`, `μf`: Fluid thermal conductivity [W/mK], specific heat [J/kgK], density
        [kg/m3] and dynamic viscosity [kg/(m.s)] (`kf`, `μf` second method only, from
        `fluid_property`)
    - `V`: Flow rate per borehole [m3/s]
    - `T0`: Undisturbed ground temperature [°C]
# Keywords
    - `Cd`: Part-load degradation coefficient of the heat pumps (default `0.0`, no degradation)
    - `ΔR`: Change of the field resistance `Rbe / (nb·H)` at each time step [K/W] (first method
        only, used by the `fluid` keyword of the second method)
    - `fluid`: Fluid `(name, percentage)` of `fluid_property`, e.g. `(:MPG, 20)`; when
        given, `Rbe` is recalculated at the mean fluid temperature (second method only)
    - `η_pump`: Pump efficiency of the pumping power (default `0.5`, second method only)
# Output
    Named tuple with fields:
    - `Qg`: Ground thermal load [W]
    - `Qb_hp`: Building load actually delivered by the heat pumps (Qb = Qb_hp+Qb_unmet) [W]
    - `Qb_unmet`: Building load left unmet (building-side auxiliary) [W]
    - `T_in`, `T_out`: Ground temperature entering/leaving the field [°C]
    - `n_active`: Fractional number of heat pumps operating, in `[0, n_HP]`
    - `COP_actual`: Effective COP at each time step, including the part-load degradation [-]
    - `Rbe`: Effective borehole thermal resistance at the given fluid properties [m.K/W]
    - `g`: g-function used for the ground response [°C.m/W]
    - `P_pump`: Pumping power of the field at each time step ([`pumping_power`](@ref)) [W]
        (second method only)
    - `n_iter_fluid`: Number of passes of the `Rbe` recalculation (`1` without `fluid`, second
        method only)
# Reference
    - Pasquier, P., Marcotte, D., Bernier, M., & Kummert, M. (2013). Simulation of ground-coupled
        heat pump systems using a spectral approach. Proceedings of BS2013, 2691–2698.
"""
function gshp_simulation(t::AbstractVector{<:Real}, Qb::AbstractVector{<:Real},
    COP_heating::Real, COP_cooling::Real, CAP_heating::Real, CAP_cooling::Real,
    n_HP::Real, nb::Integer, H::Real, g::AbstractVector{<:Real}, Rbe::Real, cf::Real, ρf::Real,
    V::Real, T0::Real; Cd::Real=0.0, ΔR=nothing)
    C = cf * ρf

    # Heat pumps: capacity limit, active units, part-load COP and ground load
    _, Qb_unmet, Qb_hp = ground_load(Qb, COP_heating, COP_cooling, CAP_heating, CAP_cooling; n_HP)
    n_active, COP = n_active_heat_pumps(Qb_hp, n_HP, CAP_heating, CAP_cooling, COP_heating,
        COP_cooling)
    COP_actual = part_load_COP(COP, n_active, Cd)
    Qg = ground_load(Qb_hp, COP_actual, COP_actual)

    # Ground loop temperatures
    T_in, T_out = _source_fluid_temperature(t, Qg, nb, H, g, Rbe, C, V, T0; ΔR)
    return (; Qg, Qb_hp, Qb_unmet, T_in, T_out, n_active, COP_actual, Rbe, g)
end
function gshp_simulation(t::AbstractVector{<:Real}, Qb::AbstractVector{<:Real},
    COP_heating::Real, COP_cooling::Real, CAP_heating::Real, CAP_cooling::Real,
    n_HP::Real, xy::AbstractMatrix{<:Real}, rb::Real, H::Real, D::Real, ks::Real, Cs::Real,
    s::Real, ro::Real, ri::Real, kg::Real, kp::Real, kf::Real, cf::Real, ρf::Real, μf::Real,
    V::Real, T0::Real; fluid=nothing, η_pump::Real=0.5, kwargs...)
    nb = size(xy, 1)
    Rbe = resistance_ULoop_effective(V, H, s, rb, ro, ri, ks, kg, kp, kf, cf, ρf, μf)
    g = gfunction(t, rb, xy, FLSModel(H, D, ks, Cs))
    simulate(ΔR) = gshp_simulation(t, Qb, COP_heating, COP_cooling, CAP_heating, CAP_cooling,
        n_HP, nb, H, g, Rbe, cf, ρf, V, T0; ΔR, kwargs...)
    return _fluid_temperature_loop(simulate, V, nb, H, s, rb, ro, ri, ks, kg, kp, kf, cf, ρf, μf;
        fluid, η_pump)
end

"""
    gshp_simulation(t, Qb, perf_heating, perf_cooling, n_HP, nb, H, g, Rbe, cf, ρf, V, T0;
        Tload=nothing, Cd=0.0, tol=0.05, max_iter=5, ΔR=nothing)
    gshp_simulation(t, Qb, perf_heating, perf_cooling, n_HP,
        xy, rb, H, D, ks, Cs, s, ro, ri, kg, kp, kf, cf, ρf, μf, V, T0; fluid=nothing,
        η_pump=0.5, kwargs...)

Case 2: Building load to ground load with **temperature-dependent** COP/CAP
([`heat_pump_performance`](@ref) curves) and a **stationary** (constant flow rate) ground response.
The building-to-ground conversion can't use the curve on its first pass (the source EFT isn't
known until the ground response has been simulated), so it starts from the mean of the curve as a
nominal COP to get a first `T_out` estimate. It then **iterates** the steps of case 1 (capacity
limit, active units and part-load COP, ground load, ground loop temperatures) with the COP/CAP of
the curves at the previous iteration's `T_out`, until `T_out` stops moving by more than `tol` or
`max_iter` is reached — a small fixed-point (Picard) loop, not a full outer iteration over the
whole simulation pipeline. This mirrors `fNSCiter.m`'s `while` loop, which recomputes COP/CAP from
the current source EFT every pass and is itself capped at 5 iterations; it typically converges in
well under that. A warning is given otherwise. See [Conventions](@ref) for the sign convention and
`T_in`/`T_out` nomenclature.

Two methods, in increasing order of complexity, exactly as case 1: the first takes precomputed
`g`/`Rbe` (reused, unchanged, across every iteration of the loop); the second takes the field's raw
geometry/soil/pipe inputs, computes them once, and calls the first.
# Arguments
    - `perf_heating`, `perf_cooling`: Single heat pump's heating/cooling performance data,
        forwarded to [`heat_pump_performance`](@ref): `(Tsrc_grid, CAP_vec, COP_vec)` (1D) or
        `(Tsrc_grid, Tload_grid, CAP_table, COP_table)` (2D, needs `Tload`)
    - remaining arguments: as in case 1
# Keywords
    - `Tload`: Load-side entering fluid temperature at each time step [°C], for 2D curves only
    - `tol`: Convergence tolerance on `T_out` between iterations [°C]
    - `max_iter`: Maximum number of fixed-point iterations
    - `Cd`, `ΔR`, `fluid`, `η_pump`: as in case 1
# Output
    Named tuple with the fields of case 1, plus:
    - `n_iter`: Number of fixed-point iterations actually taken [-]
    - `converged`: Whether `T_out` converged within `max_iter` iterations
# Reference
    - Pasquier, P., Marcotte, D., Bernier, M., & Kummert, M. (2013). Simulation of ground-coupled
        heat pump systems using a spectral approach. Proceedings of BS2013, 2691–2698.
"""
function gshp_simulation(t::AbstractVector{<:Real}, Qb::AbstractVector{<:Real},
    perf_heating::Tuple, perf_cooling::Tuple, n_HP::Real, nb::Integer, H::Real,
    g::AbstractVector{<:Real}, Rbe::Real, cf::Real, ρf::Real, V::Real, T0::Real;
    Tload=nothing, Cd::Real=0.0, tol::Real=0.05, max_iter::Integer=5, ΔR=nothing)
    C = cf * ρf
    length(perf_heating) == 4 && Tload === nothing &&
        throw(ArgumentError("2D performance curves need the load-side temperature `Tload`."))
    Tl = Tload === nothing ? () : (Tload,)

    # First source EFT estimate: nominal COP (mean of the curve) and maximum capacity
    COP_heating = sum(perf_heating[end]) / length(perf_heating[end])
    COP_cooling = sum(perf_cooling[end]) / length(perf_cooling[end])
    Qg, _, _ = ground_load(Qb, COP_heating, COP_cooling, maximum(perf_heating[end - 1]),
        maximum(perf_cooling[end - 1]); n_HP)
    T_in, T_out = _source_fluid_temperature(t, Qg, nb, H, g, Rbe, C, V, T0; ΔR)

    # Fixed-point loop on the source EFT T_out
    Qb_hp, Qb_unmet, n_active, COP_actual = Qb, zero(Qb), zero(Qb), zero(Qb)
    n_iter, converged, ΔT_out = 0, false, Inf
    for _ in 1:max_iter
        n_iter += 1
        T_out_prev = T_out

        # Heat pumps at the previous T_out: capacity limit, active units, part-load COP and
        # ground load
        _, Qb_unmet, Qb_hp = ground_load(Qb, T_out, Tl..., perf_heating, perf_cooling; n_HP)
        n_active, COP = n_active_heat_pumps(Qb_hp, T_out, Tl..., n_HP, perf_heating, perf_cooling)
        COP_actual = part_load_COP(COP, n_active, Cd)
        Qg = ground_load(Qb_hp, COP_actual, COP_actual)

        # Ground loop temperatures and convergence on T_out
        T_in, T_out = _source_fluid_temperature(t, Qg, nb, H, g, Rbe, C, V, T0; ΔR)
        ΔT_out = maximum(abs.(T_out .- T_out_prev))
        if ΔT_out < tol
            converged = true
            break
        end
    end
    converged || @warn "T_out did not converge within $max_iter iterations (tol = $tol °C, last " *
        "change $(round(ΔT_out; sigdigits=3)) °C)."
    return (; Qg, Qb_hp, Qb_unmet, T_in, T_out, n_active, COP_actual, n_iter, converged, Rbe, g)
end
function gshp_simulation(t::AbstractVector{<:Real}, Qb::AbstractVector{<:Real},
    perf_heating::Tuple, perf_cooling::Tuple, n_HP::Real, xy::AbstractMatrix{<:Real}, rb::Real,
    H::Real, D::Real, ks::Real, Cs::Real, s::Real, ro::Real, ri::Real, kg::Real, kp::Real,
    kf::Real, cf::Real, ρf::Real, μf::Real, V::Real, T0::Real; fluid=nothing,
    η_pump::Real=0.5, kwargs...)
    nb = size(xy, 1)
    Rbe = resistance_ULoop_effective(V, H, s, rb, ro, ri, ks, kg, kp, kf, cf, ρf, μf)
    g = gfunction(t, rb, xy, FLSModel(H, D, ks, Cs))
    simulate(ΔR) = gshp_simulation(t, Qb, perf_heating, perf_cooling, n_HP, nb, H, g, Rbe, cf, ρf,
        V, T0; ΔR, kwargs...)
    return _fluid_temperature_loop(simulate, V, nb, H, s, rb, ro, ri, ks, kg, kp, kf, cf, ρf, μf;
        fluid, η_pump)
end
