```@meta
CurrentModule = GroundSourceHeatPumpDesign
```

# Modeling theory

## Conventions

- **Sides**: The building is the **load** side, and the ground is the **source** side.
- **Sign convention**: A building load `Qb` is positive when the building is heating (winter) and
  negative when it is cooling (summer). The corresponding ground load `Qg` is negative when the
  ground is cooling (heat extracted from it, building heating) and positive when the ground is
  heating (heat rejected to it, building cooling). See [`ground_load`](@ref).
- **Nomenclature**: The fluid circuits of a ground source heat pump system are:
  - Load side (building -> condenser of the heat pump): `EWT_b = LWT_l` and `LWT_b = EWT_l` (`b`
    for the building, `l` for the load at the condenser). The heat pump's leaving load-side
    temperature is the building entering temperature, and vice versa.
  - Source side (evaporator of the heat pump -> ground): `LWT_s = EWT_g = T_in` and
    `EWT_s = LWT_g = T_out` (`s` for the source at the evaporator, `g` for the ground). The fluid
    leaving the heat pump's source side enters the GHE (`T_in`), and vice versa. This package
    considers a 100% efficiency if a secondary heat exchanger is present in the ground loop.
  - The COP/CAP curves are indexed by `EWT_s` (`T_out`). The operating temperature limits are
    checked, seen from the ground, at `Tlim_at = :inlet` (default, `T_in = LWT_s`), `:outlet`
    (`T_out = EWT_s`) or `:mean`.
- **Auxiliary**: unmet **building**-side demand covered by a separate system (boiler, electric
  resistance, cooling tower, air-source heat pump, etc.), given by the `Qb_unmet` vector of
  [`ground_load`](@ref).

## Heat pump performance interpolation

Manufacturer capacity (CAP) and coefficient of performance (COP) data are given at discrete
source (and, for the 2D overload, load) entering fluid temperatures (EFTs).
[`heat_pump_performance`](@ref) recovers a value at an arbitrary EFT by interpolation, then clamps
outside the provided grid (no extrapolation).

**1D** — linear interpolation between the two grid points bracketing `Tsrc`:

```math
w = \frac{T_{src} - T_i}{T_{i+1} - T_i}, \qquad
\mathrm{CAP}(T_{src}) = (1-w)\,\mathrm{CAP}_i + w\,\mathrm{CAP}_{i+1}
```

with the same weight `w` applied to `COP`.

**2D** — bilinear interpolation on the rectangle bracketing `(Tsrc, Tload)`, with `f` standing for
either `CAP` or `COP` and `f₁₁, f₁₂, f₂₁, f₂₂` its values at the rectangle's four corners:

```math
w_x = \frac{T_{src} - T_{src,i}}{T_{src,i+1} - T_{src,i}}, \qquad
w_y = \frac{T_{load} - T_{load,j}}{T_{load,j+1} - T_{load,j}}
```

```math
f(T_{src}, T_{load}) = (1-w_x)(1-w_y)f_{11} + (1-w_x)w_y f_{12} + w_x(1-w_y)f_{21} + w_x w_y f_{22}
```

## Building load to ground load conversion

[`ground_load`](@ref)'s sign convention (see [Conventions](@ref)) follows directly
from an energy balance across the heat pump. In heating mode, the building load `Qb > 0` is met by
compressor work `W` plus heat drawn from the ground loop (`-Qg`, since `Qg < 0` when the ground is
being cooled): `Qb = W - Qg`. With `COP_heating = Qb / W`:

```math
Q_g = -Q_b\left(1 - \frac{1}{\mathrm{COP}_{heating}}\right)
```

In cooling mode, the building load `Qb < 0` (magnitude `|Qb|` of heat removed from the building) is
rejected to the ground loop along with the compressor work: `Qg = |Qb| + W`. With
`COP_cooling = |Qb| / W` and `|Qb| = -Qb`:

```math
Q_g = -Q_b\left(1 + \frac{1}{\mathrm{COP}_{cooling}}\right)
```

`ground_load` has three methods addressing the same underlying difficulty in increasing order of
completeness: the true COP and the installed capacity both depend on the source EFT, which in turn
depends on the ground load being computed — a circular dependency (see
[`gshp_simulation`](@ref)'s docstring for how the simulation resolves it without a full outer
iteration).

1. **Fixed COP** applies the equations above directly, with a single nominal COP and no capacity
   limit — appropriate once the operating COP is already known (e.g. read off the curve below at a
   previously-computed EFT), or as a first design estimate.
2. **Fixed COP, capacity-capped** clamps `Qb` to `[-n_HP * CAP_cooling_unit, n_HP *
   CAP_heating_unit]` before applying method 1, reporting the clamped-off remainder as `Qb_unmet`.
   This is the method used for the non-iterative simulation passes (see [`gshp_simulation`](@ref)),
   since the true EFT (and thus true COP) isn't known until the ground response has been simulated.
3. **Performance-curve-based** replaces the fixed COP with a lookup from
   [`heat_pump_performance`](@ref) at the current EFT(s), capping the heat pump's contribution at
   `n_HP` times the resulting CAP. This is only exact once the EFT is already known (e.g. as a
   diagnostic after a simulation pass, or a nominal case with the source EFT already given).

Both capacity-aware methods take the single heat pump unit's CAP (a fixed value, or the
temperature-dependent curve) and an `n_HP` keyword (default `1`) that scales it to the total
installed capacity -- the same `n_HP` used by [`n_active_heat_pumps`](@ref) below.

## Heat pump staging

[`n_active_heat_pumps`](@ref) reports how many of the `n_HP` installed units are needed to deliver
a given load `Qb_hp` at a source EFT `Tsrc`, following Pasquier et al. (2013):

```math
n(t) = \mathrm{clamp}\!\left(\frac{|Q_{b,hp}(t)|}{\mathrm{CAP}(T_{src}(t))},\ 0,\ n_{HP}\right)
```

This is a **fractional**, time-averaged count rather than an integer: within a time step, a heat
pump typically cycles on and off rather than switching exactly on the step boundary, so the
fraction of the step it spends running is a better estimate of its duty than rounding `n(t)` up or
down would be.

## Part-load degradation

The fractional unit of `n(t)` cycles on and off within the time step, and its COP is lower than at
steady state. With the part-load ratio `PLR = n - ⌊n⌋` and a degradation coefficient `C_d`,
[`part_load_COP`](@ref) gives the effective COP of the `n` running units:

```math
\mathrm{PLF} = 1 - C_d\,(1 - \mathrm{PLR}), \qquad
\mathrm{COP}_{eff} = \mathrm{COP}\,\frac{n}{\lfloor n \rfloor + \mathrm{PLR}/\mathrm{PLF}}
```

The `⌊n⌋` units at full load keep their COP, and only the cycling one is degraded. With `C_d = 0`
(the default of every [`gshp_simulation`](@ref) case), `COP_eff = COP`.

## Simulation cases

[`gshp_simulation`](@ref) is one function name with one method per case, dispatched on the
arguments (a fixed COP/CAP is passed as plain numbers, a temperature-dependent one as
[`heat_pump_performance`](@ref)-style curves). Within a case, the base method takes an
already-computed g-function and effective borehole resistance (reuse it when calling
`gshp_simulation` repeatedly for the same field, since building those is the expensive part); the
other takes the field's raw geometry, soil and pipe inputs, computes them once, and delegates to
the first.

| Case | Script | Model |
|---|---|---|
| 1 | `script_gshp_1_fixedCOP.jl` | Fixed COP/CAP, constant flow rate |
| 2 | `script_gshp_2_variableCOP.jl` | Temperature-dependent COP/CAP curves, constant flow rate |

Options common to every case:

- `Cd`: part-load degradation coefficient (default `0`, none), see [Part-load degradation](@ref).
  With `Cd > 0`, the degraded COP is used in the building-to-ground conversion.
- `fluid` (raw-input methods), e.g. `(:MPG, 20)`: the fluid properties and `Rb*` are recalculated
  at the mean fluid temperature, see
  [Effective borehole resistance at the fluid temperature](@ref). Near 0 °C with a glycol mix, the
  viscosity increases markedly and the flow can become laminar, raising `Rb*`. The fluid heat
  capacity of the inlet/outlet split stays at the given value.
- `η_pump` (raw-input methods): pump efficiency of the pumping power `P_pump` (default `0.5`), see
  [Pumping power and performance indicators](@ref).

[`report_gshp_simulation`](@ref)`(res, Qb, Tlim, steps_per_year)` reports every case from the
output of `gshp_simulation`: temperatures and hours outside the limits, energy and peak power of
the building, heat pumps, auxiliary systems and ground, the electricity of the heat pumps
(`|Qb_hp| / COP_actual`) and of the pump, the annual ground load imbalance, and the seasonal
performance factors of the heat pumps and of the heat pumps with the pumping.

## GSHP simulation, without a full outer iteration

Simulating the ground temperature needs the ground load, which itself depends on the source EFT
through the heat pump's COP/CAP — the same circular dependency noted above, now at the scale of a
full time series rather than one time step. The fully correct, iterative approach (e.g. Pasquier et
al. 2013) resolves it by iterating over the whole pipeline (load conversion, staging, ground
response) until everything is self-consistent.

[`gshp_simulation`](@ref) keeps each case's resolution of that circularity as small and local as
it can, rather than iterating the whole pipeline:
- With **fixed** COP/CAP (case 1), there is no circularity to resolve — COP/CAP don't depend on the
  source EFT, so a single pass suffices.
- With **temperature-dependent** COP/CAP curves (case 2), a first pass converts the building load
  with a fixed nominal COP (method 2 above) to get an initial `Qg`/`T_out`; a small fixed-point loop
  then alternates the curve-based conversion (method 3 above, at the previous iteration's `T_out`)
  with the ground response until `T_out` stops moving — typically well under the 5-iteration safety
  cap (mirroring `fNSCiter.m`'s identically-capped loop, which recomputes COP/CAP from the current
  source EFT every pass). [`n_active_heat_pumps`](@ref) then reports the number of units operating
  and the COP actually achieved at that converged EFT, self-consistently.

The fluid temperatures come from the ground temperature at the borehole wall and the effective
borehole resistance:

```math
T_{out} = T_0 + Q_g * h_{out}, \qquad T_{in} = T_{out} + \frac{Q_g}{n_b \dot V \rho_f c_f}
```

with `*` the temporal superposition and
`h_out = (Rb* + g) / (n_b H) - 1 / (2 n_b V̇ ρ_f c_f)`.

## Effective borehole resistance at the fluid temperature

With the `fluid` keyword, the fluid properties and `Rb*` are recalculated at the mean fluid
temperature `T_f = (T_in + T_out)/2` of the previous pass. Since `Rb*` only enters the fluid
temperature instantaneously, its change is added as a resistance at each time step:

```math
T_f(t) = T_0 + Q_g * \frac{R_b^*(T_0) + g}{n_b H} + Q_g(t)\,\frac{R_b^*(T_f(t)) - R_b^*(T_0)}{n_b H}
```

and the simulation is repeated until `T_f` changes by less than `tol` (a few passes).

## Pumping power and performance indicators

[`pumping_power`](@ref) gives the pressure drop of one U-loop by the Darcy-Weisbach equation, with
the minor losses of one 180° bend and two 90° elbows (`K = 1.5 + 2 × 0.9`):

```math
\Delta P = \left(f\,\frac{2H}{2 r_i} + K\right)\frac{\rho_f v^2}{2}, \qquad
P_{pump} = \frac{\Delta P\, n_b \dot V}{\eta}
```

[`report_gshp_simulation`](@ref) then gives the electricity of the heat pumps
`W_hp = |Q_{b,hp}| / COP`, the seasonal performance factors `SPF_hp = Σ|Q_{b,hp}| / ΣW_hp` and
`SPF_sys = Σ|Q_{b,hp}| / Σ(W_hp + P_pump)`, and the annual ground load imbalance `ΣQ_g / n_years`
(positive when more heat is rejected than extracted).
