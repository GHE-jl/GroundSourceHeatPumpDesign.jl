# GroundSourceHeatPumpDesign.jl

[![CI](https://github.com/GHE-jl/GroundSourceHeatPumpDesign.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/GHE-jl/GroundSourceHeatPumpDesign.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Docs](https://img.shields.io/badge/docs-blue.svg)](https://GHE-jl.github.io/GroundSourceHeatPumpDesign.jl/)
[![License: AGPL v3](https://img.shields.io/badge/License-AGPLv3-blue.svg)](LICENSE)

A Julia package for the **heat pump side of ground source heat pump (GSHP) systems**. It
interpolates the capacity (CAP) and coefficient of performance (COP) of heat pumps from
manufacturer data, converts a building load into the ground load, and simulates a GSHP system over
its design period (`gshp_simulation`): fixed or temperature-dependent COP, part-load degradation,
constant flow rate, and effective borehole resistance at the fluid temperature. It reports the fluid temperatures, the loads left to auxiliary systems, the electricity of the
heat pumps and of the pumping, and the seasonal performance factors.

The package sits at the same level as
[GroundHeatExchangerSizing.jl](https://github.com/GHE-jl/GroundHeatExchangerSizing.jl) and
[ThermalResponseTest.jl](https://github.com/GHE-jl/ThermalResponseTest.jl) in the GHE.jl
ecosystem, and like them uses
[GroundHeatExchanger.jl](https://github.com/GHE-jl/GroundHeatExchanger.jl) for the ground side (g-function, outlet g-function, effective borehole resistance, temporal
superposition).

## Installation

```julia
using Pkg
Pkg.add("GroundSourceHeatPumpDesign")
```

## Example

```julia
using GroundSourceHeatPumpDesign

t = 3600.0 .* (1:8760*10)                                  # 10 years, hourly [s]
Qb = 20e3 .* cos.(2π .* t ./ (8760 * 3600))                # building load [W], > 0 heating
xy = [0.0 0.0; 0.0 6.0; 6.0 0.0; 6.0 6.0]                  # 2x2 field, 6 m spacing [m]
res = gshp_simulation(t, Qb, 3.8, 4.7, 12e3, 13e3, 2,      # COP heat/cool, CAP per unit [W], n_HP
    xy, 0.08, 150.0, 2.0, 3.0, 2.11e6,                     # rb, H, D, ks, Cs
    0.05, 0.022, 0.017, 1.6, 0.4,                          # s, ro, ri, kg, kp
    0.48, 3956.0, 1018.0, 2.9e-3, 5e-4, 10.0)              # kf, cf, ρf, μf, V per borehole, T0
report_gshp_simulation(res, Qb, [1.0, 30.0], 8760)         # Tlim [°C], steps per year
```

## Documentation

The [documentation](https://GHE-jl.github.io/GroundSourceHeatPumpDesign.jl/) has a tutorial, the
modeling theory (with the sign convention and the `T_in`/`T_out` nomenclature) and the API
reference. The `script/` folder (own environment,
`julia --project=script script/<name>.jl`) reproduces its figures and numbers.
