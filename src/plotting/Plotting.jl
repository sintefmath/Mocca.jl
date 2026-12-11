"""
    Mocca.Plotting

Plots of states, cells and streams. The functions are declared here and drawn
with CairoMakie by the extension `MoccaCairoMakieExt` (`ext/`), which Julia
loads once CairoMakie is loaded: run `using CairoMakie` before plotting.
"""
module Plotting

export plot_cell, plot_cell_comparison, plot_flowsheet_streams, plot_optimization_history,
    plot_profiles, plot_state, plot_state_comparison

"""
    plot_cell(states, model, timesteps, cell)

History of every variable of `cell` of a bed through time, one panel per
variable, such as the outlet (`cell = ncells`, the top of the bed) or the feed
end (`cell = 1`). `states` belong to the bed alone: for a process, pass
`[s[:Bed] for s in result.states]`, with `model` the bed (`process.flowsheet[:Bed]`)
and the `timesteps` of the result.
"""
function plot_cell end

"""
    plot_state(state, model)

Every variable along a bed at one time, one panel per variable. `state` is the
state of the bed alone, such as `result.states[end][:Bed]` at the end of a
simulation, and `model` the bed (`process.flowsheet[:Bed]`).
"""
function plot_state end

"""
    plot_optimization_history(dict_parameters; yscale = log10, ylabel = "Objective error")

The objective at each iteration of an optimisation run with Jutul's
`DictParameters`.
"""
function plot_optimization_history end

"""
    plot_cell_comparison(runs, model, cell; component = 1)

Overlay the history of `cell` in several simulations of the same unit, one
panel per primary variable. `runs` is a vector of `label => (states,
timesteps)`, where `states` belong to that unit alone (for a flowsheet, pass
`[s[:Bed] for s in states]`). For variables with one value per component only
`component` is shown.
"""
function plot_cell_comparison end

"""
    plot_state_comparison(states, model; component = 1)

Overlay profiles along the column from several states of the same unit.
`states` is a vector of `label => state`.
"""
function plot_state_comparison end

"""
    plot_flowsheet_streams(states, model, timesteps; stages = nothing, component = 1)

Molar flow through each flow device of a flowsheet (positive from inlet to
outlet), and the mole fraction of `component` in each stream while it flows.
With `stages` (as passed to `setup_schedule`), the stages of each cycle are
shaded.
"""
function plot_flowsheet_streams end

"""
    plot_profiles(states, timesteps, model, times; labels, unit = nothing, components = all)

Profiles along a bed at the given `times` [s], measured from the start of
`states`: the gas mole fraction of each of `components` (top row) and its
loading (bottom row). For a dual-site Langmuir isotherm the loading is shown
relative to the component's saturation capacity `qsb + qsd`, as in the bed
profile figures of Haghpanah et al. and Krishnamurthy et al. For flowsheet
states, `unit` names the bed and `model` is the bed's model. Each time uses the
last state at or before it.
"""
function plot_profiles end

const PLOT_FUNCTIONS = (plot_cell, plot_cell_comparison, plot_flowsheet_streams,
    plot_optimization_history, plot_profiles, plot_state, plot_state_comparison)

# Without CairoMakie the plot functions have no methods, so a call fails with a
# MethodError. Say how to get them.
function __init__()
    Base.Experimental.register_error_hint(MethodError) do io, exc, _, _
        if exc.f in PLOT_FUNCTIONS &&
                isnothing(Base.get_extension(parentmodule(@__MODULE__), :MoccaCairoMakieExt))
            print(io, "\nMocca draws its plots with CairoMakie: run `using CairoMakie` first ",
                "(add it to your environment with `Pkg.add(\"CairoMakie\")` if needed).")
        end
    end
end

end
