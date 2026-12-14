"""
    MoccaCairoMakieExt

The methods of the plot functions in `Mocca.Plotting`, drawn with CairoMakie.
Julia loads this extension when CairoMakie is loaded alongside Mocca.
"""
module MoccaCairoMakieExt

import Jutul
using CairoMakie
using Mocca: Plotting
using Mocca.Physics, Mocca.Devices

include("plot.jl")

end
