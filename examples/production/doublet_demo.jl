# # Geothermal energy production from a well doublet
# <tags: Production>
# This example demonstrates how to simulate and visualize the production of
# geothermal energy from a doublet well system. The setup consists of a
# producer well that extracts hot water from the reservoir, and an injector well
# that reinjects produced water at a lower temperature.

# Add required modules to namespace
using Jutul, JutulDarcy, Fimbul
using Fimbul.QoIs # Quantities of interest
using HYPRE
using GLMakie

# ## Set up case
# The injector and producer wells are placed 100 m apart at the top, and run
# parallel down to 800 m depth before they diverge to a distance of 1000 m at
# 2500 m depth. We use the total energy formulation, which conserves the sum
# of thermal and gravitational potential energy. With conservation of thermal
# energy only, the work done by gravity on the rising water is not accounted
# for, and the water would be heated by several degrees by the drop in
# pressure on its way up the production well.
case = geothermal_doublet(model_args = (energy_formulation = :total,));

# ## Inspect model
# We first plot the computational mesh and wells. The mesh is refined around
# the wells in the horizontal plane and vertically in and near the target
# aquifer.
msh = physical_representation(reservoir_model(case.model).data_domain)
fig = Figure(size = (1000, 800))
axis_args = (zreversed = true, aspect = :data, perspectiveness = 0.75)
ax = Axis3(fig[1, 1]; axis_args...)
Jutul.plot_mesh_edges!(ax, msh, alpha = 1.0)
wells = get_model_wells(case.model)
for (k, w) in wells
    plot_well!(ax, msh, w)
end
fig

# ### Plot reservoir properties
# Next, we visualize the reservoir interactively.
plot_reservoir(
    case.model;
    resolution = (1000, 800),
    key = :permeability,
    axis_args = axis_args,
    fancy = false
)

# ## Simulate geothermal energy production
# We simulate the geothermal doublet for 100 years. The producer is set to
# produce at a rate of 300 m^3/hour with a lower BHP limit of 1 bar, while the
# injector is set to reinject the produced water, lowered to a temperature of 20
# °C.

# Note: this simulation can take a few minutes to run. Setting `info_level =
# 0` will show a progress bar while the simulation runs.
results = simulate_reservoir(case; info_level = 2)

# ## Visualize results
# We first plot the reservoir state interactively. You can notice how the
# cold front propagates from the injector well by filtering out high values.
plot_reservoir(
    case.model, results.states;
    colormap = :seaborn_icefire_gradient,
    key = :Temperature,
    axis_args = axis_args,
    fancy = false
)

# ### Plot well output
# Next, we plot the well output to examine the production rates and temperatures.
plot_well_results(results.wells)

# ### Thermal breakthrough
# The cold front from the injector eventually reaches the producer, and the
# production temperature starts to fall. A common measure of when this happens
# is the thermal breakthrough time: the time until the normalized production
# temperature ``(T_0 - T_p)/(T_0 - T_i)`` reaches a given fraction, where
# ``T_0`` is the initial production temperature, ``T_p`` the production
# temperature and ``T_i`` the injection temperature. We compute it with
# `ThermalBreakthroughQoI` from `Fimbul.QoIs`, for the first sign of cooling
# (10%) and for the arrival of the thermal front (50%).
year = si_unit(:year)
breakthrough = Dict(
    f => compute(ThermalBreakthroughQoI(case, fraction = f), case, results)
        for f in (0.1, 0.5)
)
for f in (0.1, 0.5)
    println("Thermal breakthrough ($(round(Int, 100f))%): $(round(breakthrough[f] / year, digits = 1)) years")
end

# We plot the production temperature together with the two breakthrough times.
t_qoi = qoi_times(case, results) ./ year
T_prod = convert_from_si.(compute(TemperatureQoI(case), case, results), :Celsius)
fig = Figure(size = (800, 400))
ax = Axis(fig[1, 1]; xlabel = "Time (years)", ylabel = "Production temperature (°C)")
lines!(ax, t_qoi, T_prod; color = :black, linewidth = 3)
for (f, ls) in ((0.1, :dash), (0.5, :solid))
    isfinite(breakthrough[f]) || continue
    vlines!(
        ax, breakthrough[f] / year; color = :red, linestyle = ls,
        label = "$(round(Int, 100f))% breakthrough"
    )
end
axislegend(ax; position = :lb)
fig

# The first sign of cooling appears after about 43 years. The thermal front
# itself does not reach the producer within the 100 simulated years, so the
# 50% breakthrough time is `Inf`.

# ### Well temperature evolution
# For a more detailed analysis of the production temperature evolution, we plot
# the temperature inside the production well as a function of well depth for all
# 100 years of production. We also highlight the temperature at selected
# timesteps (12, 25, 50, and 100 years). The water cools slightly on its way up
# the well, as it loses heat to the colder rock.
states = results.result.states
times = convert_from_si.(cumsum(case.dt), :year)
geo = tpfv_geometry(msh)

# The lower panel shows only the aquifer section of the well.
fig = Figure(size = (1200, 1067))
ax = Axis(fig[1, 1], ylabel = "Depth (m)", yreversed = true)
ax_aq = Axis(fig[2, 1], xlabel = "Temperature (°C)", ylabel = "Depth (m)", yreversed = true)
rowsize!(fig.layout, 2, Auto(1 / 3))
colors = cgrad(:seaborn_icefire_gradient, length(states), categorical = true);
# Plot temperature profiles for all timesteps with transparency
for (n, state) in enumerate(states), a in (ax, ax_aq)
    T = convert_from_si.(state[:Producer][:Temperature], :Celsius)
    plot_mswell_values!(
        a, case.model, :Producer, T;
        geo = geo, linewidth = 4, color = colors[n], alpha = 0.25
    )
end
# Highlight selected timesteps with solid lines and labels
timesteps = [12, 25, 50, 100]
for n in timesteps, a in (ax, ax_aq)
    T = convert_from_si.(states[n][:Producer][:Temperature], :Celsius)
    plot_mswell_values!(
        a, case.model, :Producer, T;
        geo = geo, linewidth = 4, color = colors[n],
        label = a === ax ? "$(times[n]) years" : nothing
    )
end
axislegend(ax; position = :lt, fontsize = 20)
# Limit the lower panel to the aquifer (2400-2500 m depth)
z_well = case.model.models[:Producer].data_domain[:cell_centroids][3, :]
in_aquifer = 2400.0 .<= z_well .<= 2500.0
T_aquifer = [convert_from_si.(s[:Producer][:Temperature][in_aquifer], :Celsius) for s in states]
T_lo, T_hi = extrema(vcat(T_aquifer...))
limits!(ax_aq, T_lo - 0.5, T_hi + 0.5, 2390.0, 2510.0)
fig

# We can clearly see the footprint of the cold front in the aquifer (2400-2500 m
# depth) as it approaches the production well.

# ### Reservoir state evolution
# Another informative plot is the change in reservoir states over time. We
# compute the change in reservoir states from the initial state and plot the
# results interactively. The change in temperature is particularly interesting
# as it shows the evolution of the cold front in the aquifer
Δstates = JutulDarcy.delta_state(results.states, case.state0[:Reservoir])
plot_reservoir(
    case.model, Δstates;
    colormap = :seaborn_icefire_gradient,
    key = :Temperature,
    axis_args = axis_args,
    fancy = false
)

# ### 3D visualization of temperature changes
# Finally, we plot the change in temperature at the same timesteps highlighted in
# the production well temperature above. We cut away parts of the model for
# better visualization.
# Define the temperature range and create a mask to cut away parts of the model
T_min = minimum(Δstates[end][:Temperature])
T_max = maximum(Δstates[1][:Temperature])
cells = geo.cell_centroids[1, :] .> -1000.0 / 2
cells = cells .&& geo.cell_centroids[2, :] .> 50.0
cells = cells .|| geo.cell_centroids[3, :] .> 2475.0;
# Create subplots for each highlighted timestep
fig = Figure(size = (800, 800))
for (i, n) in enumerate(timesteps)
    ax_i = Axis3(
        fig[(i - 1) ÷ 2 + 1, (i - 1) % 2 + 1]; title = "$(times[n]) years",
        elevation = pi / 8, axis_args...
    )

    ΔT = Δstates[n][:Temperature]

    plot_cell_data!(
        ax_i, msh, ΔT;
        cells = cells, colormap = :seaborn_icefire_gradient, colorrange = (T_min, T_max)
    )
    plot_well!(
        ax_i, msh, wells[:Injector];
        color = :black, linewidth = 4, top_factor = 0.4, markersize = 0.0
    )
    plot_well!(
        ax_i, msh, wells[:Producer];
        color = :black, linewidth = 4, markersize = 0.0
    )
    hidedecorations!(ax_i)
end
Colorbar(
    fig[3, 1:2];
    colormap = :seaborn_icefire_gradient, colorrange = (T_min, T_max),
    label = "ΔT (°C)", vertical = false
)
fig
