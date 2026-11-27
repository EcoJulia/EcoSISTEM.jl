### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# This Pluto notebook uses @bind for interactivity. When running this notebook outside of Pluto, the following 'mock version' of @bind gives bound variables a default value (instead of an error).
macro bind(def, element)
    #! format: off
    return quote
        local iv = try Base.loaded_modules[Base.PkgId(Base.UUID("6e696c72-6542-2067-7265-42206c756150"), "AbstractPlutoDingetjes")].Bonds.initial_value catch; b -> missing; end
        local el = $(esc(element))
        global $(esc(def)) = Core.applicable(Base.get, el) ? Base.get(el) : iv(el)
        el
    end
    #! format: on
end

# ╔═╡ 496434ae-1bc8-4472-8981-2d9fc08b688a
# Load in necessary packages
begin
    using EcoSISTEM
    using EcoSISTEM.Units
    using Unitful
    using Unitful.DefaultSymbols
    using Diversity
    using OnlineStats
    using Plots
    using Distributions
    using SpatialEcology
end

# ╔═╡ 6b280ae0-6af9-4d3c-91c8-f02a20d28d18
md"# _A quick introduction to EcoSISTEM.jl!_

Welcome to the EcoSISTEM package. You can use us to simulate communities of plants! In any simulation, we run multiple species competing, dispersing and dying over time and space. You can set up any type of Ecosystem you like, but there are a few in-built functions to make things easier.

Have a go below and remember you can write `?` to check the documentation for any Julia function or variable."

# ╔═╡ 39be3104-92c0-40fe-ad10-905d6c889917
begin
    spp_slider = @bind numSpecies html"<input type='range' min='2' max='10' step='1' value='5'>"
    grid_slider = @bind numGrid html"<input type='range' min='1' max='10' step='1' value='5'>"

    md"""**Please set model parameters:**

    Number of species: $spp_slider

    Number of grid cells: $grid_slider
    """
end

# ╔═╡ fa91699e-926f-452b-bae0-219fe489709f
md"You will see: (A) the abundances of each species over time, and (B) the total abundance of all species over space at the end of the simulation. These simulations are stochastic, so the exact numbers will differ between runs.
"

# ╔═╡ 368a2a64-2aee-4282-b182-e5182b949392
begin

    # Set up abiotic environment
    grd = (numGrid, numGrid)
    area = 100.0 * km^2
    totalK = (4.5e11kJ / km^2 / month_mean_duration,
              192.0mm / month_mean_duration)
    side = sqrt(area)
    habitat = GridHabitat(regime = UniformSpec(25.0°C,
                                               axis = Temperature),
                          supply = (UniformSpec(totalK[1],
                                                axis = SolarRadiation),
                                    UniformSpec(totalK[2],
                                                axis = Precipitation)),
                          area = StudyArea(extent = (side, side),
                                           cellsize = side / grd[1],
                                           verbosity = :silent),
                          topology = Torus())

    # Species characteristics
    individuals = 100_000
    death = 0.15 / year
    birth = death
    long = 1.0
    surv = 0.1
    param = EqualPop(birth, death, long, surv)

    # Dispersal
    av_dist = fill(2.4, numSpecies) .* km
    kernel = [GaussianKernel(meandist = d, thresh = 10e-10) for d in av_dist]
    movement = InsectDispersal().(kernel)

    # Resource demands
    demand = (450000.0kJ / m^2 / month_mean_duration,
              192.0Unitful.L / m^2 / month_mean_duration)
    size_mean = 1.0m^2
    resource_vec1 = Demand{SolarRadiation}(fill(demand[1] * size_mean,
                                                numSpecies))
    resource_vec2 = Demand{Precipitation}(fill(demand[2] * size_mean,
                                               numSpecies))
    resource_vec = SpeciesRequirementCollection((resource_vec1, resource_vec2))

    # Condition preferences
    vars = fill(2.0, numSpecies) .* K
    opts = 25.0°C .+ vars .* range(-3, stop = 3, length = numSpecies)
    tolerance = NicheTolerance(Temperature, Normal, opts, vars)

    # Species list
    sppl = SpeciesList(numSpecies, tolerance, resource_vec, movement, param)

    # Trait nichefit
    nichefit = NicheSuitability{Temperature, typeof(first(opts))}()

    # Build ecosystem, its individuals split at random across the species and placed by supply
    eco = build_ecosystem(BySupply(total = individuals), sppl, habitat,
                          nichefit = nichefit)

    # Run simulation
    times = 10year
    timestep = 1month_mean_duration
    interval = 1month_mean_duration
    # The starting state and every interval to the end of the run.
    lensim = length((0month_mean_duration):interval:times)
    abuns = zeros(Int64, numSpecies, prod(grd), lensim)
    simulate!(RecordAbundance(abuns), eco, times, timestep,
              every = EveryInterval(interval))

    # Plot abundances
    sumabun = sum(abuns, dims = 2)[:, 1, :]
    floor_plot = zeros(lensim)
    p1 = plot(sumabun[1, :],
              ribbon = (sumabun[1, :], floor_plot),
              guidefontsize = 16,
              tickfontsize = 16,
              size = (1000, 1000),
              titlefontsize = 16,
              grid = false,
              layout = (2, 1),
              label = "",
              titleloc = :left)
    for i in 2:(numSpecies)
        before_spp = sum(sumabun[1:(i - 1), :], dims = 1)[1, :]
        p1 = plot!(sumabun[i, :] .+ before_spp,
                   ribbon = (sumabun[i, :], floor_plot),
                   xlabel = "Time",
                   ylabel = "Population",
                   label = "",
                   title = "A",
                   subplot = 1)
    end
    sumabun_space = sum(eco.abundances.matrix, dims = 1)[1, :]
    p1 = heatmap!(reshape(sumabun_space, grd[1], grd[2]),
                  subplot = 2,
                  aspect_ratio = 1,
                  axis = false,
                  xlabel = "Grid location",
                  ylabel = "Grid location",
                  guidefontsize = 16,
                  tickfontsize = 16,
                  titlefontsize = 16,
                  grid = false,
                  right_margin = 20.0 * Plots.mm,
                  label = "",
                  title = "B",
                  titleloc = :left)
    p1
end

# ╔═╡ ff15c0e9-2fee-4c42-a255-924cd29c5ecb
md"
_P.S. you'll notice that the number of grid cells doesn't really change the results of plot A - this is because the overall area remains the same and the simulation is built to be invariant to grid size. Neat!_
"

# ╔═╡ 288fb7fb-60d5-4e4c-914c-39eaa54577d9
md"## The nuts and bolts

If you have taken a peak at the code to plot the results above (by clicking the eye icon), you'll notice it is fairly dense! Let's go through it bit by bit and see how we built an `Ecosystem`, the base type which holds all the information about species and their environment.

### _Let's start with the environment_

Something simple perhaps! We'll build a 10 by 10 grid, because in our world everything is gridded. This abiotic environment will house information on the regime (like climate) and what resources are available (e.g. sunlight and water for the plants). It is its own Julia type, a `GridHabitat`. For a simple example, we'll build a grid of temperature as the regime and water as the resource:
"

# ╔═╡ 16a70493-683a-45bc-baa0-83e917fa774b
begin
    # Here is our grid
    grid = (10, 10)

    # The total area we would like it to be
    area_size = 100.0 * km^2

    # The total water it will have available
    totalW = 200.0mm / day

    # Overall temperature it will be
    totalT = 25.0°C

    # Perfect, now we can build a simple environment! The grid is decided *first*, on its own,
    # and only then is anything built on it - a square 100 km^2 split 10 ways each way is 1 km
    # cells. Nothing here needs a CRS, because a uniform value is generated at whatever shape
    # it is handed.
    side_len = sqrt(area_size)
    studyarea = StudyArea(extent = (side_len, side_len), cellsize = side_len / grid[1],
                     verbosity = :silent)

    # Each layer says what it *means* by naming a niche axis - never by its units or values.
    temp_env = GridHabitat(regime = UniformSpec(totalT,
                                                axis = Temperature),
                           supply = UniformSpec(totalW,
                                                axis = Precipitation),
                           area = studyarea)

    # Let's plot it to see what it looks like
    heatmap(ustrip.(°C, temp_env.regime.matrix), clim = (5, 35),
            title = "Condition",
            layout = 2)
    heatmap!(temp_env.supply.matrix ./ (mm / day),
             title = "Resource",
             subplot = 2,
             clim = (100, 200))
end

# ╔═╡ d1602be3-2724-4441-8dc3-8fa7713ed249
md"Very boring! But we have succeeded in making a simple environment with a temperature of 25 °C with 200 mm of water in each square.

Let's try something slightly more adventurous:"

# ╔═╡ e1ca4d60-383f-4c2a-945b-c7665b51bff9
begin
    # A temperature gradient spanning 10 degrees either side of the temperature above. We can also
    # give it a rate to change at over time, by wrapping the spec in `Varying`: a layer that
    # varies is not a different type, just an ordinary one plus a rule that is a pure function of
    # elapsed time. `IncrementBy` accumulates its rate every step.
    temp_change_rate = 0.2K / month_mean_duration
    temp_grad_env = GridHabitat(regime = Varying(GradientSpec(totalT -
                                                              10.0K,
                                                              totalT +
                                                              10.0K,
                                                              axis = Temperature),
                                                 IncrementBy(temp_change_rate)),
                                supply = UniformSpec(totalW,
                                                     axis = Precipitation),
                                area = studyarea)

    # Let's plot it to see what it looks like now
    heatmap(ustrip.(°C, temp_grad_env.regime.matrix'), clim = (5, 35),
            title = "Condition")
end

# ╔═╡ 8f7b85a1-1e64-4d1a-90f6-55c6307a03cf
md"That's better! How about something even fancier?"

# ╔═╡ 01a11afc-7c9b-41f5-b308-003303dfa72a
begin
    # A temperature *peak* rather than a gradient - hottest in the middle, falling away to either
    # side - again warming over time. `PeakedSpec` is the shape; everything else is as before, which
    # is the point: swapping what the landscape looks like changes one spec and nothing around it.
    temp_peak_env = GridHabitat(regime = Varying(PeakedSpec(totalT -
                                                            10.0K,
                                                            totalT +
                                                            10.0K,
                                                            axis = Temperature),
                                                 IncrementBy(temp_change_rate)),
                                supply = UniformSpec(totalW,
                                                     axis = Precipitation),
                                area = studyarea)

    # Let's plot it to see what it looks like now
    heatmap(ustrip.(°C, temp_peak_env.regime.matrix'), clim = (5, 35),
            title = "Condition")
end

# ╔═╡ 5928ca0d-479e-4714-acfe-ff2d9c43533e
md"
### _Now to add the species!_

Similarly to the abiotic environment, all information about species is housed in its own Julia type, called a `SpeciesList`. We'll set one up now:
"

# ╔═╡ 797cc60f-ce47-4d64-b7d9-1fa16a74db7a
begin
    # First things first - how many species?
    numSpp = 10

    # And how many individuals overall - they are shared between the species when the
    # ecosystem is built
    numInd = 100_000

    # Next up, we need to decide on some base rates for the simulation to run on - 
    # like birth and death
    death_rates = 0.15 / year
    birth_rates = death_rates

    # There are also a couple of parameters that should be set about how the species 
    # lifespan relates to their resource consumption (longevity) and how well they 
    # survive in their current environment based on their tolerance (survival)
    longevity = 1.0
    survival = 0.1

    # Let's assume that all species are equal for these parameters
    parameters = EqualPop(birth_rates, death_rates, longevity, survival)

    # Now we have to consider movement - let's say the species move an average of 
    # 2.4km according to a Gaussian kernel
    average_dist = fill(2.4, numSpp) .* km
    gauss_kernel = [GaussianKernel(meandist = d, thresh = 10e-10)
                    for d in average_dist]

    # Because we are considering plants, let's assume the seed production is combined 
    # with dispersal, so only new seeds move
    move = InsectDispersal().(gauss_kernel)

    # We must also decide how much water each species needs per timestep
    water_req = (100.0Unitful.L / m^2 / day)
    sz = 1.0m^2
    water_vec = Demand{Precipitation}(fill(water_req * sz, numSpp))

    # Plus, their niche width - the range of regimes they find suitable
    niche_width = fill(2.0, numSpp) .* K

    # And what is their niche optimum - here we have a range around 25 degrees
    optima = 25.0°C .+ niche_width .* range(-3, stop = 3, length = numSpp)

    # Let's combine these pieces of information together so that each species has a 
    # Gaussian curve representing their match to the current temperature
    tol = NicheTolerance(Temperature, Normal, optima, niche_width)

    # Okay, now we are ready for our species list!
    species_list = SpeciesList(numSpp, tol, water_vec, move, parameters)
end

# ╔═╡ 8e33c75b-d128-4b25-9b2b-5cff452c3a4e
md"Phew, that was a lot, but now we can look at some of those pieces of information we put in. For example, the match of the different species to their environment. "

# ╔═╡ b9091796-d377-49c7-8601-a84ec0006f65
begin
    p3 = plot(288:0.1:308,
              pdf.(Normal(optima[1] / K, niche_width[1] / K),
                   collect(288:0.1:308)),
              label = "",
              xlabel = "Temperature (K)",
              ylabel = "MatchSuitability to environment")
    for j in 2:numSpp
        plot!(288:0.1:308,
              pdf.(Normal(optima[j] / K, niche_width[j] / K),
                   collect(288:0.1:308)),
              subplot = 1, label = "")
    end
    p3 = vline!([298], colour = :black, label = "Current temperature")
    p3
end

# ╔═╡ ccbf7d75-1c1d-43ad-998e-aa033bcd1ebc
md"### _The final touches ..._

The last thing we need to specify is the nichefit between the species and their environment - for this example, let's assume that we want this match to be a Gaussian curve like above.
"

# ╔═╡ 41206ea4-77ed-4b87-8acf-8d2a9ee170db
trait_relationship = NicheSuitability{Temperature, typeof(first(optima))}()

# ╔═╡ 1d59bcaa-3670-4765-8981-9e2dd6d99436
md"Now we can build our ecosystem! EcoSISTEM is integrated with SpatialEcology.jl, so we can take advantage of their plotting system, by simply calling plot on our `Ecosystem` object. This will show us the species richness over space."

# ╔═╡ ffd5ca3f-00b3-4444-9f89-77062358c439
begin
    # The individuals are allocated evenly (but randomly!) across the species, and each
    # species' share is placed by the supply
    example_eco = build_ecosystem(BySupply(total = numInd), species_list,
                                  temp_grad_env, nichefit = trait_relationship)
end

# ╔═╡ 7492f556-957c-48a3-8597-9c7c7ba20547
begin
    using Diversity.Ecology
    shannon(example_eco.abundances.matrix)
end

# ╔═╡ ca77e96e-dda3-4c5a-b063-e782535045e5
begin
    plot(example_eco, clim = (0, 10), title = "Species richness")
end

# ╔═╡ 43b32242-7577-4593-b8ea-9f3fcd0cfda5
md"We can see that all species are present in the grid as we have set it up. Let's simulate it over a 10 year period and monthly timesteps to see what will happen. Remember that we added in a change in temperature over time!"

# ╔═╡ fa1ea836-6750-43d0-b574-d1490ecd6ebf
begin
    simulate!(example_eco, 10year, 1month_mean_duration)
end

# ╔═╡ 6b0fb54e-6d52-40ed-87d5-96aff5f3d93d
plot(example_eco, clim = (0, 10))

# ╔═╡ 46bd023d-d3d7-4b8f-b8da-ef1800a2b939
md"Our first simulation run! You'll notice that in the hotter locations, we see species richness drop more quickly.

We can also play around with other measures of diversity through the Diversity.jl package. Here we have a measure of representativeness, called rho diversity, for every grid cell. You'll notice that as we go down the list, grid cells get less representative, as they contain fewer and more rare species."

# ╔═╡ 858fd79e-d41e-4302-8197-c6c628919844
norm_sub_rho(example_eco, 1.0)

# ╔═╡ 078406b4-7546-4da7-a13a-57acbd1f6925
md"We can also access more traditional diversity measures like Shannon and Simpson through the `Diversity.Ecology` module."

# ╔═╡ 81cd8c4b-bf8a-424d-840d-3834beae575b
simpson(example_eco.abundances.matrix)

# ╔═╡ f1abf877-98ce-4d0f-8408-ad6e203c6fbd
md"The final thing you need to know for this tutorial is that you can store the outputs of the model on a certain time interval, like so:"

# ╔═╡ 97a3ef6d-e7ff-4851-95b5-c8482e953b70
begin
    simulationtime = 10year
    time_step = 1month_mean_duration
    record_interval = 1month_mean_duration
    # `example_eco` has already run, so its starting state is not an occurrence: one slice for each
    # interval of this run.
    len_sim = length(record_interval:record_interval:simulationtime)
    record_abuns = zeros(Int64, numSpp, prod(grid), len_sim)
    simulate!(RecordAbundance(record_abuns), example_eco, simulationtime,
              time_step, every = EveryInterval(record_interval))
end

# ╔═╡ 0d0e0197-d826-4f62-943c-79783e5fa701
md"# _That's all folks!_

There are more examples that can be found in the examples folder. Be aware to check first how big the simulation is before running it on your laptop!
"

# ╔═╡ Cell order:
# ╟─6b280ae0-6af9-4d3c-91c8-f02a20d28d18
# ╠═496434ae-1bc8-4472-8981-2d9fc08b688a
# ╠═39be3104-92c0-40fe-ad10-905d6c889917
# ╟─fa91699e-926f-452b-bae0-219fe489709f
# ╟─368a2a64-2aee-4282-b182-e5182b949392
# ╟─ff15c0e9-2fee-4c42-a255-924cd29c5ecb
# ╟─288fb7fb-60d5-4e4c-914c-39eaa54577d9
# ╠═16a70493-683a-45bc-baa0-83e917fa774b
# ╟─d1602be3-2724-4441-8dc3-8fa7713ed249
# ╠═e1ca4d60-383f-4c2a-945b-c7665b51bff9
# ╟─8f7b85a1-1e64-4d1a-90f6-55c6307a03cf
# ╠═01a11afc-7c9b-41f5-b308-003303dfa72a
# ╟─5928ca0d-479e-4714-acfe-ff2d9c43533e
# ╠═797cc60f-ce47-4d64-b7d9-1fa16a74db7a
# ╟─8e33c75b-d128-4b25-9b2b-5cff452c3a4e
# ╠═b9091796-d377-49c7-8601-a84ec0006f65
# ╟─ccbf7d75-1c1d-43ad-998e-aa033bcd1ebc
# ╠═41206ea4-77ed-4b87-8acf-8d2a9ee170db
# ╟─1d59bcaa-3670-4765-8981-9e2dd6d99436
# ╠═ffd5ca3f-00b3-4444-9f89-77062358c439
# ╠═ca77e96e-dda3-4c5a-b063-e782535045e5
# ╟─43b32242-7577-4593-b8ea-9f3fcd0cfda5
# ╠═fa1ea836-6750-43d0-b574-d1490ecd6ebf
# ╠═6b0fb54e-6d52-40ed-87d5-96aff5f3d93d
# ╟─46bd023d-d3d7-4b8f-b8da-ef1800a2b939
# ╠═858fd79e-d41e-4302-8197-c6c628919844
# ╟─078406b4-7546-4da7-a13a-57acbd1f6925
# ╠═7492f556-957c-48a3-8597-9c7c7ba20547
# ╠═81cd8c4b-bf8a-424d-840d-3834beae575b
# ╟─f1abf877-98ce-4d0f-8408-ad6e203c6fbd
# ╠═97a3ef6d-e7ff-4851-95b5-c8482e953b70
# ╟─0d0e0197-d826-4f62-943c-79783e5fa701
