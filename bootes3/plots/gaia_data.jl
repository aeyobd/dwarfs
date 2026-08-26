### A Pluto.jl notebook ###
# v1.0.1

using Markdown
using InteractiveUtils

# ╔═╡ 51f6ff42-2350-11f1-9128-7106ae887ea8
begin
	import Pkg
	Pkg.activate()

	using LilGuys; FIGDIR="./figures"
	using CairoMakie; CairoMakie.activate!(type=:png)
	using Arya

	import TOML
	using CSV, DataFrames
	using PyFITS
end

# ╔═╡ 647838f8-3523-40cd-b58d-41ec10dd9e0f
module GaiaFilters
	include(joinpath(ENV["DWARFS_ROOT"], "utils/gaia_filters.jl"))
end

# ╔═╡ 002638e8-c36d-4772-b093-a8439f720070
module GaiaPlots
	include("gaia_utils.jl")
end

# ╔═╡ 7a9c7ebc-e692-4e91-9e56-1b83be1154cf
LilGuys.error_interval(x) = (0., 0.)

# ╔═╡ 1b62a47f-8d1b-4271-9226-5abd3a3da299
md"""
# Data loading
"""

# ╔═╡ 126f78fe-7bba-4b8f-ac02-2971957fdb04
vel_memb = read_fits(joinpath(ENV["DWARFS_ROOT"], "observations/bootes3", "velocities/processed/rv_deimos_x_2c_psat_0.2.fits"))

# ╔═╡ d97384ad-5a20-4eb2-b4e5-7aa92cb146b9
obs_props = let
	df = TOML.parsefile(joinpath(ENV["DWARFS_ROOT"], "observations/bootes3", "observed_properties.toml"))
	df
end

# ╔═╡ 1df23863-6068-49b8-891b-2492134a4cd1
params = let
	p = GaiaFilters.read_paramfile(
	joinpath(ENV["DWARFS_ROOT"], "observations/bootes3", "samples/fiducial.toml")
) 
	pop!(p, "profile_kwargs", Dict())

	p["filename"] = joinpath(ENV["DWARFS_ROOT"], "observations/bootes3", "density_profiles", p["filename"])
	p |> LilGuys.dict_to_tuple
end

# ╔═╡ cc0bee7b-2149-4c6d-be50-3d13df448d90
filt_params = GaiaFilters.GaiaFilterParams(obs_props; params... )

# ╔═╡ 471fe182-f422-4744-97a2-f37f24778ec4
all_stars = GaiaFilters.read_gaia_stars(filt_params)

# ╔═╡ 53b258be-c58a-4e2f-bc41-85c2e7eefc10
md"""
# Subsets
"""

# ╔═╡ 387a5f4e-8f7b-4a4f-8502-2ab583b2ffcd
good = GaiaFilters.select_members(all_stars, filt_params)

# ╔═╡ 88a65ca2-f4eb-487c-b5ce-6a9db04ffd70
good_stars = all_stars[all_stars.F_BEST .== 1, :]

# ╔═╡ c10568c6-fe5f-435c-a54a-6b33eab16c80
members = good_stars[good_stars.LLR_nospace .> 1, :]

# ╔═╡ f4d59c5d-b869-4595-a15c-1a172319434b
md"""
# Sanity check plots
"""

# ╔═╡ d9fa38b6-ed7a-432a-9646-5da36a15ef06
style_kwargs = Dict(
	:best=>(; markersize=0.3, color=:grey, label="all" => (; markersize=1)), 
	:members => (; markersize=1, color=COLORS[1], label="PM+CMD" => (;markersize=2)),
	:rv => (; markersize=3, color=COLORS[4], label="velocity members" =>(;markersize=4))
)

# ╔═╡ 7b15f1ff-6cb0-4266-9cdf-3ed809b8e262
@savefig "gaia_tangent_cmd_pm" GaiaPlots.compare_j24_samples(Dict(:best => good_stars, :members=>members, :rv => vel_memb), style_kwargs, obs_props)

# ╔═╡ Cell order:
# ╠═51f6ff42-2350-11f1-9128-7106ae887ea8
# ╠═647838f8-3523-40cd-b58d-41ec10dd9e0f
# ╠═002638e8-c36d-4772-b093-a8439f720070
# ╠═7a9c7ebc-e692-4e91-9e56-1b83be1154cf
# ╟─1b62a47f-8d1b-4271-9226-5abd3a3da299
# ╠═126f78fe-7bba-4b8f-ac02-2971957fdb04
# ╠═d97384ad-5a20-4eb2-b4e5-7aa92cb146b9
# ╠═1df23863-6068-49b8-891b-2492134a4cd1
# ╠═cc0bee7b-2149-4c6d-be50-3d13df448d90
# ╠═471fe182-f422-4744-97a2-f37f24778ec4
# ╟─53b258be-c58a-4e2f-bc41-85c2e7eefc10
# ╠═387a5f4e-8f7b-4a4f-8502-2ab583b2ffcd
# ╠═88a65ca2-f4eb-487c-b5ce-6a9db04ffd70
# ╠═c10568c6-fe5f-435c-a54a-6b33eab16c80
# ╟─f4d59c5d-b869-4595-a15c-1a172319434b
# ╠═d9fa38b6-ed7a-432a-9646-5da36a15ef06
# ╠═7b15f1ff-6cb0-4266-9cdf-3ed809b8e262
