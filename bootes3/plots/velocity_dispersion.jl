### A Pluto.jl notebook ###
# v1.0.1

using Markdown
using InteractiveUtils

# ╔═╡ 04bbc735-e0b4-4f0a-9a83-e50c8b923caf
begin 
	import Pkg; Pkg.activate()
	using Arya
	using CairoMakie

	using LilGuys; FIGDIR = "figures"

	using OrderedCollections, DataFrames
	import CSV
	using PyFITS
	import TOML

	import StatsBase: quantile, mean, std, median, sem
	import DensityEstimators: histogram, bins_equal_number

	using PairPlots
end

# ╔═╡ 8b529459-d172-4f95-8c83-9784ff033ca0
include("paper_style.jl")

# ╔═╡ 7330c75e-1bf9-476a-8274-ebc86d555e6f
md"""
# RV sample models
"""

# ╔═╡ 6bec7416-40c8-4e2b-9d3d-14aa19e5642d
md"""
This notebook takes the dataset created from velocity_xmatch.jl and analyzes it using MCMC to estimate the velocity dispersion and search for any possible velocity gradients.
"""

# ╔═╡ b00b7e2b-3a72-466f-ac09-86cdda1e4a9c
CairoMakie.activate!(type=:png)

# ╔═╡ 2ab0018f-1628-4f5e-b7da-370eb20c00d0
module RVUtils
	obs_dir = joinpath(ENV["DWARFS_ROOT"], "observations", "bootes3")
	include("$obs_dir/..//rv_utils.jl")
end

# ╔═╡ 5dc8a307-192b-44fe-a7b8-ca8339269833
obs_dir = RVUtils.obs_dir

# ╔═╡ d4eb6d0f-4fe0-4e9d-b617-7a41f78da940
md"""
# Loading data tables
"""

# ╔═╡ 3e0eb6d1-6be4-41ec-98a5-5e9167506e61
data_dir = "$obs_dir/velocities/processed"

# ╔═╡ a02dfeb7-1289-4f23-970b-35b064274515
obs_properties = TOML.parsefile("$obs_dir/observed_properties.toml")

# ╔═╡ 70e77c50-38e4-4ac7-b2e8-9ad4ba0cb2b6
rv0 = obs_properties["radial_velocity"]

# ╔═╡ 65da9292-661a-4602-ab24-11e2bcbc441b
σ0 = obs_properties["sigma_v"]

# ╔═╡ 6eef05fd-6247-4655-b3cf-f8429b38077c
j24 = RVUtils.read_gaia_stars("$obs_dir/data/j24_1c.fits", obs_properties)

# ╔═╡ fb8251ae-7689-4f23-acd2-f162e45b7bf2
rv_all = read_fits(joinpath(data_dir, "rv_deimos_x_2c_psat_0.2.fits"))

# ╔═╡ e80ee6db-5e67-4e25-b4e6-8e0525c3ad51
rv_meas = RVUtils.xmatch_and_clean(rv_all, j24, obs_properties, require_match=false)

# ╔═╡ 9ad10d28-3811-449d-854d-b8159f0051a0
md"""
## Membership
"""

# ╔═╡ d10065d4-60f1-456d-99d9-73d87a159bd1
memb_filt =  (rv_meas.P_SAT_deimos .> 0.5) .& (rv_meas.Var .<= 0)

# ╔═╡ 198e206c-9358-458f-87d6-dc5c2b8ca6ca
memb_stars = rv_meas[memb_filt, :]

# ╔═╡ c1cf3a80-1c26-4417-9ddf-1046f3f5f608
df_gsr = CSV.read(joinpath(obs_dir, "final_derivations/mcmc", "mcmc_samples_vz.csv"), 
				  DataFrame)

# ╔═╡ f896c425-0fe5-4869-bd2b-2fdc1919f7b9
Δv_gsr = RVUtils.rv_gsr_shift(obs_properties["ra"], obs_properties["dec"]) 

# ╔═╡ 815d6d49-1f90-422a-9f46-aa2208404615
df_icrs = let
	df = copy(df_gsr)

	df[!, :μ] = df.μ .+ Δv_gsr
	df
end

# ╔═╡ 95ef12d2-174a-47c3-a106-9b4005b2a80d
md"""
# Plot
"""

# ╔═╡ 92b02c40-b621-4e69-9e46-8074a75483af
update_theme!(linewidth =theme(:linewidth)[]/2)

# ╔═╡ 7514e306-ddc1-44a3-9242-5b12cf2a1536
let
	fig, ax = FigAxis(
		xlabel=L"radial velocity / km s$^{-1}$",
		ylabel="density"
	)
	xlims = rv0 .+ (-σ0, σ0) .* 4

	errorscatter!((memb_stars.vz .+ Δv_gsr), zeros(length(memb_stars.vz)) .- 0.01*rand(length(memb_stars.vz)), xerror=memb_stars.vz_err,  color=COLORS[2], label="observations")

	RVUtils.plot_samples!(df_icrs, LinRange(xlims..., 100), thin=160)
	xlims!(xlims...)

	lines!([NaN], [NaN], color=:black, alpha=0.3, label="MCMC samples")

	axislegend()
	@savefig "RV_hist_mcmc"
	fig
end

# ╔═╡ Cell order:
# ╟─7330c75e-1bf9-476a-8274-ebc86d555e6f
# ╟─6bec7416-40c8-4e2b-9d3d-14aa19e5642d
# ╠═04bbc735-e0b4-4f0a-9a83-e50c8b923caf
# ╠═b00b7e2b-3a72-466f-ac09-86cdda1e4a9c
# ╠═2ab0018f-1628-4f5e-b7da-370eb20c00d0
# ╠═5dc8a307-192b-44fe-a7b8-ca8339269833
# ╠═8b529459-d172-4f95-8c83-9784ff033ca0
# ╟─d4eb6d0f-4fe0-4e9d-b617-7a41f78da940
# ╠═3e0eb6d1-6be4-41ec-98a5-5e9167506e61
# ╠═a02dfeb7-1289-4f23-970b-35b064274515
# ╠═70e77c50-38e4-4ac7-b2e8-9ad4ba0cb2b6
# ╠═65da9292-661a-4602-ab24-11e2bcbc441b
# ╠═6eef05fd-6247-4655-b3cf-f8429b38077c
# ╠═fb8251ae-7689-4f23-acd2-f162e45b7bf2
# ╠═e80ee6db-5e67-4e25-b4e6-8e0525c3ad51
# ╟─9ad10d28-3811-449d-854d-b8159f0051a0
# ╠═d10065d4-60f1-456d-99d9-73d87a159bd1
# ╠═198e206c-9358-458f-87d6-dc5c2b8ca6ca
# ╠═c1cf3a80-1c26-4417-9ddf-1046f3f5f608
# ╠═f896c425-0fe5-4869-bd2b-2fdc1919f7b9
# ╠═815d6d49-1f90-422a-9f46-aa2208404615
# ╟─95ef12d2-174a-47c3-a106-9b4005b2a80d
# ╠═92b02c40-b621-4e69-9e46-8074a75483af
# ╠═7514e306-ddc1-44a3-9242-5b12cf2a1536
