### A Pluto.jl notebook ###
# v1.0.3

using Markdown
using InteractiveUtils

# ╔═╡ 04bbc735-e0b4-4f0a-9a83-e50c8b923caf
begin 
	import Pkg; Pkg.activate()
	using Arya
	using CairoMakie

	import LilGuys as lguys
end

# ╔═╡ 93838644-cad6-4df3-b554-208b7afeb3b8
using PyFITS

# ╔═╡ 72f1febc-c6ea-449a-8cec-cd0e49c4e20c
using DataFrames

# ╔═╡ 9070c811-550c-4c49-9c58-0943b0f808b2
using Turing

# ╔═╡ e1cdc7ac-b1a4-45db-a363-2ea5b5ad9990
using PairPlots

# ╔═╡ bd6dfd17-02ee-4855-be37-fecfdab6776f
using LilGuys; FIGDIR = "figures"

# ╔═╡ 3ed8c28f-5908-42dc-a56b-24a9b2685a07
md"""
## Inputs
"""

# ╔═╡ 428c3d92-e49c-426e-b328-2d2a8d4c4159
rv_file = "rv_combined_x_1c_psat_0.5.fits"

# ╔═╡ 8b3ad5b9-0ab3-4349-90d0-013ac96ff6b1
n_samples = 10_000

# ╔═╡ 0b8f0193-f1e5-471e-8c34-498ac827be63
n_threads = 16

# ╔═╡ ad79710a-0392-4b75-94ac-23881376a70b
sampler = NUTS(0.65)

# ╔═╡ 680e7f76-cb4d-40d6-9a9f-d4672427a633
md"""
## derived
"""

# ╔═╡ 86fe351f-ef12-474a-85cc-c10c22a65e77
FIGSUFFIX  = "." * splitext(basename(rv_file))[1]

# ╔═╡ 7330c75e-1bf9-476a-8274-ebc86d555e6f
md"""
# RV sample models
"""

# ╔═╡ 6bec7416-40c8-4e2b-9d3d-14aa19e5642d
md"""
This notebook takes the dataset created from velocity_xmatch.jl and analyzes it using MCMC to estimate the velocity dispersion and search for any possible velocity gradients.
"""

# ╔═╡ 34e43f4a-bcff-41cb-92c4-0c8d600fd053
import CSV

# ╔═╡ 2a422e88-fc0d-4a89-a841-42f3c5c8dace
import KernelDensity

# ╔═╡ 9e9ba645-b780-4afa-b305-a2b1d8a97220
import StatsBase: quantile, mean, std, median, sem

# ╔═╡ c3298b45-7c5d-4937-8e4c-c87de36a1354
import DensityEstimators: histogram, bins_equal_number

# ╔═╡ d2888213-61e3-4a6f-872b-48a075640ef5
import TOML

# ╔═╡ b00b7e2b-3a72-466f-ac09-86cdda1e4a9c
CairoMakie.activate!(type=:png)

# ╔═╡ 2ab0018f-1628-4f5e-b7da-370eb20c00d0
module RVUtils
	include("../../rv_utils.jl")
end

# ╔═╡ 5ec475a1-14bb-40f6-856a-69fa9efe087a
⊕ = RVUtils.:⊕

# ╔═╡ d4eb6d0f-4fe0-4e9d-b617-7a41f78da940
md"""
# Loading data tables
"""

# ╔═╡ 3e0eb6d1-6be4-41ec-98a5-5e9167506e61
data_dir = "processed"

# ╔═╡ 3eb74a2e-ca74-4145-a2a4-7ffbe5fffe94
obs_properties = TOML.parsefile(ENV["DWARFS_ROOT"] * "/observations/bootes3/observed_properties.toml")

# ╔═╡ 8b0d5ad4-2858-47dd-93c4-224fa9e016c8
md"""
# Data processing
"""

# ╔═╡ eac815ec-680c-42f9-aa40-fa8e87daf2b4
rv_meas = read_fits("processed/$rv_file")

# ╔═╡ cb511bb7-ee81-4c74-b07e-1d1b268305d8
memb_stars = rv_meas[(rv_meas.PSAT_RV .> 0.5) .& (rv_meas.FE_H .> -999), :]

# ╔═╡ b7b5df90-2376-4856-8ac6-94e5576a95e8
unique(rv_meas.FE_H)

# ╔═╡ c28071fe-6077-43ad-b930-604483d5eb28
md"""
## Membership
"""

# ╔═╡ 7f4a5254-ed6f-4faa-a71e-4b4986a99d45
hist(memb_stars.FE_H)

# ╔═╡ 6734991c-16c0-4424-a2bb-84bfa811121f


# ╔═╡ 95ef12d2-174a-47c3-a106-9b4005b2a80d
md"""
# Full fits to data
"""

# ╔═╡ f22d0148-d804-4611-a30b-baee561b20b7
@model function metallicity_model(fe_h, fe_h_err)
	μ ~ Uniform(-4, 0)
	σ ~ Uniform(0, 2)

	m = fill(μ, length(fe_h))
	s = @. sqrt(σ^2 + fe_h_err^2)
	fe_h ~ MvNormal(m, s)
end

# ╔═╡ 10a90125-a1e4-44c9-afa0-843d46455ea2
# ╠═╡ disabled = true
#=╠═╡
model = metallicity_model(memb_stars.FE_H, memb_stars.FE_H_err)
  ╠═╡ =#

# ╔═╡ 9ffcc0b0-11a1-4962-b64e-59a731f22bd8
# ╠═╡ disabled = true
#=╠═╡
samples = sample(model, sampler, MCMCThreads(), n_samples, n_threads)
  ╠═╡ =#

# ╔═╡ f8904d41-c448-417c-bbe9-6626a6283b67
#=╠═╡
df_out = DataFrame(samples)
  ╠═╡ =#

# ╔═╡ 9069d73b-2086-448d-8387-f8a8b8d8dcf9
median(rv_meas.FE_H)

# ╔═╡ 3f9dfb6e-e4d5-4895-b8ac-f5304dd15088
#=╠═╡
pairplot(df_out[:, [:μ, :σ]])
  ╠═╡ =#

# ╔═╡ 1f251e67-7fed-4375-8bed-697704302e43
#=╠═╡
summary = RVUtils.summarize(samples)
  ╠═╡ =#

# ╔═╡ c1cf3a80-1c26-4417-9ddf-1046f3f5f608
#=╠═╡
CSV.write("processed/mcmc_samples_feh$FIGSUFFIX.csv", df_out)
  ╠═╡ =#

# ╔═╡ 1acdc61b-fb5f-449d-ba86-46525c881a39
md"""
# Writing Information
"""

# ╔═╡ 2caad9ab-987c-455b-b78c-7877be0fcbbf
memb_stars.FE_H

# ╔═╡ 6dd003db-bd29-4872-94f2-445f5c4536ba
#=╠═╡

let
	fig = Figure()
	ax = Axis(fig[1,1], limits=(-4, -1, -1.1, 3), xlabel="[Fe/H]", ylabel="density")
	RVUtils.plot_samples!(df_out, LinRange(-4, -1, 1000), thin=300)

	N = length(memb_stars.FE_H)
	errorscatter!(memb_stars.FE_H,  LinRange(0, -1, length(memb_stars.FE_H)),
				 xerror=memb_stars.FE_H_err, color=COLORS[2])
	
	fig
end
  ╠═╡ =#

# ╔═╡ 1c8e3279-dd8c-448b-a2cd-a58d30745a8a
md"""
# Simplistic method
"""

# ╔═╡ 6127811b-f67d-4892-9139-15f2a2c6aaf3
li_all = let
	df = read_fits("processed/rv_li.fits")

	df[!, "RV_sigma"] .= 0
	df[!, "RV_count"] .= 1

	df
end

# ╔═╡ 3f6798dc-ae63-4404-a796-89be8110456e
geha_all = let
	df = read_fits("processed/rv_deimos.fits")
	filt = df.system .== Ref("Boo3")
	# filt .&= .!ismissing.(df.source_id )
	df[!, :F_scatter] = df.pmem_novar .== (df.pmem .> 0.5)
	filt .&= df.pmem .> 0.5
	df[!, "RV_count"] .= df.nexp
	df[filt, :]
end

# ╔═╡ d2f43cec-c6a6-4dbf-a5d9-905815067ff4
fe_h_all = [geha_all.FE_H; li_all.fe_h]

# ╔═╡ 1cbfaba4-ccdf-4342-96da-6e2e54ce1739
fe_h_err_all = [geha_all.FE_H_err; li_all.fe_h_err]

# ╔═╡ 5d9b2c8e-435c-429a-8630-04979dfa375d
model_naive = metallicity_model(fe_h_all, fe_h_err_all)

# ╔═╡ 10cc81e9-cf35-41ed-bd3c-75ff309cba4d
samples_naive = sample(model_naive, sampler, MCMCThreads(), n_samples, n_threads)

# ╔═╡ 88e4944a-e335-47ea-9f6c-257d60c47767
df_naive = DataFrame(samples_naive)

# ╔═╡ 49bddb8d-c90e-4cb5-82f1-9af467fa497a
pairplot(df_naive[:, [:μ, :σ]])

# ╔═╡ 8e560756-601f-42dd-a71a-f1b1702e64c7
md"""
essentially, adding Geha+s stars only reduces uncertainty slightly, but about the same parameters.
"""

# ╔═╡ b0144d06-a1c8-415d-97d5-a1763dfee557
md"""
# Geha++ reproduction
"""

# ╔═╡ 37b22ff3-92f0-4371-aa4d-b9f8017d107e
model_geha = metallicity_model(geha_all.FE_H, geha_all.FE_H_err)

# ╔═╡ 480e7af3-53de-4633-a83c-70f084f45fc6
samples_geha = sample(model_geha, sampler, MCMCThreads(), n_samples, n_threads)

# ╔═╡ cd61f1c2-4901-4986-8869-e98a30d96102
df_geha = DataFrame(samples_geha)

# ╔═╡ 8d530081-bca1-4a46-a8d3-8b6f6f190b61
@savefig "metallicity_dispersion_geha+2026_corner" pairplot(df_geha[:, [:μ, :σ]], labels=Dict(
	:μ => L"\mu_\text{[Fe/H]}",
	:σ => L"\sigma_\text{[Fe/H]}"
))

# ╔═╡ a20b886a-eba9-4fb1-b10b-304106311a26
cdf(Normal(), 3)

# ╔═╡ 66c31c1e-7467-45ea-9886-57c14caff854
let
	fig = Figure()
	ax = Axis(fig[1,1], 
			  xlabel = L"\sigma_\text{[Fe/H]}",
			  ylabel = "MCMC sample density"
			 )
			  
	hist!(df_geha.σ, bins=LinRange(0, 2, 400), normalization=:pdf)

	qs= quantile(df_geha.σ, [0.5, 0.84, 0.98, 0.9986])
	vlines!(qs, color=:black)
	text!(qs, fill(4,4), text=["median", "1σ", "2σ", "3σ"], rotation=π/2)
	xlims!(0, 1.5)
	ylims!(0, nothing)


	FIGSUFFIX = ""
	@savefig "metalicity_dispersion_geha+2026"
	fig
end

			  

# ╔═╡ 587ebac8-0dbf-4bb8-8c9b-c3a08a9f6b0c
md"""
# Li++ reproduction

We can reproduce Li+2026's metallicity properties to two sig-figs, and their uncertainties.
"""

# ╔═╡ 3f259ac9-c783-4338-a604-a3b1508e7993
model_li = metallicity_model(li_all.fe_h, li_all.fe_h_err)

# ╔═╡ c4f463f9-afdc-4763-af74-c0c4f6940de7
samples_li= sample(model_li, sampler, MCMCThreads(), n_samples, n_threads)

# ╔═╡ a67e4650-4063-42fa-8b70-f363f88eea00
df_li = DataFrame(samples_li)

# ╔═╡ f432761d-9754-4b6c-a519-51643c4262fc
pairplot(df_li[:, [:μ, :σ]])

# ╔═╡ Cell order:
# ╟─3ed8c28f-5908-42dc-a56b-24a9b2685a07
# ╠═428c3d92-e49c-426e-b328-2d2a8d4c4159
# ╠═8b3ad5b9-0ab3-4349-90d0-013ac96ff6b1
# ╠═0b8f0193-f1e5-471e-8c34-498ac827be63
# ╠═ad79710a-0392-4b75-94ac-23881376a70b
# ╠═680e7f76-cb4d-40d6-9a9f-d4672427a633
# ╠═86fe351f-ef12-474a-85cc-c10c22a65e77
# ╟─7330c75e-1bf9-476a-8274-ebc86d555e6f
# ╟─6bec7416-40c8-4e2b-9d3d-14aa19e5642d
# ╠═04bbc735-e0b4-4f0a-9a83-e50c8b923caf
# ╠═34e43f4a-bcff-41cb-92c4-0c8d600fd053
# ╠═2a422e88-fc0d-4a89-a841-42f3c5c8dace
# ╠═93838644-cad6-4df3-b554-208b7afeb3b8
# ╠═72f1febc-c6ea-449a-8cec-cd0e49c4e20c
# ╠═9e9ba645-b780-4afa-b305-a2b1d8a97220
# ╠═9070c811-550c-4c49-9c58-0943b0f808b2
# ╠═e1cdc7ac-b1a4-45db-a363-2ea5b5ad9990
# ╠═c3298b45-7c5d-4937-8e4c-c87de36a1354
# ╠═d2888213-61e3-4a6f-872b-48a075640ef5
# ╠═b00b7e2b-3a72-466f-ac09-86cdda1e4a9c
# ╠═bd6dfd17-02ee-4855-be37-fecfdab6776f
# ╠═2ab0018f-1628-4f5e-b7da-370eb20c00d0
# ╠═5ec475a1-14bb-40f6-856a-69fa9efe087a
# ╟─d4eb6d0f-4fe0-4e9d-b617-7a41f78da940
# ╠═3e0eb6d1-6be4-41ec-98a5-5e9167506e61
# ╠═3eb74a2e-ca74-4145-a2a4-7ffbe5fffe94
# ╟─8b0d5ad4-2858-47dd-93c4-224fa9e016c8
# ╠═eac815ec-680c-42f9-aa40-fa8e87daf2b4
# ╠═cb511bb7-ee81-4c74-b07e-1d1b268305d8
# ╠═b7b5df90-2376-4856-8ac6-94e5576a95e8
# ╟─c28071fe-6077-43ad-b930-604483d5eb28
# ╠═7f4a5254-ed6f-4faa-a71e-4b4986a99d45
# ╟─6734991c-16c0-4424-a2bb-84bfa811121f
# ╟─95ef12d2-174a-47c3-a106-9b4005b2a80d
# ╠═f22d0148-d804-4611-a30b-baee561b20b7
# ╠═10a90125-a1e4-44c9-afa0-843d46455ea2
# ╠═9ffcc0b0-11a1-4962-b64e-59a731f22bd8
# ╠═f8904d41-c448-417c-bbe9-6626a6283b67
# ╠═9069d73b-2086-448d-8387-f8a8b8d8dcf9
# ╠═3f9dfb6e-e4d5-4895-b8ac-f5304dd15088
# ╠═1f251e67-7fed-4375-8bed-697704302e43
# ╠═c1cf3a80-1c26-4417-9ddf-1046f3f5f608
# ╟─1acdc61b-fb5f-449d-ba86-46525c881a39
# ╠═2caad9ab-987c-455b-b78c-7877be0fcbbf
# ╠═6dd003db-bd29-4872-94f2-445f5c4536ba
# ╠═1c8e3279-dd8c-448b-a2cd-a58d30745a8a
# ╠═6127811b-f67d-4892-9139-15f2a2c6aaf3
# ╠═3f6798dc-ae63-4404-a796-89be8110456e
# ╠═d2f43cec-c6a6-4dbf-a5d9-905815067ff4
# ╠═1cbfaba4-ccdf-4342-96da-6e2e54ce1739
# ╠═5d9b2c8e-435c-429a-8630-04979dfa375d
# ╠═10cc81e9-cf35-41ed-bd3c-75ff309cba4d
# ╠═88e4944a-e335-47ea-9f6c-257d60c47767
# ╠═49bddb8d-c90e-4cb5-82f1-9af467fa497a
# ╠═8e560756-601f-42dd-a71a-f1b1702e64c7
# ╠═b0144d06-a1c8-415d-97d5-a1763dfee557
# ╠═37b22ff3-92f0-4371-aa4d-b9f8017d107e
# ╠═480e7af3-53de-4633-a83c-70f084f45fc6
# ╠═cd61f1c2-4901-4986-8869-e98a30d96102
# ╠═8d530081-bca1-4a46-a8d3-8b6f6f190b61
# ╠═a20b886a-eba9-4fb1-b10b-304106311a26
# ╠═66c31c1e-7467-45ea-9886-57c14caff854
# ╟─587ebac8-0dbf-4bb8-8c9b-c3a08a9f6b0c
# ╠═3f259ac9-c783-4338-a604-a3b1508e7993
# ╠═c4f463f9-afdc-4763-af74-c0c4f6940de7
# ╠═a67e4650-4063-42fa-8b70-f363f88eea00
# ╠═f432761d-9754-4b6c-a519-51643c4262fc
