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
rv_file = let
	# "rv_deimos_geha_x_2c.fits"
	# "rv_combined_x_2c_psat_0.5.fits"
	"rv_li_x_2c_psat_0.2.fits"
	# "rv_deimos_x_2c_sigma_3.fits"
	# "rv_deimos_x_2c_psat_0.2.fits"
end

# ╔═╡ 8b3ad5b9-0ab3-4349-90d0-013ac96ff6b1
n_samples = 10_000

# ╔═╡ dead238a-f726-4c26-9402-c42797f08f06
n_samples_extra = 300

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

# ╔═╡ 66c35421-f6d3-4b2d-86e4-319f5476b222
σv = obs_properties["sigma_v"]

# ╔═╡ 00cd5ad7-ab0e-428f-ba00-05ef6fc86806
R_h = obs_properties["R_h"]

# ╔═╡ 2d110151-f7f3-4b09-8684-a2fc4327814b
Δv_gsr = RVUtils.rv_gsr_shift(obs_properties["ra"], obs_properties["dec"])

# ╔═╡ 84509e42-8484-410a-8a76-38473b9f4b71
rv0 = obs_properties["radial_velocity"] .- Δv_gsr

# ╔═╡ 8b0d5ad4-2858-47dd-93c4-224fa9e016c8
md"""
# Data processing
"""

# ╔═╡ eac815ec-680c-42f9-aa40-fa8e87daf2b4
rv_meas = read_fits("processed/$rv_file")

# ╔═╡ 236e3900-4c55-49c0-ad5d-eaa06d292c5c
if :PSAT_RV ∈ names(rv_meas)
	@assert all([rv_meas.PSAT_RV .> 0.5, :])
end

# ╔═╡ cb511bb7-ee81-4c74-b07e-1d1b268305d8
memb_stars = rv_meas

# ╔═╡ c28071fe-6077-43ad-b930-604483d5eb28
md"""
## Membership
"""

# ╔═╡ 7f4a5254-ed6f-4faa-a71e-4b4986a99d45
hist(memb_stars.RV)

# ╔═╡ cc7f5d43-5ebc-49de-97e7-312cfd8d0cd2


# ╔═╡ accddb69-0c8e-4396-9120-939d1bce1686


# ╔═╡ d34d0e94-e4cf-4fd8-9f66-387ccc7a8def
plot(LogUniform(10^−2.0, 10^+1.3))

# ╔═╡ 353e68d4-c7bd-4f0a-9e15-25ec051a1ba8
@model function model_vel_li(x, xerr, ξ, η; μ_0_prior=0, μ_s_prior=100, σ_max=20, rv_grad_s=0.1)
    μ ~ Uniform(170, 210)
    σ ~ LogUniform(10^−2.0, 10^+1.3)
    f_sat ~ Uniform(0, 1)
    
    
    μ_fe ~ Uniform(-3.5, -1.2)
    σ_fe ~ LogUniform(-2, 0.3)
    pmra ~ Uniform(-2, -0.5)
    pmdec ~ Uniform(-1.5, 0)


    μ_bg ~ Uniform(-600, 600)
    σ_bg ~ LogUniform(10, 10^2.5)
    μ_fe_bg ~ Uniform(-4, 0)
    σ_fe_bg ~ LogUniform(0.1, 10^0.3)


    # L_sat_fe
    # L_sat_vel
    # L_sat_pm
    
    # L_bg_fe
    # L_bg_vel
    # L_bg_pm

    L_sat = @. L_sat_fe * L_sat_vel * L_sat_pm
    L_bg = @. L_bg_fe * L_bg_vel * L_bg_pm
    
    L = f_sat * L_sat + (1 − f_sat)*L_bg

    @addlogprob!(sum(log.(L)))
end


# ╔═╡ Cell order:
# ╟─3ed8c28f-5908-42dc-a56b-24a9b2685a07
# ╠═428c3d92-e49c-426e-b328-2d2a8d4c4159
# ╠═8b3ad5b9-0ab3-4349-90d0-013ac96ff6b1
# ╠═dead238a-f726-4c26-9402-c42797f08f06
# ╠═0b8f0193-f1e5-471e-8c34-498ac827be63
# ╠═ad79710a-0392-4b75-94ac-23881376a70b
# ╟─680e7f76-cb4d-40d6-9a9f-d4672427a633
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
# ╠═66c35421-f6d3-4b2d-86e4-319f5476b222
# ╠═00cd5ad7-ab0e-428f-ba00-05ef6fc86806
# ╠═2d110151-f7f3-4b09-8684-a2fc4327814b
# ╠═84509e42-8484-410a-8a76-38473b9f4b71
# ╠═3eb74a2e-ca74-4145-a2a4-7ffbe5fffe94
# ╟─8b0d5ad4-2858-47dd-93c4-224fa9e016c8
# ╠═eac815ec-680c-42f9-aa40-fa8e87daf2b4
# ╠═236e3900-4c55-49c0-ad5d-eaa06d292c5c
# ╠═cb511bb7-ee81-4c74-b07e-1d1b268305d8
# ╟─c28071fe-6077-43ad-b930-604483d5eb28
# ╠═7f4a5254-ed6f-4faa-a71e-4b4986a99d45
# ╠═cc7f5d43-5ebc-49de-97e7-312cfd8d0cd2
# ╠═accddb69-0c8e-4396-9120-939d1bce1686
# ╠═d34d0e94-e4cf-4fd8-9f66-387ccc7a8def
# ╠═353e68d4-c7bd-4f0a-9e15-25ec051a1ba8
