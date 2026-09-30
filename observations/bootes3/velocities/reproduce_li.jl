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

# ╔═╡ 6ed1466f-ed89-4279-bf18-d9ea0e1f439c
using HDF5

# ╔═╡ 3ed8c28f-5908-42dc-a56b-24a9b2685a07
md"""
## Inputs
"""

# ╔═╡ 8b3ad5b9-0ab3-4349-90d0-013ac96ff6b1
n_samples = 10_000

# ╔═╡ dead238a-f726-4c26-9402-c42797f08f06
n_samples_extra = 300

# ╔═╡ 0b8f0193-f1e5-471e-8c34-498ac827be63
n_threads = 16

# ╔═╡ ad79710a-0392-4b75-94ac-23881376a70b
sampler = NUTS(0.65)

# ╔═╡ ee30ebb0-7f09-4a93-9e29-b8dd9c2976d8
begin
    # pace values
    pmra = -1.176
    pmdec = -0.89
    distance = 46.55860935229591
end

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

# ╔═╡ 8809a51f-6a89-4b9e-9f6c-6f0341562bdd
boo3_s5 = CSV.read("../data/li+2026.txt", DataFrame, ignorerepeated=true, delim=" ", )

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

# ╔═╡ cdf1c107-0ad0-4d1b-a22e-33909da36646


# ╔═╡ 1cc307ef-948c-40c0-8c7c-e7527e35e962
import Measurements

# ╔═╡ 55ce0f69-8a96-4bbb-a59f-ee6503624ea6
md"""
# Numbers
"""

# ╔═╡ 95ef12d2-174a-47c3-a106-9b4005b2a80d
md"""
# Full fits to data
"""

# ╔═╡ fdb1dbd3-5a78-46fd-afc3-d33659577f58
md"""
### correcting by PM gradient
"""

# ╔═╡ c149f0a7-b9d9-407b-aadb-a5f6f10fe4db
icrs0 = LilGuys.ICRS(
	ra = 209.557,
	dec = 26.553,
	distance = 48.5,
	pmra=-1.163,
	pmdec = -0.883,
	radial_velocity = 191.22
)

# ╔═╡ c9f28740-1c1a-4aa7-81b5-b8fcb158d39a
Δgsr = RVUtils.rv_gsr_shift(icrs0.ra, icrs0.dec)

# ╔═╡ d7262c78-f6a3-4326-a2bd-c301a9c36927
gsr0 = LilGuys.transform(LilGuys.GSR, icrs0)

# ╔═╡ 52eec05d-04bb-4c30-b39a-18844943faf9
begin
	rv_meas = boo3_s5
	
	rv_meas[!, :pmra] .= NaN
	rv_meas[!, :pmdec] .= NaN
	
	RVUtils.add_gsr!(rv_meas, distance=obs_properties["distance"])

	Δrv = RVUtils.rv_correction(rv_meas.ra, rv_meas.dec, gsr0)

	rv_meas[!, :delta_rv] = Measurements.value.(Δrv)
	rv_meas[!, :delta_rv_err] = Measurements.uncertainty.(Δrv)

	
	rv_meas[:, :vz] .= rv_meas.radial_velocity_gsr .+ rv_meas.delta_rv
	rv_meas[:, :vz_err] .= rv_meas.RV_err .⊕ rv_meas.delta_rv_err

end

# ╔═╡ eac815ec-680c-42f9-aa40-fa8e87daf2b4
memb_stars = rv_meas[rv_meas.P_sat .> 0.5, :]

# ╔═╡ 3377f632-713d-4fec-84a9-b0211b02cb43
median(memb_stars.RV_err)

# ╔═╡ 31a6c2e4-538c-4adc-bbda-5043680b17f7
extrema(memb_stars.RV)

# ╔═╡ a1938588-ca40-4844-ab82-88c4254c435b
length(memb_stars.RV)

# ╔═╡ 318d29b9-4c84-4d38-af6d-048518952970
samples = DataFrame(sample(RVUtils.model_vel_1c(memb_stars.RV, memb_stars.RV_err, μ_0_prior=Δv_gsr), sampler, MCMCThreads(), n_samples, n_threads))

# ╔═╡ bc7bd936-3f62-4430-8acd-8331ca3ee5ad
pairplot(samples[:, [:μ, :σ]])

# ╔═╡ 764b5306-20f9-4810-8188-1bdf9482260f
let
	fig, ax = FigAxis(
		xlabel=L"radial velocity / km s$^{-1}$",
		ylabel="density"
	)

	errorscatter!(memb_stars.RV, zeros(length(memb_stars.RV)) .+ 0.005*randn(length(memb_stars.radial_velocity_gsr)), xerror=memb_stars.RV_err,  color=COLORS[2])
	RVUtils.plot_samples!(samples, LinRange(160, 220, 100), thin=150)

	fig
end

# ╔═╡ 61e15c47-c454-48db-95f9-02abe052676e
mean(memb_stars.RV)

# ╔═╡ d5938fc3-9c8a-4e33-8401-500b4201df14
sem(memb_stars.RV)

# ╔═╡ d0ae48e2-8389-4641-b311-cfb4944b0851
std(memb_stars.RV)

# ╔═╡ 49e7d483-1dd1-4406-9bce-58d6e4412e7b
mean(memb_stars.radial_velocity_gsr)

# ╔═╡ 9ffcc0b0-11a1-4962-b64e-59a731f22bd8
samples_gsr = sample(RVUtils.model_vel_1c(memb_stars.radial_velocity_gsr, memb_stars.vz_err), sampler, MCMCThreads(), n_samples, n_threads)

# ╔═╡ f8904d41-c448-417c-bbe9-6626a6283b67
df_gsr = DataFrame(samples_gsr)

# ╔═╡ d3877b44-de35-4014-898d-0ac27760064e
pairplot(df_gsr[:, [:μ, :σ]])

# ╔═╡ 1f251e67-7fed-4375-8bed-697704302e43
summary_vz = RVUtils.summarize(samples_gsr)

# ╔═╡ e67cca0a-9703-4e09-9d73-4e175ab34589
samples_gsr._data

# ╔═╡ a5f1a339-6093-49ea-bd10-b513688d668c
median(df_gsr.μ) + Δv_gsr

# ╔═╡ 321da74f-3c3e-48d2-a2b6-be154ede40d4
md"""
# Weighted fits
"""

# ╔═╡ 34c43aa2-263b-4fa0-9a1a-a1ff3b3955c8
@doc raw"""
    model_vel_1c(x, xerr; <keyword arguments>)

Fits a 1c model to a set of velocities and uncertainties

# Arguments
- `μ_0_prior=0` prior mean on $\mu$
- `μ_s_prior=0` prior std on $\mu$
- `σ_max` maximum value of $\sigma$ (uniform prior)
"""
@model function model_vel_1c_weighted(x, xerr, w; μ_0_prior=0, μ_s_prior=100, σ_max=20)
    μ ~ Normal(μ_0_prior, μ_s_prior)
    σ ~ Uniform(0, σ_max)
	s = @. sqrt(σ^2 + xerr^2)

    m = fill(μ, length(x))
	x ~ MvNormal(m, s)
end


# ╔═╡ 56bb4dd5-af45-4e1a-be69-b9918b85f995
md"""
# Ting Li's code
"""

# ╔═╡ 5c0fbc21-8ecd-4c84-856a-412d5de6198e
f = h5open("/Users/daniel/li_test/boo3_gmm_samples.h5")

# ╔═╡ 27f4c718-e38e-4862-86ce-247fc954eaff
gmm_columns = f["samples"]["axis0"][:]

# ╔═╡ 8636c8cc-0c0a-4efc-b8f5-e6ed87790b8a
gmm_index = f["samples"]["axis1"][:]

# ╔═╡ 5600dcb4-fa11-4cc6-b5c3-f2047d26cb59
gmm_values = f["samples"]["block0_values"][:, :]'

# ╔═╡ cdbabfcf-204d-4c35-84c9-2e885dd15026
gmm_df = let
	df = DataFrame(Tables.table(gmm_values, header=gmm_columns))

	df[:, :sig_vhel] = 10 .^ df.log_sig_vhel

	df
end

# ╔═╡ c7e98850-c802-4ede-9d0f-d8d4d1c4ce22
pairplot(gmm_df)

# ╔═╡ 2d097d18-8ed0-4385-aa23-117fcfa54cdf
quantile(10 .^ gmm_df.log_bg_v_sigma, [0.16, 0.5, 0.84])

# ╔═╡ b267155f-74d9-4689-9425-83f02ff48eb5
quantile(10 .^ gmm_df.log_sig_vhel, [0.16, 0.5, 0.84])

# ╔═╡ c2201f4d-3f43-4d1a-b965-a6c394775559
md"""
# Ting Li+s GMM reproduced
"""

# ╔═╡ 6a90e566-7793-4bc7-95c1-de2f38f71e44
df_all = let
	df = CSV.read("../data/boo3_input_120.csv", DataFrame)

	df[!, :RV] = df.vel_calib
	df[!, :RV_err] = df.vel_calib_std
	
	RVUtils.add_gsr!(df, distance=obs_properties["distance"])

	Δrv = RVUtils.rv_correction(df.ra, df.dec, gsr0)

	df[!, :delta_rv] = Measurements.value.(Δrv)
	df[!, :delta_rv_err] = Measurements.uncertainty.(Δrv)

	
	df[:, :vz] .= df.radial_velocity_gsr .+ df.delta_rv
	df[:, :vz_err] .= df.RV_err .⊕ df.delta_rv_err

	df
end

# ╔═╡ 300dfe8d-4228-42a3-9a16-605d97b07cab
function log_L_normal(x, μ, σ)
	return (
		@. -0.5 * log(2π * σ^2) - 0.5 * (x - μ)^2 / σ^2
	)
end

# ╔═╡ d2ef468e-124a-4435-bad7-de83345b8b0f
function log_L_bivariate(x, y, μx, μy, σx, σy, ρ)
	return (
		@.( -log(2π * σx * σy) -0.5 * log(1 - ρ^2) +
		   -1/(2 * (1 - ρ^2)) * (
			(x - μx)^2/σx^2 
			- 2ρ * (x-μx)/σx * (y-μy) / σy
			+ (y - μy)^2 / σy^2
		)
		  )
	)
end

# ╔═╡ 1d705570-c926-4853-bde3-3787cc505b1b
@model function gmm(df)
	f_sat ~ Uniform(0.001, 0.999)
	μ_v_sat ~ Uniform(170, 210)
	σ_v_sat ~ LogUniform(10^-2.0, 10^1.3)
	# μ_feh_sat ~ Uniform(-3.5, -1.2)
	# σ_feh_sat ~ LogUniform(10^-2.0, 10^0.3)
	# μ_pmra ~ Uniform(-2.0, -0.5)
	# μ_pmdec ~ Uniform(-1.5, 0.0)

	μ_v_bg ~ Uniform(-600, 600)
	σ_v_bg ~ LogUniform(10^1.0, 10^2.5)
	# μ_feh_bg ~ Uniform(-4, 0)
	# σ_feh_bg ~ LogUniform(10^-1.0, 10^0.3)

	LL_v_sat = log_L_normal(df.vel_calib, μ_v_sat, σ_v_sat .⊕ df.vel_calib_std)
	LL_v_bg = log_L_normal(df.vel_calib, μ_v_bg, σ_v_bg .⊕ df.vel_calib_std)

	# LL_feh_sat = log_L_normal(df.feh50, μ_feh_sat, σ_feh_sat .⊕ df.feh_calib_std)
	# LL_feh_bg = log_L_normal(df.feh50, μ_feh_bg, σ_feh_bg .⊕ df.feh_calib_std)

	# # pm likelihood background
	# LL_pm_sat = log_L_bivariate(
	# 	df.pmra, df.pmdec, μ_pmra, μ_pmdec, 
	# 	df.pmra_error, df.pmdec_error, df.pmra_pmdec_corr
	# )


	LL_pm_bg = log(1 / (1.5 * 1.5)) * length(df.vel_calib)

	LL_sat = LL_v_sat # + LL_feh_sat  + LL_pm_sat
	LL_bg = LL_v_bg #+ LL_pm_bg + LL_feh_bg 
	L_tot = @. exp(LL_sat) * f_sat + exp(LL_bg) * (1 - f_sat)
	Turing.@addlogprob!(sum(log.(L_tot)))

end


# ╔═╡ 34cdf570-3a82-4c48-bf0b-f5f8ae5b55f2
memb_stars_gmm = let
	df = copy(memb_stars)
	df[!, :vel_calib] = df.RV
	df[!, :vel_calib_std] = df.RV_err

	df
end

# ╔═╡ e22e41e3-839c-462b-bf8a-d9619acf921b
model_gmm = gmm(df_all)

# ╔═╡ 4cb4e160-2c60-42a1-b4c6-730b2dab641e
model_gmm_memb = gmm(memb_stars_gmm)

# ╔═╡ 2c4f5243-40f7-4f00-b362-a5390ea1bccf
samples_gmm = sample(model_gmm,  sampler, n_samples)

# ╔═╡ 78aa552a-611d-4a08-9770-0c174ef9f180
samples_gmm_memb = sample(model_gmm_memb,  sampler, n_samples)

# ╔═╡ 4d89f860-c502-40f6-b206-1d889087ac5b
df_gmm = DataFrame(samples_gmm)

# ╔═╡ 18ab91c8-45df-45ed-850d-5afefb81e4dc
df_gmm_memb = DataFrame(samples_gmm_memb)

# ╔═╡ e5ea6d07-8036-4f89-9b9d-09b31beaac44
df_all_vz = let 
	df = copy(df_all)

	df[!, :vel_calib] = df.vz .+ Δgsr
	df[!, :vel_calib_std] = df.vz_err

	df

end
	

# ╔═╡ 16048c88-9b61-4d1b-95f7-b846b98e056d
pairplot(df_gmm[:, [
	:μ_v_sat, :σ_v_sat
]])

# ╔═╡ cf9ead8e-5617-4c86-98a7-2294e90e2715
pairplot(df_gmm_memb[:, [
	:μ_v_sat, :σ_v_sat
]])

# ╔═╡ 45eb325e-c558-437f-b663-8c68319e6e8a
pairplot(gmm_df[:, [:vhel_0, :sig_vhel]])

# ╔═╡ b99cd55c-e5ed-45d8-be2d-49f074d20996
mean(memb_stars_gmm.P_sat)

# ╔═╡ ec4043d2-18a6-4c1d-8019-056f4184d7e5
md"""
# Hello
"""

# ╔═╡ b558962c-b93a-4f23-b4ab-ad270e650ca9
model_gmm_vz = gmm(df_all_vz)

# ╔═╡ 342c14a7-6303-4806-bbd6-d7c896b4ce03
scatter(df_all_vz.ra, df_all.vel_calib .- df_all_vz.vel_calib)

# ╔═╡ 78f2b2ed-a5f9-40cf-8f10-a85995d50092
samples_gmm_vz = sample(model_gmm_vz,  sampler, n_samples)

# ╔═╡ 5ea9a8d4-e835-4e9e-a3ca-79f3b2070715
df_gmm_vz = DataFrame(samples_gmm_vz)

# ╔═╡ 7a07333b-23d4-487f-826a-d5dfb5515112
pairplot(df_gmm_vz[:, [:μ_v_sat, :σ_v_sat]])

# ╔═╡ Cell order:
# ╟─3ed8c28f-5908-42dc-a56b-24a9b2685a07
# ╠═8b3ad5b9-0ab3-4349-90d0-013ac96ff6b1
# ╠═dead238a-f726-4c26-9402-c42797f08f06
# ╠═0b8f0193-f1e5-471e-8c34-498ac827be63
# ╠═ad79710a-0392-4b75-94ac-23881376a70b
# ╠═ee30ebb0-7f09-4a93-9e29-b8dd9c2976d8
# ╠═8809a51f-6a89-4b9e-9f6c-6f0341562bdd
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
# ╠═cdf1c107-0ad0-4d1b-a22e-33909da36646
# ╠═1cc307ef-948c-40c0-8c7c-e7527e35e962
# ╠═c9f28740-1c1a-4aa7-81b5-b8fcb158d39a
# ╠═52eec05d-04bb-4c30-b39a-18844943faf9
# ╠═eac815ec-680c-42f9-aa40-fa8e87daf2b4
# ╟─55ce0f69-8a96-4bbb-a59f-ee6503624ea6
# ╠═3377f632-713d-4fec-84a9-b0211b02cb43
# ╠═31a6c2e4-538c-4adc-bbda-5043680b17f7
# ╠═a1938588-ca40-4844-ab82-88c4254c435b
# ╟─95ef12d2-174a-47c3-a106-9b4005b2a80d
# ╠═318d29b9-4c84-4d38-af6d-048518952970
# ╠═bc7bd936-3f62-4430-8acd-8331ca3ee5ad
# ╠═764b5306-20f9-4810-8188-1bdf9482260f
# ╟─fdb1dbd3-5a78-46fd-afc3-d33659577f58
# ╠═61e15c47-c454-48db-95f9-02abe052676e
# ╠═d5938fc3-9c8a-4e33-8401-500b4201df14
# ╠═d0ae48e2-8389-4641-b311-cfb4944b0851
# ╠═49e7d483-1dd1-4406-9bce-58d6e4412e7b
# ╠═c149f0a7-b9d9-407b-aadb-a5f6f10fe4db
# ╠═d7262c78-f6a3-4326-a2bd-c301a9c36927
# ╠═9ffcc0b0-11a1-4962-b64e-59a731f22bd8
# ╠═d3877b44-de35-4014-898d-0ac27760064e
# ╠═f8904d41-c448-417c-bbe9-6626a6283b67
# ╠═1f251e67-7fed-4375-8bed-697704302e43
# ╠═e67cca0a-9703-4e09-9d73-4e175ab34589
# ╠═a5f1a339-6093-49ea-bd10-b513688d668c
# ╠═321da74f-3c3e-48d2-a2b6-be154ede40d4
# ╠═34c43aa2-263b-4fa0-9a1a-a1ff3b3955c8
# ╠═56bb4dd5-af45-4e1a-be69-b9918b85f995
# ╠═6ed1466f-ed89-4279-bf18-d9ea0e1f439c
# ╠═5c0fbc21-8ecd-4c84-856a-412d5de6198e
# ╠═27f4c718-e38e-4862-86ce-247fc954eaff
# ╠═8636c8cc-0c0a-4efc-b8f5-e6ed87790b8a
# ╠═5600dcb4-fa11-4cc6-b5c3-f2047d26cb59
# ╠═cdbabfcf-204d-4c35-84c9-2e885dd15026
# ╠═c7e98850-c802-4ede-9d0f-d8d4d1c4ce22
# ╠═2d097d18-8ed0-4385-aa23-117fcfa54cdf
# ╠═b267155f-74d9-4689-9425-83f02ff48eb5
# ╠═c2201f4d-3f43-4d1a-b965-a6c394775559
# ╠═6a90e566-7793-4bc7-95c1-de2f38f71e44
# ╠═300dfe8d-4228-42a3-9a16-605d97b07cab
# ╠═d2ef468e-124a-4435-bad7-de83345b8b0f
# ╠═1d705570-c926-4853-bde3-3787cc505b1b
# ╠═34cdf570-3a82-4c48-bf0b-f5f8ae5b55f2
# ╠═e22e41e3-839c-462b-bf8a-d9619acf921b
# ╠═4cb4e160-2c60-42a1-b4c6-730b2dab641e
# ╠═2c4f5243-40f7-4f00-b362-a5390ea1bccf
# ╠═78aa552a-611d-4a08-9770-0c174ef9f180
# ╠═4d89f860-c502-40f6-b206-1d889087ac5b
# ╠═18ab91c8-45df-45ed-850d-5afefb81e4dc
# ╠═e5ea6d07-8036-4f89-9b9d-09b31beaac44
# ╠═16048c88-9b61-4d1b-95f7-b846b98e056d
# ╠═cf9ead8e-5617-4c86-98a7-2294e90e2715
# ╠═45eb325e-c558-437f-b663-8c68319e6e8a
# ╠═b99cd55c-e5ed-45d8-be2d-49f074d20996
# ╠═ec4043d2-18a6-4c1d-8019-056f4184d7e5
# ╠═b558962c-b93a-4f23-b4ab-ad270e650ca9
# ╠═342c14a7-6303-4806-bbd6-d7c896b4ce03
# ╠═78f2b2ed-a5f9-40cf-8f10-a85995d50092
# ╠═5ea9a8d4-e835-4e9e-a3ca-79f3b2070715
# ╠═7a07333b-23d4-487f-826a-d5dfb5515112
