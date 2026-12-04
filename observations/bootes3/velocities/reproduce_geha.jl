### A Pluto.jl notebook ###
# v1.0.4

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

# ╔═╡ 99c6d8e6-3555-4730-8090-3042ed02e293
md"""
Initially, my analysis failed to reproduce Geha+2026's velocity dispersions. This notebook tries to more accurately reproduce their dispersion. I found that the issue is I did not use their table excluding known velocity variable stars, including a few stars they did not keep. 

Additionally, they compute the velocity dispersion as a simple dispersion fit of the LOS velocities, neglecting the proper motion perspective gradient. 


"""

# ╔═╡ 3ed8c28f-5908-42dc-a56b-24a9b2685a07
md"""
## Inputs
"""

# ╔═╡ 428c3d92-e49c-426e-b328-2d2a8d4c4159
rv_file = "rv_deimos_x_2c_psat_0.2.fits"

# ╔═╡ 8b3ad5b9-0ab3-4349-90d0-013ac96ff6b1
n_samples = 10_000

# ╔═╡ dead238a-f726-4c26-9402-c42797f08f06
n_samples_extra = 300

# ╔═╡ 0b8f0193-f1e5-471e-8c34-498ac827be63
n_threads = 16

# ╔═╡ ad79710a-0392-4b75-94ac-23881376a70b
sampler = NUTS(0.65)

# ╔═╡ 86fe351f-ef12-474a-85cc-c10c22a65e77
FIGSUFFIX  = "." * splitext(basename(rv_file))[1]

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
header = [
    "system",
"object",
"ra",
"dec",
"nmask",
"nexp",
"texp",
"masknames",
"slitwidth",
"mjd",
"sn",
"serendip",
"marz-flag",
"RV",
"RV_err",
"hrv_chi2",
"photsrc",
"gmag0",
"rmag0",
"e_gmag0",
"e_rmag0",
"mvmag1",
"rproj_arc",
"rproj_kpc",
"ewnai",
"e_ewnai",
"ewcat",
"e_ewcat",
"feh",
"e_feh",
"ewca1",
"ewca2",
"ewca3",
"f_ewcat",
"gaia",
"pmra",
"e_pmra",
"pmdec",
"e_pmde",
"pmcorr",
"plx",
"e_plx",
"aen",
"aen-sig",
"flag_coadd",
"flag_var",
"flag_gaia",
"flag_hb",
"pmem",
"pmem_novar",

]

# ╔═╡ 8809a51f-6a89-4b9e-9f6c-6f0341562bdd
raw_table = CSV.read("../data/deimos_velocities.txt", DataFrame, ignorerepeated=true, delim=" ", skipto=88, 
	header=header
					)

# ╔═╡ 21505b87-f56e-4872-8f6c-63a7f457a19c
boo3_deimos = raw_table[raw_table[!, "system"] .== Ref("Boo3"), :]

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
icrs0 = LilGuys.ICRS(TOML.parsefile(joinpath(ENV["DWARFS_ROOT"], "observations/all/pace/properties_bootes3.toml")))

# ╔═╡ d7262c78-f6a3-4326-a2bd-c301a9c36927
gsr0 = LilGuys.transform(LilGuys.GSR, icrs0)

# ╔═╡ 52eec05d-04bb-4c30-b39a-18844943faf9
begin
	rv_meas = raw_table[raw_table[!, "system"] .== Ref("Boo3"), :]
	
	rv_meas[ismissing.(rv_meas.pmra), [:pmra, :pmdec]] .= NaN
	RVUtils.add_gsr!(rv_meas, distance=obs_properties["distance"])

	Δrv = RVUtils.rv_correction(rv_meas.ra, rv_meas.dec, gsr0)

	rv_meas[!, :delta_rv] = Measurements.value.(Δrv)
	rv_meas[!, :delta_rv_err] = Measurements.uncertainty.(Δrv)

	
	rv_meas[:, :vz] .= rv_meas.radial_velocity_gsr .+ rv_meas.delta_rv
	rv_meas[:, :vz_err] .= rv_meas.RV_err .⊕ rv_meas.delta_rv_err

end

# ╔═╡ eac815ec-680c-42f9-aa40-fa8e87daf2b4
memb_stars = let
	df = rv_meas[rv_meas.pmem_novar .== 1, :]

	df

end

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

# ╔═╡ 74417080-b260-44a1-9862-9b7d699e9be9
md"""
# Exploration

"""

# ╔═╡ 578688cf-5b98-447d-9e38-f533773bd67d
md"""
Are the two different tables compatible? The data are all exactly the same, the difference is that the main table excludes four stars.
"""

# ╔═╡ a0842e29-c086-4772-aff7-5c3d8b2b5762
table_A3 = CSV.read("../data/deimos_table_A3.txt", DataFrame, ignorerepeated=true, delim=" ", skipto=36, 
	header=["system", "ra", "dec", "r_mag", "g_r", "nmask", "texp", "SN", "RV",
			"RV_err", "WECaT", "EWCaT_err", "FE_H", "FE_H_err", "Var", "P_SAT_deimos"]
					)

# ╔═╡ 8d3023e2-611a-40c1-ba02-1c28379f173b
A3_boo3 = table_A3[table_A3.system .== Ref("Boo3"), :]

# ╔═╡ fda1c4a7-7b91-4d40-b1a6-2d83be905d54
A3_boo3.Var

# ╔═╡ ad2ecad0-738a-4f8d-911b-2fd395e67260
memb_stars_noscatter = boo3_deimos[boo3_deimos.pmem .> 0.5, :]

# ╔═╡ 516fcdf5-ea36-4c58-a681-0df8f263d310
A3_memb = let
	filt = A3_boo3.P_SAT_deimos .> 0.5
	filt .&= A3_boo3.Var .< 0


	A3_boo3[filt, :]
end

# ╔═╡ 2596536c-e78b-4e4f-bf41-b499729159df
let
	fig = Figure()
	ax = Axis(fig[1,1])

	scatter!(A3_memb.ra, A3_memb.dec)

	scatter!(memb_stars.ra, memb_stars.dec, markersize=3)


	fig
end

# ╔═╡ b4c77cb3-997f-4ed8-bba7-75e08ae0822f
let
	fig = Figure()
	ax = Axis(fig[1,1])

	scatter!(A3_memb.dec, A3_memb.RV)

	scatter!(memb_stars.dec, memb_stars.RV, markersize=3)


	fig
end

# ╔═╡ e6478175-a89b-4eba-94ff-fffe8873c87a
let
	fig = Figure()
	ax = Axis(fig[1,1])

	scatter!(A3_memb.dec, A3_memb.RV_err)

	scatter!(memb_stars.dec, memb_stars.RV_err, markersize=3)


	fig
end

# ╔═╡ 061d5718-e5c8-4882-890e-9e86e6612c73
let
	fig = Figure()
	ax = Axis(fig[1,1])

	scatter!(A3_memb.dec, (A3_memb.Var))

	scatter!((memb_stars.dec), memb_stars.flag_var, markersize=3)


	fig
end

# ╔═╡ 006f3007-8415-4596-aa8f-baddf07d1c8a
memb_stars_noscatter

# ╔═╡ 1e0344ce-987f-4551-aeff-4edde160ee60
let
	fig = Figure()
	ax = Axis(fig[1,1])

	scatter!(memb_stars_noscatter.rmag0 .- memb_stars_noscatter.gmag0, memb_stars_noscatter.gmag0)


	df = memb_stars_noscatter[memb_stars_noscatter.pmem_novar .== 0., :]
	scatter!(df.rmag0 .- df.gmag0, df.gmag0)

	fig
end


# ╔═╡ Cell order:
# ╠═99c6d8e6-3555-4730-8090-3042ed02e293
# ╟─3ed8c28f-5908-42dc-a56b-24a9b2685a07
# ╠═428c3d92-e49c-426e-b328-2d2a8d4c4159
# ╠═8b3ad5b9-0ab3-4349-90d0-013ac96ff6b1
# ╠═dead238a-f726-4c26-9402-c42797f08f06
# ╠═0b8f0193-f1e5-471e-8c34-498ac827be63
# ╠═ad79710a-0392-4b75-94ac-23881376a70b
# ╠═86fe351f-ef12-474a-85cc-c10c22a65e77
# ╠═ee30ebb0-7f09-4a93-9e29-b8dd9c2976d8
# ╠═8809a51f-6a89-4b9e-9f6c-6f0341562bdd
# ╠═21505b87-f56e-4872-8f6c-63a7f457a19c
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
# ╟─cdf1c107-0ad0-4d1b-a22e-33909da36646
# ╠═1cc307ef-948c-40c0-8c7c-e7527e35e962
# ╠═52eec05d-04bb-4c30-b39a-18844943faf9
# ╠═eac815ec-680c-42f9-aa40-fa8e87daf2b4
# ╟─55ce0f69-8a96-4bbb-a59f-ee6503624ea6
# ╠═3377f632-713d-4fec-84a9-b0211b02cb43
# ╠═31a6c2e4-538c-4adc-bbda-5043680b17f7
# ╠═a1938588-ca40-4844-ab82-88c4254c435b
# ╟─95ef12d2-174a-47c3-a106-9b4005b2a80d
# ╠═318d29b9-4c84-4d38-af6d-048518952970
# ╠═bc7bd936-3f62-4430-8acd-8331ca3ee5ad
# ╟─fdb1dbd3-5a78-46fd-afc3-d33659577f58
# ╠═764b5306-20f9-4810-8188-1bdf9482260f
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
# ╠═74417080-b260-44a1-9862-9b7d699e9be9
# ╠═578688cf-5b98-447d-9e38-f533773bd67d
# ╠═a0842e29-c086-4772-aff7-5c3d8b2b5762
# ╠═8d3023e2-611a-40c1-ba02-1c28379f173b
# ╠═fda1c4a7-7b91-4d40-b1a6-2d83be905d54
# ╠═ad2ecad0-738a-4f8d-911b-2fd395e67260
# ╠═516fcdf5-ea36-4c58-a681-0df8f263d310
# ╠═2596536c-e78b-4e4f-bf41-b499729159df
# ╠═b4c77cb3-997f-4ed8-bba7-75e08ae0822f
# ╠═e6478175-a89b-4eba-94ff-fffe8873c87a
# ╠═061d5718-e5c8-4882-890e-9e86e6612c73
# ╠═006f3007-8415-4596-aa8f-baddf07d1c8a
# ╠═1e0344ce-987f-4551-aeff-4edde160ee60
