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
This notebook runs velocity models interactively to understand quickly how combining samples may affect the overall dispersion. 

"""

# ╔═╡ 3ed8c28f-5908-42dc-a56b-24a9b2685a07
md"""
## Inputs
"""

# ╔═╡ 8b3ad5b9-0ab3-4349-90d0-013ac96ff6b1
n_samples = 10_000

# ╔═╡ 0b8f0193-f1e5-471e-8c34-498ac827be63
n_threads = 16

# ╔═╡ ad79710a-0392-4b75-94ac-23881376a70b
sampler = NUTS(0.65)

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

# ╔═╡ 3eb74a2e-ca74-4145-a2a4-7ffbe5fffe94
obs_properties = TOML.parsefile(ENV["DWARFS_ROOT"] * "/observations/bootes3/observed_properties.toml")

# ╔═╡ 3e0eb6d1-6be4-41ec-98a5-5e9167506e61
data_dir = "processed"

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

# ╔═╡ 1cc307ef-948c-40c0-8c7c-e7527e35e962
import Measurements

# ╔═╡ 52eec05d-04bb-4c30-b39a-18844943faf9
rv_geha = read_fits("processed/rv_deimos.fits")

# ╔═╡ 6b18be2c-b904-42ca-956f-a57932fc22d3
rv_desi_all = read_fits("processed/rv_desi_x_1c_psat_0.5.fits")

# ╔═╡ ff444add-f0d4-4fe3-836c-fc2df0e5b924
rv_desi = let
    filt = rv_desi_all.RV_err .< 30
    filt .&= rv_desi_all.RV .< 210
    df = rv_desi_all[filt, :]
    df
end

# ╔═╡ 21748f27-89d1-4f82-a546-b0a1631bfbc4
li_memb = read_fits("processed/rv_li.fits")

# ╔═╡ eac815ec-680c-42f9-aa40-fa8e87daf2b4
geha_memb_nobin = rv_geha[(rv_geha.F_scatter .> 0) .& (rv_geha.pmem .> 0.5), :]

# ╔═╡ 00ee5472-b564-4af4-96ac-385bc5457fb1
geha_memb = rv_geha[(rv_geha.pmem .> 0.5), :]

# ╔═╡ d572fc24-211a-4ed3-949e-3f4baddd576c
ghouls = read_fits("./processed/rv_ghouls.fits")

# ╔═╡ 95ef12d2-174a-47c3-a106-9b4005b2a80d
md"""
# Full fits to data
"""

# ╔═╡ fdb171d8-1f90-400d-a22c-165dacd323cc
function fit_vlos(df)
    model = RVUtils.model_vel_1c(df.RV, df.RV_err, μ_0_prior=Δv_gsr)
    
    chain = sample(model, sampler, MCMCThreads(), n_samples, n_threads)
    return DataFrame(chain)
end

# ╔═╡ c8f64d50-e239-444c-9170-79a6347a107d
gsr0 = LilGuys.transform(LilGuys.GSR, LilGuys.ICRS(obs_properties))

# ╔═╡ 4a865a65-39ae-44e7-9ed8-249d3eaf0ab0
Δrv_0 = RVUtils.rv_gsr_shift(gsr0.ra, gsr0.dec)

# ╔═╡ fc029084-02b2-49e7-a0a0-71ee095d6019
fill(5, 10)

# ╔═╡ 487e09e7-e7af-416e-b085-21daefb4193e
function get_vz(df; fix_pm=true)
	if fix_pm
		pmra = fill(obs_properties["pmra"], size(df, 1), )
		pmdec = fill(obs_properties["pmdec"], size(df, 1), )
	else
		pmra = [pm for pm in df.pmra]
		pmdec = [pm for pm in df.pmdec]
		pmra[ismissing.(pmra)] .= obs_properties["pmra"]
		pmdec[ismissing.(pmdec)] .= obs_properties["pmdec"]
	end

    obs = [LilGuys.ICRS(
		ra=df.ra[i], dec=df.dec[i], distance=obs_properties["distance"], pmra=pmra[i], pmdec=pmdec[i], radial_velocity=df.RV[i])                                                    
           for i in 1:size(df, 1)                       
	  ]                                                                                                                               
	  obs_gsr = LilGuys.to_frame(LilGuys.transform.(LilGuys.GSR, obs)) 
	Δrv = RVUtils.rv_correction(df.ra, df.dec, gsr0)

	delta_rv= Measurements.value.(Δrv)
	delta_rv_err  = Measurements.uncertainty.(Δrv)

	
	vz = obs_gsr.radial_velocity .+ delta_rv .+ Δrv_0
	vz_err = df.RV_err .⊕ delta_rv_err

	return vz, vz_err
end

# ╔═╡ 71222696-75a8-452b-b07e-b5cb36d5183c
function fit_vlos_grad(df; fix_pm=false)
    vz, vz_err = get_vz(df, fix_pm=fix_pm)
	if fix_pm || "pmra" ∉ names(df)
		pmra = fill(obs_properties["pmra"], size(df, 1), )
		pmdec = fill(obs_properties["pmdec"], size(df, 1), )
	else
		pmra = [pm for pm in df.pmra]
		pmdec = [pm for pm in df.pmdec]
		pmra[ismissing.(pmra)] .= obs_properties["pmra"]
		pmdec[ismissing.(pmdec)] .= obs_properties["pmdec"]
	end

    xi, eta = LilGuys.to_tangent(df.ra, df.dec, gsr0.ra, gsr0.dec)
    xi *= 60
    eta *= 60

    
    model = RVUtils.model_vel_gradient(vz, vz_err, xi, eta, μ_0_prior=Δv_gsr)
    
    chain = sample(model, sampler, MCMCThreads(), n_samples, n_threads)
    return DataFrame(chain)
end

# ╔═╡ 80a1d896-a2e7-4b58-b2c9-ab062567625d
function fit_vz(df; fix_pm=true)
    vz, vz_err = get_vz(df, fix_pm=fix_pm)
    model = RVUtils.model_vel_1c(vz, vz_err, μ_0_prior=Δv_gsr)
    
    chain = sample(model, sampler, MCMCThreads(), n_samples, n_threads)
    return DataFrame(chain)
end

# ╔═╡ ef00c4d0-df71-4b31-a81e-380b705b6e1c
md"""
### DESI Alone
DESI only has 4 stars so leaves the velocity dispersion unconstrained
"""

# ╔═╡ 0e71f301-4e38-4ab0-9453-d3586f5642f7
md"""
### S5 alone
S5 produces the strongest constraints on the velocity dispersion
"""

# ╔═╡ 23f95039-3c13-47d1-9e3f-98ed56dba32b
md"""
### Ghouls
With only two stars, the constraints are very weak
"""

# ╔═╡ 6edf6e75-c3b6-4de2-88e3-c2f5f7a6bd5a
md"""
### Geha
"""

# ╔═╡ 64145fcd-5db1-444d-adb5-abcf68de8465
md"""
# Adding the ghouls stars
"""

# ╔═╡ 050f97c2-d424-4542-af89-b9cda7b195f6
function plot_samples(samples)
    pairplot(samples[:, [:μ, :σ, :A, :B]])
end

# ╔═╡ 843dd37b-7af5-42e7-96b6-d1bc405d8992
plot_samples(fit_vlos_grad(rv_desi))

# ╔═╡ adbd8e81-f86b-4bee-9750-ad3c5402f8f1
plot_samples(fit_vlos(li_memb))

# ╔═╡ 10a6a914-ba1d-4676-ab01-ee479aebd87a
plot_samples(fit_vlos_grad(li_memb, fix_pm=true))

# ╔═╡ 6f20f141-2c6a-450a-ab39-d3745a5f35d6
plot_samples(fit_vz(ghouls, fix_pm=true))

# ╔═╡ 2ecec5c4-1ef1-45bb-a6f1-d45a77719d45
plot_samples(fit_vlos_grad(ghouls, fix_pm=true))

# ╔═╡ 18d9b304-2fc6-4c55-9ab3-33ecd842c5ad
plot_samples(fit_vlos_grad(geha_memb_nobin, fix_pm=true))

# ╔═╡ 23789136-2509-4e36-881f-833d779a0654
plot_samples(fit_vlos_grad(geha_memb, fix_pm=true))

# ╔═╡ 708d50ae-b795-453b-bdfd-969688329bdf
function add_ghoules(df)
    df_new = copy(df)

    
    idx_all = collect(eachindex(ghouls.source_id))
    filt_in = ghouls.source_id .∈ [df.source_id[.!ismissing.(df.source_id)]]
    idx_in = idx_all[filt_in]
    idx_out = idx_all[.!filt_in]

    @info "found $(sum(filt_in)) matches out of $(size(ghouls, 1)) GHOULS stars"
    for i in idx_in
        matches = .!ismissing.(df.source_id) .& (df.source_id .== ghouls.source_id[i])
        idx = findfirst(matches)
        df_new[idx, :RV] = ghouls.RV[i]
        df_new[idx, :RV_err] = ghouls.RV_err[i]

    end

    for i in idx_out
        row = DataFrame(ghouls[i, :], copycols=true)
	    append!(df_new, row, cols=:union)
    end


    return df_new
end

# ╔═╡ 6a939305-1d87-48e4-bf74-4aab1c4ee0fe
geha_ghouls = add_ghoules(geha_memb)

# ╔═╡ 7fde5dfd-6573-4759-8299-0ff893e96b20
li_geha = vcat(li_memb, geha_memb, cols=:union)

# ╔═╡ 19555398-b466-41fe-a08f-21ac01cad459
li_geha_ghouls = add_ghoules(li_geha)

# ╔═╡ cfe879dc-c39d-4936-9bb7-e8115e1d7b6b
li_ghouls = add_ghoules(li_memb)

# ╔═╡ a6634893-e405-4e66-bfe2-afee2e43a711
all_cats = add_ghoules(vcat(li_memb, geha_memb, rv_desi, cols=:union))

# ╔═╡ 5f623bc0-1416-47b5-a4fe-a017933d58d0
rv_desi.targetid .∈ [[vec(geha_memb.gaia); vec(li_memb.source_id)]]

# ╔═╡ 9a8d0205-4699-4e56-9f06-05b71d38ace9
plot_samples(fit_vlos_grad(geha_ghouls))

# ╔═╡ 275d6d5d-381e-44d9-bcb9-61af07a84779
plot_samples(fit_vlos_grad(li_ghouls, fix_pm=true))

# ╔═╡ 827cc2bf-2a64-42b4-972b-1c833141d331
plot_samples(fit_vlos_grad(li_geha, fix_pm=true))

# ╔═╡ cb5a4748-8a95-497f-a6cc-d3cf07101704
plot_samples(fit_vlos_grad(li_geha_ghouls, fix_pm=true))

# ╔═╡ 3d5b94f3-a91a-48c0-b147-f00ecf1bd66b
plot_samples(fit_vlos_grad(all_cats))

# ╔═╡ 9e966538-d6ac-4c84-bfbb-bce0465903c0
plot_samples(fit_vlos_grad(all_cats, fix_pm=true))

# ╔═╡ 58cbde90-e5e1-4d45-bff6-2929edf15dd5
md"""
# Summarizing
"""

# ╔═╡ 0aa4c95f-482b-4b71-a93f-badfbc1312db
let
    fig = Figure(size=(3, 5) .* 72)
    ax = Axis(fig[1,1],
              xlabel = "vlos / kms"
             )


    hideydecorations!()
    N = 1
    dN = size(ghouls, 1)
    errorscatter!(ghouls.RV, N:N+dN-1, xerror=ghouls.RV_err)
    N += dN

    dN = size(geha_memb, 1)
    errorscatter!(geha_memb.RV, N:N+dN-1, color=geha_memb.F_scatter .> 0, xerror=geha_memb.RV_err)
    N += dN


    dN = size(rv_desi, 1)
    errorscatter!(rv_desi.RV, N:N+dN-1, xerror=rv_desi.RV_err)
    N += dN

    
    dN = size(li_memb, 1)
    errorscatter!(li_memb.RV, N:N+dN-1, xerror=li_memb.RV_err)
    N += dN


    vlines!(190.1, color=:black)
    vspan!(190.1 - 4.5, 190.1 + 4.5, color=:black, alpha=0.2)
    fig
end

# ╔═╡ Cell order:
# ╠═99c6d8e6-3555-4730-8090-3042ed02e293
# ╟─3ed8c28f-5908-42dc-a56b-24a9b2685a07
# ╠═8b3ad5b9-0ab3-4349-90d0-013ac96ff6b1
# ╠═0b8f0193-f1e5-471e-8c34-498ac827be63
# ╠═ad79710a-0392-4b75-94ac-23881376a70b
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
# ╠═3eb74a2e-ca74-4145-a2a4-7ffbe5fffe94
# ╠═3e0eb6d1-6be4-41ec-98a5-5e9167506e61
# ╠═66c35421-f6d3-4b2d-86e4-319f5476b222
# ╠═00cd5ad7-ab0e-428f-ba00-05ef6fc86806
# ╠═2d110151-f7f3-4b09-8684-a2fc4327814b
# ╠═84509e42-8484-410a-8a76-38473b9f4b71
# ╟─8b0d5ad4-2858-47dd-93c4-224fa9e016c8
# ╟─cdf1c107-0ad0-4d1b-a22e-33909da36646
# ╠═1cc307ef-948c-40c0-8c7c-e7527e35e962
# ╠═52eec05d-04bb-4c30-b39a-18844943faf9
# ╠═6b18be2c-b904-42ca-956f-a57932fc22d3
# ╠═ff444add-f0d4-4fe3-836c-fc2df0e5b924
# ╠═21748f27-89d1-4f82-a546-b0a1631bfbc4
# ╠═eac815ec-680c-42f9-aa40-fa8e87daf2b4
# ╠═00ee5472-b564-4af4-96ac-385bc5457fb1
# ╠═d572fc24-211a-4ed3-949e-3f4baddd576c
# ╠═95ef12d2-174a-47c3-a106-9b4005b2a80d
# ╠═fdb171d8-1f90-400d-a22c-165dacd323cc
# ╠═71222696-75a8-452b-b07e-b5cb36d5183c
# ╠═c8f64d50-e239-444c-9170-79a6347a107d
# ╠═4a865a65-39ae-44e7-9ed8-249d3eaf0ab0
# ╠═fc029084-02b2-49e7-a0a0-71ee095d6019
# ╠═487e09e7-e7af-416e-b085-21daefb4193e
# ╠═80a1d896-a2e7-4b58-b2c9-ab062567625d
# ╟─ef00c4d0-df71-4b31-a81e-380b705b6e1c
# ╠═843dd37b-7af5-42e7-96b6-d1bc405d8992
# ╠═0e71f301-4e38-4ab0-9453-d3586f5642f7
# ╠═adbd8e81-f86b-4bee-9750-ad3c5402f8f1
# ╠═10a6a914-ba1d-4676-ab01-ee479aebd87a
# ╟─23f95039-3c13-47d1-9e3f-98ed56dba32b
# ╠═6f20f141-2c6a-450a-ab39-d3745a5f35d6
# ╠═2ecec5c4-1ef1-45bb-a6f1-d45a77719d45
# ╠═6edf6e75-c3b6-4de2-88e3-c2f5f7a6bd5a
# ╠═18d9b304-2fc6-4c55-9ab3-33ecd842c5ad
# ╠═23789136-2509-4e36-881f-833d779a0654
# ╠═64145fcd-5db1-444d-adb5-abcf68de8465
# ╠═050f97c2-d424-4542-af89-b9cda7b195f6
# ╠═708d50ae-b795-453b-bdfd-969688329bdf
# ╠═6a939305-1d87-48e4-bf74-4aab1c4ee0fe
# ╠═7fde5dfd-6573-4759-8299-0ff893e96b20
# ╠═19555398-b466-41fe-a08f-21ac01cad459
# ╠═cfe879dc-c39d-4936-9bb7-e8115e1d7b6b
# ╠═a6634893-e405-4e66-bfe2-afee2e43a711
# ╠═5f623bc0-1416-47b5-a4fe-a017933d58d0
# ╠═9a8d0205-4699-4e56-9f06-05b71d38ace9
# ╠═275d6d5d-381e-44d9-bcb9-61af07a84779
# ╠═827cc2bf-2a64-42b4-972b-1c833141d331
# ╠═cb5a4748-8a95-497f-a6cc-d3cf07101704
# ╠═3d5b94f3-a91a-48c0-b147-f00ecf1bd66b
# ╠═9e966538-d6ac-4c84-bfbb-bce0465903c0
# ╠═58cbde90-e5e1-4d45-bff6-2929edf15dd5
# ╠═0aa4c95f-482b-4b71-a93f-badfbc1312db
