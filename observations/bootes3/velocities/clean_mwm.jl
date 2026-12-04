### A Pluto.jl notebook ###
# v1.0.4

using Markdown
using InteractiveUtils

# ╔═╡ 04bbc735-e0b4-4f0a-9a83-e50c8b923caf
begin 
	import Pkg; Pkg.activate()
	
	using CSV, DataFrames
	using PythonCall
	using Arya
	using CairoMakie

	import LilGuys as lguys
end

# ╔═╡ 23b3766e-15b7-4b1e-bb41-d6af36a59caf
using PyFITS

# ╔═╡ 7ed5bcf5-dfc3-4e79-a608-d503124a1e96
using LilGuys

# ╔═╡ bfbc042f-f2ac-4abe-83ec-756f32b7944a
import DataFrames: rename!

# ╔═╡ 257caa92-ccce-44ff-88ee-6a9c550ae5d9
CairoMakie.activate!(type=:png)

# ╔═╡ 36634dea-21bc-4823-8a15-7bce20b6fc17
import TOML

# ╔═╡ 9a20ce08-79ce-4e23-ac4d-1c0af8de6ea7
module RVUtils
	include("../../rv_utils.jl")
end

# ╔═╡ 3e0eb6d1-6be4-41ec-98a5-5e9167506e61
data_dir = "../data/"

# ╔═╡ c470c2b9-093d-42ab-b96d-9dac231ccabc
md"""
## Data loading
"""

# ╔═╡ d6a2ebb4-f125-4f28-9009-fc67d5dda5a1
raw_table = CSV.read("../data/desi_boo3.csv", DataFrame)

# ╔═╡ dc46718d-27fc-4805-8b52-9c39f655847e
length(unique(raw_table.targetid))

# ╔═╡ 78665818-7c24-4eb7-893f-d72e8458b893
begin
    desi_all = copy(raw_table)
    rename!(desi_all, Dict(
        :target_ra => :ra, 
        :target_dec => :dec,
        :vrad => :RV,
        :vrad_err => :RV_err
    ))
    desi_all
end

# ╔═╡ 0137b308-f0c6-4e73-afa6-346797b6f304
j24 = read_fits("$data_dir/j24_2c.fits") 

# ╔═╡ 2c4eabb0-3af9-4b6f-b15d-9ed3b4290040
xmatch_max = 0.5

# ╔═╡ d321c481-0ceb-4e3b-b5fc-12af735155e3
filt_xmatch, idx_xmatch = RVUtils.xmatch(desi_all, j24, xmatch_max)

# ╔═╡ 96e1413d-e4fd-48af-8cde-73a5fcb4976a
begin 
	source_id = allowmissing(j24.source_id[idx_xmatch])
	source_id[.!filt_xmatch] .= missing
end

# ╔═╡ 019004c0-06ad-4e50-a79c-8e39520227d2
scatter(ismissing.(source_id) .+ 0.1*randn(length(source_id)), log10.(desi_all.RV_err))

# ╔═╡ a6f7f1a1-2dad-4397-9565-7b2aaf1fa733
F_best = RVUtils.get_f_best.([j24], source_id)

# ╔═╡ 412148d2-3b14-400a-b93b-f4aa18965d8d
F_match = F_best .=== 1.

# ╔═╡ 5075f171-3393-4ca0-9429-f5ec60dcfdc1


# ╔═╡ 28a22929-89f2-422d-9cf0-b06d7e45d9a4
df_w_duplicates = let
	df = copy(desi_all)
	df[!, :source_id] .= source_id
	df[!, :F_match] = F_match
	df[!, :F_scatter] .= true
	df[!, :ra_gaia] = j24.ra[idx_xmatch]
	df[!, :dec_gaia] = j24.dec[idx_xmatch]

	for col in [:PSAT, :PSAT_NOSPACE, :pmra, :pmdec, :pmra_error, :pmdec_error]
		val = j24[idx_xmatch, col]
		val = ifelse.(filt_xmatch, val, missing)
		df[!, col] = val
	end

	df
end

# ╔═╡ 306654a3-245d-4239-8f6c-8fff8e0fdef3
df_out = let 
	df = sort(df_w_duplicates, order(:rv_err))
	filt = nonunique(df, :source_id)
	
	df[.!filt, :]
end

# ╔═╡ f71152ad-d576-4205-bece-92c85783c089
write_fits("processed/rv_desi.fits", df_out, overwrite=true)

# ╔═╡ 4b8a45ce-4862-4842-8c60-bae9a64acd75
md"""
### Sanity checks with sourceid matching
"""

# ╔═╡ ab16ed53-87c2-4ea0-a813-166cbc2b876f
DataFrames.order

# ╔═╡ ca2a6d8e-5389-4026-b9f8-f52ad348d592
sum(j24.source_id .== 1451833292625649408)

# ╔═╡ d7be9ae0-dcf0-4e68-985f-2f2f336c3c51
 length(unique(skipmissing(df_out.source_id))), sum(filt_xmatch)

# ╔═╡ c1295419-0a18-49a4-aea9-da9841e1b92b
sum(df_out.F_match)

# ╔═╡ 8b62a94f-2040-47b6-8fef-6257112b1274
sum(F_match) / length(F_match)

# ╔═╡ 011700b8-5dcc-409b-807c-952ea9726992
@assert size(df_out[nonunique(df_out, :source_id, keep=:noduplicates), :], 1) == 0 "duplicated source IDs"

# ╔═╡ 70dbd229-281a-4796-873d-4be2a4000e34
md"""
# Numbers
"""

# ╔═╡ 9ac3364e-5532-457e-b29b-bfb10d32e845
matching = j24[idx_xmatch[F_match], :]

# ╔═╡ 0ec7a636-0652-46af-92a9-a5c95c43c38c
matched = df_out[df_out.F_match, :]

# ╔═╡ 708312a6-da04-44e1-88dd-bdafc8104468
sum(nonunique(matched, :source_id))

# ╔═╡ 449af20a-b108-46d7-87a8-da728cee22d3
good = matching[(matching.F_BEST .=== 1.) .& (matching.PSAT .> 0.1), :]

# ╔═╡ 1cea4d52-c250-494e-ae9c-58b1c0fe2cb2
filt_memb = df_out.F_match .& (df_out.PSAT_NOSPACE .> 0.01) .& (df_out.RV_err .< 50) .& (abs.(df_out.RV) .< 300)

# ╔═╡ 60b5f2e7-afe3-4124-9283-c6e47a154e79
sum(filt_memb)

# ╔═╡ 94fbb0b3-991c-4c9f-9cd4-d296642d8153
hist(df_out.RV)

# ╔═╡ 51466d85-558b-4d0c-8de6-51478783a667
hist(df_out.RV[df_out.RV_err .< 10], bins=-200:10:250)

# ╔═╡ 87ddd4d1-87a7-42ab-8149-6383ad6c786e
hist(df_out.RV[filt_memb])

# ╔═╡ d5d6ffe0-1cc6-4497-bab3-999a2451485c
let
    fig = Figure()
    ax = Axis(
        fig[1,1], 
        xlabel = "BP - RP",
        ylabel = "G",
        yreversed = true
    )
        
    scatter!(matching.bp_rp, matching.phot_g_mean_mag, color=matching.L_CMD_SAT, markersize=1)
    scatter!(matching.bp_rp[filt_memb], matching.phot_g_mean_mag[filt_memb])

    fig
end

# ╔═╡ 6bf14061-de86-4b19-978c-1f2485418c4c
df_out[filt_memb, [:source_id, :RV, :RV_err, :PSAT]]

# ╔═╡ 86a3c879-f5a2-4d7d-8e20-729c77845e9c
obs_props = TOML.parsefile("../observed_properties.toml")

# ╔═╡ dc5fead4-1e1f-4034-bfa4-53e4aa21f550
ra0 = obs_props["ra"]

# ╔═╡ df0ec47a-497e-46e4-99a2-ab0ee9224b05
dec0 = obs_props["dec"]

# ╔═╡ 59be70e2-2ba7-4dca-8a85-f80633e82bd1
xi, eta = LilGuys.to_tangent(matched.ra, matched.dec, ra0, dec0)

# ╔═╡ 722185eb-4964-43c6-8023-a6d6ee3091d7
xi2, eta2 = LilGuys.to_tangent(matching.ra, matching.dec, ra0, dec0)

# ╔═╡ 361bc0c6-ab2e-4412-a9fe-47608e33cada
let
    fig = Figure()
    ax = Axis(
        fig[1,1],
        xlabel = "xi",
        ylabel = "eta",
        aspect = DataAspect()
    )

    scatter!(xi, eta, markersize=2)
    scatter!(xi2, eta2, markersize=1)

    fig
end

# ╔═╡ dddac626-f458-4408-bff0-d7562a19413e
dist = @. sqrt((xi-xi2)^2 + (eta - eta2)^2)

# ╔═╡ 9d04f4c5-ddb9-45a2-bc05-b930e77f2804
hist(dist * 3600, bins=300,
    axis=(;
         xlabel = "xmatch distance (arcsec)", 
         ylabel = "count")
    )

# ╔═╡ Cell order:
# ╠═04bbc735-e0b4-4f0a-9a83-e50c8b923caf
# ╠═bfbc042f-f2ac-4abe-83ec-756f32b7944a
# ╠═257caa92-ccce-44ff-88ee-6a9c550ae5d9
# ╠═23b3766e-15b7-4b1e-bb41-d6af36a59caf
# ╠═7ed5bcf5-dfc3-4e79-a608-d503124a1e96
# ╠═36634dea-21bc-4823-8a15-7bce20b6fc17
# ╠═9a20ce08-79ce-4e23-ac4d-1c0af8de6ea7
# ╠═3e0eb6d1-6be4-41ec-98a5-5e9167506e61
# ╟─c470c2b9-093d-42ab-b96d-9dac231ccabc
# ╠═d6a2ebb4-f125-4f28-9009-fc67d5dda5a1
# ╠═dc46718d-27fc-4805-8b52-9c39f655847e
# ╠═78665818-7c24-4eb7-893f-d72e8458b893
# ╠═0137b308-f0c6-4e73-afa6-346797b6f304
# ╠═2c4eabb0-3af9-4b6f-b15d-9ed3b4290040
# ╠═d321c481-0ceb-4e3b-b5fc-12af735155e3
# ╠═96e1413d-e4fd-48af-8cde-73a5fcb4976a
# ╠═019004c0-06ad-4e50-a79c-8e39520227d2
# ╠═a6f7f1a1-2dad-4397-9565-7b2aaf1fa733
# ╠═412148d2-3b14-400a-b93b-f4aa18965d8d
# ╠═5075f171-3393-4ca0-9429-f5ec60dcfdc1
# ╠═28a22929-89f2-422d-9cf0-b06d7e45d9a4
# ╠═306654a3-245d-4239-8f6c-8fff8e0fdef3
# ╠═f71152ad-d576-4205-bece-92c85783c089
# ╟─4b8a45ce-4862-4842-8c60-bae9a64acd75
# ╠═ab16ed53-87c2-4ea0-a813-166cbc2b876f
# ╠═708312a6-da04-44e1-88dd-bdafc8104468
# ╠═ca2a6d8e-5389-4026-b9f8-f52ad348d592
# ╠═d7be9ae0-dcf0-4e68-985f-2f2f336c3c51
# ╠═c1295419-0a18-49a4-aea9-da9841e1b92b
# ╠═8b62a94f-2040-47b6-8fef-6257112b1274
# ╠═011700b8-5dcc-409b-807c-952ea9726992
# ╠═70dbd229-281a-4796-873d-4be2a4000e34
# ╠═9ac3364e-5532-457e-b29b-bfb10d32e845
# ╟─0ec7a636-0652-46af-92a9-a5c95c43c38c
# ╠═449af20a-b108-46d7-87a8-da728cee22d3
# ╠═1cea4d52-c250-494e-ae9c-58b1c0fe2cb2
# ╠═60b5f2e7-afe3-4124-9283-c6e47a154e79
# ╠═94fbb0b3-991c-4c9f-9cd4-d296642d8153
# ╠═51466d85-558b-4d0c-8de6-51478783a667
# ╠═87ddd4d1-87a7-42ab-8149-6383ad6c786e
# ╠═d5d6ffe0-1cc6-4497-bab3-999a2451485c
# ╠═6bf14061-de86-4b19-978c-1f2485418c4c
# ╠═59be70e2-2ba7-4dca-8a85-f80633e82bd1
# ╠═86a3c879-f5a2-4d7d-8e20-729c77845e9c
# ╠═dc5fead4-1e1f-4034-bfa4-53e4aa21f550
# ╠═df0ec47a-497e-46e4-99a2-ab0ee9224b05
# ╠═722185eb-4964-43c6-8023-a6d6ee3091d7
# ╠═361bc0c6-ab2e-4412-a9fe-47608e33cada
# ╠═dddac626-f458-4408-bff0-d7562a19413e
# ╠═9d04f4c5-ddb9-45a2-bc05-b930e77f2804
