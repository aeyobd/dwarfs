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
import DataFrames: rename!, innerjoin

# ╔═╡ 257caa92-ccce-44ff-88ee-6a9c550ae5d9
CairoMakie.activate!(type=:png)

# ╔═╡ 36634dea-21bc-4823-8a15-7bce20b6fc17
import TOML

# ╔═╡ 9a20ce08-79ce-4e23-ac4d-1c0af8de6ea7
module RVUtils
	include("..//rv_utils.jl")
end

# ╔═╡ 3e0eb6d1-6be4-41ec-98a5-5e9167506e61
data_dir = "./data/"

# ╔═╡ c470c2b9-093d-42ab-b96d-9dac231ccabc
md"""
## Data loading
"""

# ╔═╡ 0137b308-f0c6-4e73-afa6-346797b6f304
j24 = read_fits("$data_dir/j24_2c.fits") 

# ╔═╡ bbd3d362-39ea-48db-b6f4-bf493f20ff2f
rr_lyrae = read_fits("$data_dir/gaia_rrl.fits") 

# ╔═╡ ee3a776b-30bc-4239-bea3-5843ad1f9d4d
combined = innerjoin(j24, rr_lyrae, on=:source_id, makeunique=true)

# ╔═╡ 94a63000-f4af-42e2-a73b-481cb9604b16
scatter(combined.xi, combined.eta, markersize=3,
       axis=(;
            xlabel = "xi / deg",
            ylabel = "eta / deg", 
             xreversed = true,
             aspect = DataAspect(),
            ))

# ╔═╡ 98350ea4-5a61-4c72-90ca-44f2cdf7cd64
possible_members = combined[.!ismissing.(combined.PSAT_NOSPACE) .& (combined.PSAT_NOSPACE .> 0.1), :]

# ╔═╡ c8cb46f8-db42-420f-8a38-24f5cee54bbc
possible_members.zp_mag_g

# ╔═╡ 67a0dba3-2372-4dd8-9cd8-68b69f716d94
boo_memb = j24[.!ismissing.(j24.PSAT) .& (j24.PSAT .> 0.5), :]

# ╔═╡ f7798cc1-1967-4e79-9448-5cd921255da4
let
fig = Figure()
    ax = Axis(fig[1,1], 
             xlabel = "BP - RP",
             ylabel = "G",
             yreversed = true)

    scatter!(boo_memb.bp_rp, boo_memb.phot_g_mean_mag, color=:black, markersize=1, label="Gaia cand.")
    scatter!(combined.bp_rp, combined.phot_g_mean_mag,  markersize=3, label="RRL")
        
    scatter!(possible_members.bp_rp, possible_members.phot_g_mean_mag, label="members")

    Legend(fig[1,2], ax)

    fig
end

# ╔═╡ 084c483b-c516-4ff2-80c8-5badd49a43af
let
fig = Figure()
    ax = Axis(fig[1,1], 
             xlabel = "xi",
             ylabel = "eta",
             xreversed = true,
              aspect = DataAspect()
             )

    scatter!(boo_memb.xi, boo_memb.eta, color=:black, markersize=1, label="Gaia cand.")
    scatter!(combined.xi, combined.eta, markersize=3, label="RRL")
        
    scatter!(possible_members.xi, possible_members.eta, label="members?")

    Legend(fig[1,2], ax)

    fig
end

# ╔═╡ 2a146453-3df2-475a-83aa-4829e266398e
let
fig = Figure()
    ax = Axis(fig[1,1], 
             xlabel = "pmra",
             ylabel = "pmdec",
             xreversed = true,
              aspect = DataAspect(),
              limits=(-3, 3, -3, 3)
             )

    scatter!(boo_memb.pmra, boo_memb.pmdec, color=:black, markersize=1, label="Gaia cand.")
    scatter!(combined.pmra, combined.pmdec,  markersize=3, label="RRL")
        
    scatter!(possible_members.pmra, possible_members.pmdec, label="memb?")
    Legend(fig[1,2], ax)


    fig
end

# ╔═╡ 3d37ce01-df67-49c4-95dd-5945d52051de
write_fits("data/j24_x_rrl.fits", combined, overwrite=true)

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
# ╠═0137b308-f0c6-4e73-afa6-346797b6f304
# ╠═bbd3d362-39ea-48db-b6f4-bf493f20ff2f
# ╠═ee3a776b-30bc-4239-bea3-5843ad1f9d4d
# ╠═94a63000-f4af-42e2-a73b-481cb9604b16
# ╠═98350ea4-5a61-4c72-90ca-44f2cdf7cd64
# ╠═c8cb46f8-db42-420f-8a38-24f5cee54bbc
# ╠═67a0dba3-2372-4dd8-9cd8-68b69f716d94
# ╠═f7798cc1-1967-4e79-9448-5cd921255da4
# ╠═084c483b-c516-4ff2-80c8-5badd49a43af
# ╠═2a146453-3df2-475a-83aa-4829e266398e
# ╠═3d37ce01-df67-49c4-95dd-5945d52051de
