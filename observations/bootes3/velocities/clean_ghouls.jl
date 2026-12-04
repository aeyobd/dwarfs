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
ghouls_raw = CSV.read("../data/ghouls_velocities.txt", DataFrame, ignorerepeated=true, delim=" ")

# ╔═╡ 0137b308-f0c6-4e73-afa6-346797b6f304
j24 = read_fits("$data_dir/j24_2c.fits") 

# ╔═╡ 5d62132f-8351-4c93-8d1d-2db123ec9791
function get_matching_row(source_id, df)
    matches = df.source_id .== source_id
    @assert sum(matches) == 1
    return findfirst(matches)
end

# ╔═╡ 577913f2-c338-481a-86c8-70c819d75490
idxs_j24 = get_matching_row.(ghouls_raw.source_id, [j24])

# ╔═╡ 28a22929-89f2-422d-9cf0-b06d7e45d9a4
df_out = let
	df = j24[idxs_j24, :]
	df[!, :RV] = ghouls_raw.RV
	df[!, :RV_err] = ghouls_raw.RV_err
	df
end

# ╔═╡ ca8769d9-9038-4549-b954-6c06b1cf38b5
@assert all(df_out.source_id .== ghouls_raw.source_id)

# ╔═╡ f71152ad-d576-4205-bece-92c85783c089
write_fits("processed/rv_ghouls.fits", df_out, overwrite=true)

# ╔═╡ Cell order:
# ╠═04bbc735-e0b4-4f0a-9a83-e50c8b923caf
# ╠═257caa92-ccce-44ff-88ee-6a9c550ae5d9
# ╠═23b3766e-15b7-4b1e-bb41-d6af36a59caf
# ╠═7ed5bcf5-dfc3-4e79-a608-d503124a1e96
# ╠═36634dea-21bc-4823-8a15-7bce20b6fc17
# ╠═9a20ce08-79ce-4e23-ac4d-1c0af8de6ea7
# ╠═3e0eb6d1-6be4-41ec-98a5-5e9167506e61
# ╟─c470c2b9-093d-42ab-b96d-9dac231ccabc
# ╠═d6a2ebb4-f125-4f28-9009-fc67d5dda5a1
# ╠═0137b308-f0c6-4e73-afa6-346797b6f304
# ╠═5d62132f-8351-4c93-8d1d-2db123ec9791
# ╠═577913f2-c338-481a-86c8-70c819d75490
# ╠═28a22929-89f2-422d-9cf0-b06d7e45d9a4
# ╠═ca8769d9-9038-4549-b954-6c06b1cf38b5
# ╠═f71152ad-d576-4205-bece-92c85783c089
