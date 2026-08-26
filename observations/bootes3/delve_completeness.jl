### A Pluto.jl notebook ###
# v1.0.1

using Markdown
using InteractiveUtils

# ╔═╡ 4c482a6f-9cd3-4704-b8ce-b23e0f1a293f
begin
	import Pkg; Pkg.activate()

	using LilGuys
	using Arya, CairoMakie
	FIGDIR = "./figures"
end

# ╔═╡ 34c475e5-1eb9-482a-a29b-182caad50313
using DataFrames

# ╔═╡ e3cb612c-7c1f-4688-8aa0-3cc4de19ec9b
using PyFITS

# ╔═╡ 12f1c226-96d0-4a53-90f2-48575e6f2031
md"""
# The completeness of DELVE
The aim of this notebook is to qualitatively explore the spatial variation in the apparent completeness in DELVE. If completeness varies as a function of position, streams may be dubious, and we would like to ensure that Styx exists as believed.

We may explore completeness with the following parameters
- 5-sigma point-source depth (derived). 


"""

# ╔═╡ 015eae5d-515c-4fa4-9a44-fc478692cd44
CairoMakie.activate!(type=:png)

# ╔═╡ e8c0e80d-336e-4f23-b826-278d90d732d1
import TOML

# ╔═╡ 89f8f6de-4569-4b96-9f3c-15841e98b49f
import StatsBase: median

# ╔═╡ c62a3752-30d6-425e-a8cd-13347bbf1983
import KernelDensity: kde

# ╔═╡ e560b3a4-249d-11f1-a7d8-918587896934
module Utils
	include("delve_utils.jl")
end

# ╔═╡ 34faf116-2182-49c7-a239-ad622bca9fff
grillmair09_xi = [24.046071858346227, 20.027734800297978, 16.20445819723798, 12.44329837831643, 8.212939086585296, -0.0006876396768085158, 3.8821844020399965, -2.9607472351154662, -5.4944702309323254]

# ╔═╡ 834e4d2c-2f3d-4d8f-aa9b-df33e7bac88a
grillmair09_eta = [7.178929471322114, 6.553063084452138, 5.066975055716812, 3.9928468036547162, 2.5230717387475003, 0.18710127057309833, 1.505234699895075, -1.5705631418921513, -3.5235236001868717]

# ╔═╡ 9117441e-189b-4a62-be6e-373f9aab47f9
md"""
# Data loading / preperation
"""

# ╔═╡ 6ed9796f-b522-4e62-82b5-62f0297c1e35
obs_props = TOML.parsefile("observed_properties.toml")

# ╔═╡ 90a3ba08-28eb-4529-bfb7-c6d01b3dd979
R_h = obs_props["R_h"]

# ╔═╡ cc053f1a-0151-4a18-91b2-8e403cb9d148
ra0, dec0 = obs_props["ra_original"], obs_props["dec_original"]

# ╔═╡ f63389bf-77fe-4495-9be5-b4f86f84dc57
stars = let
	df = read_fits("data/delve_dr2_good.fits")
	df[!, :bp_rp] = df.gmag .- df.rmag
	df[!, :G] = df.gmag

	df[!, :xi], df[!, :eta] = LilGuys.to_tangent(df.ra, df.dec, ra0, dec0)
	df[!, :R] = @. sqrt(df.xi^2 + df.eta^2)
	df
end

# ╔═╡ ed8b8c35-7afb-457d-a5c6-d9a16a497937
md"""
# Plotting utilities
"""

# ╔═╡ 72c9db08-0c9e-4188-a300-8f6034029c66
function kernel_mode(data::AbstractVector{<:Real}; bandwidth::Real)
    k = kde(data; bandwidth=bandwidth)
    mode_idx = argmax(k.density)
    return k.x[mode_idx]
end

# ╔═╡ 8c90c029-aedc-4745-84ed-911efe78b8d5
function five_sigma_depth(values)
	mags = first.(values)
	errs = last.(values)

	magerr_0 = 0.2
	magerr_w = 0.05
	filt = magerr_0 - magerr_w .<= errs .<= magerr_0 + magerr_w
	if sum(filt) == 0
		return NaN
	else
		return median(mags[filt])
	end
end

# ╔═╡ d28e2b85-79cd-4473-a735-6e46c77ec1eb
function binned_stats(x, y, z, stat_func; x_bins=45, y_bins=45)
    x_edges = range(minimum(x), maximum(x), length=x_bins + 1)
    y_edges = range(minimum(y), maximum(y), length=y_bins + 1)

    mode_grid = fill(NaN, x_bins, y_bins)

    for i in 1:x_bins
        for j in 1:y_bins
            mask = (x_edges[i] .<= x .< x_edges[i+1]) .&
                   (y_edges[j] .<= y .< y_edges[j+1])
            z_vals = z[mask]
			
            if length(z_vals) >= 2
                mode_grid[i, j] = stat_func(z_vals)
            end
        end
    end

    x_centers = collect(0.5 .* (x_edges[1:end-1] .+ x_edges[2:end]))
    y_centers = collect(0.5 .* (y_edges[1:end-1] .+ y_edges[2:end]))

    return Utils.DensityMap(x_centers, y_centers, mode_grid)
end

# ╔═╡ 11d6dc5e-b762-4f99-9365-710d0015e580
function tangent_axis(gs)
	ax = Axis(gs,
			 xlabel = "xi / deg",
			 ylabel = "eta / deg",
			 xreversed = true, 
			 aspect=DataAspect(),
			 limits=(extrema(stars.xi), extrema(stars.eta)))
end

# ╔═╡ 4cb2d976-e4a2-49fc-b026-e0465a7807a9
function plot_stream_nodes!()
	scatter!(grillmair09_xi, grillmair09_eta, color=COLORS[3])

	arc!((0, 0), 0, 2π, R_h / 60, color=COLORS[3])
end

# ╔═╡ 341d33bf-fc9c-4264-8513-05d7fa4ee45b
function plot_density_map(density_map; colorlabel="", kwargs...)
	fig = Figure(size=(5, 4) .* 72)

	ax = tangent_axis(fig[1,1])

	p = heatmap!(density_map.x, density_map.y, density_map.density; kwargs...)
	plot_stream_nodes!()
	@info minimum(density_map.density[isfinite.(density_map.density)])
	@info diff(density_map.x)[1]
	Colorbar(fig[1,2], p, label=colorlabel)
	fig
end

# ╔═╡ 7a9a905a-8b3c-490c-ab9a-c8b3c581d1a7
kernel_mode(stars.gmag, bandwidth=0.05)

# ╔═╡ 7d1c5c26-0a44-42a6-b15b-c708dcd3a505
five_sigma_depth(zip(stars.gmag, stars.magerr_psf_g))

# ╔═╡ 0886ca9e-b31e-465a-aab9-fc46068ae91b
five_sigma_depth(zip(stars.rmag, stars.magerr_psf_r))

# ╔═╡ 3dc66a1c-c555-4a56-896a-214529e2e50d
md"""
# Plots
"""

# ╔═╡ 021bc8cb-0449-4cae-898a-b7258bf7d6ef
let 
	modes = binned_stats(stars.xi, stars.eta, stars.gmag, x -> kernel_mode(x, bandwidth=0.2))
		
	fig = plot_density_map(modes, colorrange=(23.4, 24) .- 0.2, colorlabel="peak g mag")
	@savefig "delve_sky_g_mode"

end

# ╔═╡ c0459b64-2393-45dd-aac0-9d193866134a
let 
	modes = binned_stats(stars.xi, stars.eta, stars.rmag, x -> kernel_mode(x, bandwidth=0.2), x_bins=30, y_bins=30)
		
	fig = plot_density_map(modes, colorrange=(22.2, 23.5) .- 0.3, colorlabel = "peak r mag")

	@savefig "delve_sky_r_mode"

end

# ╔═╡ 1d94e532-d99e-47e1-ab62-8b3c5692f4ee
let
	m = binned_stats(stars.xi, stars.eta, collect(zip(stars.gmag, stars.magerr_psf_g)), five_sigma_depth,)
	
	fig = plot_density_map(m, colorlabel="5σ depth g",  colorrange=(23.5, 24))

	@savefig "delve_sky_r_depth"

end

# ╔═╡ 0b1aab30-6042-4d59-bfef-e1ed7b17082e
let
	m = binned_stats(stars.xi, stars.eta, collect(zip(stars.rmag, stars.magerr_psf_r)), five_sigma_depth)

	fig = plot_density_map(m, colorlabel="5σ depth r", colorrange=(22.9, 23.5))

	@savefig "delve_sky_r_depth"
end

# ╔═╡ 6d13a07c-c01b-4083-af89-7c67f80c0959
A_r_g = 2.140 /3.186

# ╔═╡ 642505d1-ef26-4a68-ba4a-2a39c3c06d6b
md"""
# Using dataframe properties
"""

# ╔═╡ 1bf9bdb4-418e-4333-936b-0b8ec18a735c
let
	fig = Figure(size=(5, 4) .* 72)
	ax = tangent_axis(fig[1,1])
	p = scatter!(stars.xi, stars.eta, color=stars.nepochs_g, markersize=1, rasterize=4)

	plot_stream_nodes!()

	Colorbar(fig[1,2], p, label="# epochs g")

	@savefig "delve_sky_g_epochs"

	fig
end

# ╔═╡ c8484d13-4755-452e-8891-9419ff205b14
let
	fig = Figure(size=(5, 4) .* 72)
	ax = tangent_axis(fig[1,1])
	p = scatter!(stars.xi, stars.eta, color=stars.nepochs_r, markersize=1, rasterize=4)
	plot_stream_nodes!()

	Colorbar(fig[1,2], p, label="# epochs r")

	@savefig "delve_sky_r_epochs"

	fig
end

# ╔═╡ d2a9b1a7-32b9-4fa0-9f7e-2838d2ef0f5c
let
	fig = Figure(size=(5, 4) .* 72)
	ax = tangent_axis(fig[1,1])
	p = scatter!(stars.xi, stars.eta, color=stars.t_eff_g, markersize=1, rasterize=4)
	plot_stream_nodes!()

	Colorbar(fig[1,2], p, label="eff t g")

	@savefig "delve_sky_exptime_g"

	fig
end

# ╔═╡ 8f780938-3a40-4239-ab8f-a1f233d7549c
let
	fig = Figure(size=(5, 4) .* 72)
	ax = tangent_axis(fig[1,1])
	p = scatter!(stars.xi, stars.eta, color=stars.t_eff_r, markersize=1, rasterize=4)
	plot_stream_nodes!()

	Colorbar(fig[1,2], p, label="eff t r")
	@savefig "delve_sky_exptime_r"

	fig
end

# ╔═╡ c46a6097-5b3d-4a99-8af3-8cbafa04df87
let
	fig = Figure(size=(5, 4) .* 72)
	ax = tangent_axis(fig[1,1])
	p = scatter!(stars.xi, stars.eta, color=stars.t_eff_r .+ stars.t_eff_g, markersize=1, rasterize=4)

	plot_stream_nodes!()
	
	Colorbar(fig[1,2], p, label="eff t g+r")

	@savefig "delve_sky_tot_exposure"

	fig
end

# ╔═╡ 2ec57ffe-8bd0-4f57-9105-18e057841bfb
let
	fig = Figure(size=(5, 4) .* 72)
	ax = tangent_axis(fig[1,1])
	p = scatter!(stars.xi, stars.eta, color=stars.A_g, markersize=1, rasterize=4)

	plot_stream_nodes!()
	
	Colorbar(fig[1,2], p, label="extinction A(g) / mag")

	fig
end

# ╔═╡ 198a4964-15bb-475c-a178-935746e72e7a
md"""
# Histograms and tests
"""

# ╔═╡ 89f9f774-b1af-444c-bbba-059cdfe278e5
let
	m = binned_stats(stars.xi, stars.eta, collect(zip(stars.gmag, stars.magerr_psf_g)), five_sigma_depth)

	hist(vec(m.density[isfinite.(m.density)]), bins=60)
end

# ╔═╡ bb2ec2cc-4e82-42c6-a0a4-f2abedfaf2ce
let
	m = binned_stats(stars.xi, stars.eta, collect(zip(stars.rmag, stars.magerr_psf_r)), five_sigma_depth)

	hist(vec(m.density[isfinite.(m.density)]),  bins=60)
end

# ╔═╡ a5ebd5f1-8578-4d8f-abdf-c3ef62caca27
md"""
# Extinction map
"""

# ╔═╡ 38a75e1f-bc21-4bdd-94a1-210fcab8b97f
import PythonCall

# ╔═╡ 57959ac4-cff1-439f-9e4c-9a275b683193
Dustmaps = PythonCall.pyimport("dustmaps.sfd")

# ╔═╡ 352d450a-d2de-4f17-83e8-4642c68bd332
DUSTMAP = Dustmaps.SFDQuery()

# ╔═╡ 07fcfb40-8bb9-4e52-8579-7883c43ec23a
SkyCoord = PythonCall.pyimport("astropy.coordinates").SkyCoord

# ╔═╡ d9c6b511-00fb-4cbc-aba3-5c1069ff282b
function get_extinction(ra, dec)
    icrss = SkyCoord(ra, dec, unit="degree", frame="icrs")

    ebv = PythonCall.pyconvert(Vector, DUSTMAP(icrss))

    A0=3.1*ebv

    Ag, Ar, Ai = let
		# from abbot et al. 2018 section 4.1 (DES DR 1)
		Rg=3.186
		Rr=2.140
		Ri=1.569
		Rz=1.196
		RY=1.048

		return Rg*ebv, Rr*ebv, Ri * ebv
    end

    return Ag, Ar, Ai
end

# ╔═╡ f6a734ce-52f3-43c4-83e1-450d5682737c
let
	N = 400
	xi = LinRange(-30, 30, N)
	eta = LinRange(-15, 15, N)
	radec = LilGuys.from_tangent.(xi, eta', ra0, dec0)
	ra, dec = first.(radec), last.(radec)

	Ag = get_extinction(ra, dec)[1]

	h = Utils.DensityMap(xi, eta, reshape(Ag, N, N))
	fig = plot_density_map(h, colorrange=(0, 0.2), colorlabel="extinction A(g) / mag")
	
	ax = fig.content[1]
	xlims!(ax, -30, 30)
	ylims!(ax, -15, 15)
	ax.xreversed[] = true
	@savefig "delve_sky_extinction"

	fig
end


# ╔═╡ Cell order:
# ╟─12f1c226-96d0-4a53-90f2-48575e6f2031
# ╠═4c482a6f-9cd3-4704-b8ce-b23e0f1a293f
# ╠═015eae5d-515c-4fa4-9a44-fc478692cd44
# ╠═34c475e5-1eb9-482a-a29b-182caad50313
# ╠═e8c0e80d-336e-4f23-b826-278d90d732d1
# ╠═89f8f6de-4569-4b96-9f3c-15841e98b49f
# ╠═e3cb612c-7c1f-4688-8aa0-3cc4de19ec9b
# ╠═c62a3752-30d6-425e-a8cd-13347bbf1983
# ╠═e560b3a4-249d-11f1-a7d8-918587896934
# ╠═34faf116-2182-49c7-a239-ad622bca9fff
# ╠═834e4d2c-2f3d-4d8f-aa9b-df33e7bac88a
# ╟─9117441e-189b-4a62-be6e-373f9aab47f9
# ╠═f63389bf-77fe-4495-9be5-b4f86f84dc57
# ╠═6ed9796f-b522-4e62-82b5-62f0297c1e35
# ╠═90a3ba08-28eb-4529-bfb7-c6d01b3dd979
# ╠═cc053f1a-0151-4a18-91b2-8e403cb9d148
# ╠═ed8b8c35-7afb-457d-a5c6-d9a16a497937
# ╠═72c9db08-0c9e-4188-a300-8f6034029c66
# ╠═8c90c029-aedc-4745-84ed-911efe78b8d5
# ╠═d28e2b85-79cd-4473-a735-6e46c77ec1eb
# ╠═11d6dc5e-b762-4f99-9365-710d0015e580
# ╠═4cb2d976-e4a2-49fc-b026-e0465a7807a9
# ╠═341d33bf-fc9c-4264-8513-05d7fa4ee45b
# ╠═7a9a905a-8b3c-490c-ab9a-c8b3c581d1a7
# ╠═7d1c5c26-0a44-42a6-b15b-c708dcd3a505
# ╠═0886ca9e-b31e-465a-aab9-fc46068ae91b
# ╟─3dc66a1c-c555-4a56-896a-214529e2e50d
# ╠═021bc8cb-0449-4cae-898a-b7258bf7d6ef
# ╠═c0459b64-2393-45dd-aac0-9d193866134a
# ╠═1d94e532-d99e-47e1-ab62-8b3c5692f4ee
# ╠═0b1aab30-6042-4d59-bfef-e1ed7b17082e
# ╠═6d13a07c-c01b-4083-af89-7c67f80c0959
# ╟─642505d1-ef26-4a68-ba4a-2a39c3c06d6b
# ╠═1bf9bdb4-418e-4333-936b-0b8ec18a735c
# ╠═c8484d13-4755-452e-8891-9419ff205b14
# ╠═d2a9b1a7-32b9-4fa0-9f7e-2838d2ef0f5c
# ╠═8f780938-3a40-4239-ab8f-a1f233d7549c
# ╠═c46a6097-5b3d-4a99-8af3-8cbafa04df87
# ╠═2ec57ffe-8bd0-4f57-9105-18e057841bfb
# ╟─198a4964-15bb-475c-a178-935746e72e7a
# ╠═89f9f774-b1af-444c-bbba-059cdfe278e5
# ╠═bb2ec2cc-4e82-42c6-a0a4-f2abedfaf2ce
# ╠═a5ebd5f1-8578-4d8f-abdf-c3ef62caca27
# ╠═38a75e1f-bc21-4bdd-94a1-210fcab8b97f
# ╠═d9c6b511-00fb-4cbc-aba3-5c1069ff282b
# ╠═57959ac4-cff1-439f-9e4c-9a275b683193
# ╠═352d450a-d2de-4f17-83e8-4642c68bd332
# ╠═07fcfb40-8bb9-4e52-8579-7883c43ec23a
# ╠═f6a734ce-52f3-43c4-83e1-450d5682737c
