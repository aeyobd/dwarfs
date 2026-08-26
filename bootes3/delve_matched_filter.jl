### A Pluto.jl notebook ###
# v1.0.1

using Markdown
using InteractiveUtils

# ╔═╡ 1656d4e4-6fe0-11f1-8ae3-c12843273574
begin
    import Pkg; Pkg.activate()

    using Arya
    using CairoMakie
    using LilGuys
end

# ╔═╡ 1edcde8e-619c-41e9-a4f0-b2bdd3da019a
using PyFITS

# ╔═╡ 498f8b15-a192-4858-82a3-f2898b785e09
using KernelDensity

# ╔═╡ 63137c81-a21c-47b6-9300-dee3434c88c1
md"""
# Delve matched filter
"""

# ╔═╡ 3c3ca20d-8004-48c1-aee8-8d153b917872
FIGDIR = "./figures"

# ╔═╡ 93eb0c9a-d367-45cc-ba05-5ae07827a4cd
CairoMakie.activate!(type=:png)

# ╔═╡ bda899f3-6f04-42b9-b977-e36062ace3dc
import StatsBase: median

# ╔═╡ 4a2c6097-7a0b-4933-ad9d-ecf86f3fbf45
import TOML

# ╔═╡ 2d919c24-0453-4c88-b878-b07483a7734f
obs_props = TOML.parsefile(joinpath(ENV["DWARFS_ROOT"], "observations/bootes3/observed_properties.toml"))

# ╔═╡ 2ee5319e-77a2-44fd-a7cd-1063103b2821
ra0, dec0 = obs_props["ra_original"], obs_props["dec_original"]

# ╔═╡ dd4a4dd8-67c3-408b-a1cd-bc0247c217ce
delve_stars = let
    df = read_fits(joinpath(ENV["DWARFS_ROOT"], "observations/bootes3/samples/delve_matched_filter_6deg.fits"))

    df[!, :xi], df[!, :eta] = 60 .* LilGuys.to_tangent(df.ra, df.dec, ra0, dec0)

    df

end

# ╔═╡ 40649618-65db-4de5-ab28-b0c3a0031d75
delve_mf_dict = TOML.parsefile(
    joinpath(joinpath(ENV["DWARFS_ROOT"], "observations/bootes3/samples/delve_matched_filter_map_6deg.toml"))
)

# ╔═╡ 93faad9f-d26b-4811-ac9e-9cf2ac56f852
md"""
# Plots
"""

# ╔═╡ 24786e5b-529f-4048-b680-57e63c04c990
hist(delve_stars.gmag[delve_stars.L_sat .> 0], bins=100)

# ╔═╡ 405fc35f-4341-42e5-82e1-bc39abab82c8
md"""
# Matched Filter Template
"""

# ╔═╡ 8dec4538-6e70-4469-abe9-d1b68b295518
module Utils
	include(joinpath(ENV["DWARFS_ROOT"], "observations/bootes3", "delve_utils.jl"))
end

# ╔═╡ 8d33efcd-4f8c-4fa7-803b-6704f07d987e
x_cmd = delve_mf_dict["x"]

# ╔═╡ 4200e9ab-62bd-4164-ade9-fea0d2d2c57a
y_cmd = delve_mf_dict["y"]

# ╔═╡ dd72aad4-a428-4888-b418-76680f3cb851
function cmd_axis(gs)
	return Axis(gs,
			   xlabel = L"$g - r$ [mag]",
			   ylabel = L"$g$ [mag]",
				yreversed = true,
				limits=(extrema(x_cmd), extrema(y_cmd))
			   )

end
	

# ╔═╡ 242416d4-0d8c-4b9b-b242-d16100776ec3
L_sat_cmd = reshape(delve_mf_dict["L_sat"], length(x_cmd), length(y_cmd))

# ╔═╡ eaa4cabc-bc1e-42e4-8761-6fae1c724d98
L_bkg_cmd = reshape(delve_mf_dict["L_bkg"], length(x_cmd), length(y_cmd))

# ╔═╡ 2b17e20a-c0fc-4992-868f-07cc47a3b1ef
sum(L_sat_cmd) * diff(x_cmd)[1] * diff(y_cmd)[1]

# ╔═╡ 365a8ed2-431d-4f74-be31-8e2015751211
maximum(L_sat_cmd)

# ╔═╡ 5f6022e5-dfd1-4d3f-be9f-feb4d370d893
let
	fig = Figure(size=(6, 3) .* 72)
	ax = cmd_axis(fig[1,1])
	ax.title = "Boo III model"

	heatmap!(x_cmd, y_cmd, L_sat_cmd, colorrange=(0, 1.5))
	
	ax = cmd_axis(fig[1,2])
	ax.title = "Background"

	heatmap!(x_cmd, y_cmd, L_bkg_cmd, colorrange=(0, 1.5))
	hideydecorations!()


	ax = cmd_axis(fig[1,3])
	ax.title = L"L_\text{sat} / L_\text{bg}"

		
	heatmap!(x_cmd, y_cmd, L_sat_cmd ./ L_bkg_cmd, colorrange=(0, 10))
	hideydecorations!()


	@savefig "matched_filter_template"
	fig

end

# ╔═╡ 9209bc82-f2df-45b5-9931-960fabdd9459
let
	fig = Figure()
	ax = cmd_axis(fig[1,1])
	stars = delve_stars[.!ismissing.(delve_stars.LLR_nospace), :]
		
	p = scatter!(stars.gmag .- stars.rmag, stars.gmag, 
		color=10 .^ stars.LLR_nospace, 
		markersize=1, 	
		colorrange=(0, 10))

	Colorbar(fig[1,2], p, label="Lsat / Lbkg", minorticksvisible=false)

	fig

end
	

# ╔═╡ af8774cf-048f-4b3f-ba26-4a6a69627f99
md"""
# Matched filter density
"""

# ╔═╡ bc974c1b-2fa7-442e-8193-acf72ad1e7f3
function tangent_axis(gs)
    ax = Axis(
        gs,
        aspect=DataAspect(),
        xreversed=true,
    limits=(-6, 6, -6, 6),
    xlabel = L"$\xi$ / deg",
    ylabel = L"$\eta$ / deg")

end

# ╔═╡ bff74414-9c15-4b79-903e-042e5dce36cb
let
    fig = Figure()
    ax = tangent_axis(fig[1,1])

    LR = delve_stars.L_sat ./ delve_stars.L_bg
    filt = isfinite.(LR) .&& (LR .> 0)
    k = kde((delve_stars.xi[filt]/60, delve_stars.eta[filt]/60), weights=LR[filt],
            bandwidth=(0.15, 0.15),
            boundary=((-6, 6), (-6, 6))
           )

    colorrange = LilGuys.quantile(k.density, [0.01, 0.994])
    p = plot!(k, colormap=Reverse(:greys), colorrange=colorrange)

    @savefig "delve_sky_matched_filter"
    fig
end

# ╔═╡ a7484342-bb1a-48f6-8bb1-1c89d269c9ca
function plot_stream_nodes!()
    
    grillmair09_xi = [24.046071858346227, 20.027734800297978, 16.20445819723798, 12.44329837831643, 8.212939086585296, -0.0006876396768085158, 3.8821844020399965, -2.9607472351154662, -5.4944702309323254]

    grillmair09_eta = [7.178929471322114, 6.553063084452138, 5.066975055716812, 3.9928468036547162, 2.5230717387475003, 0.18710127057309833, 1.505234699895075, -1.5705631418921513, -3.5235236001868717]

    scatter!(grillmair09_xi, grillmair09_eta, color=COLORS[3], marker=:circle)
end

# ╔═╡ 421ecffc-d3d7-4670-b737-d3fbf458437a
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

# ╔═╡ dd659ea1-31dd-4851-9637-95255de3cd46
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

    return (x_centers, y_centers, mode_grid)
end

# ╔═╡ 2bffb753-47a5-4b7e-ad1b-10eec44184ea
let
    fig = Figure(size=(6, 3) .* 72)
    ax = tangent_axis(fig[1,1])
    ax.title[] = "matched filter"


    LR = delve_stars.L_sat ./ delve_stars.L_bg
    filt = isfinite.(LR) .&& (LR .> 0)
    k = kde((delve_stars.xi[filt]/60, delve_stars.eta[filt]/60), weights=LR[filt],
            bandwidth=(0.15, 0.15),
            boundary=((-6, 6), (-6, 6))
           )

    colorrange = LilGuys.quantile(k.density, [0.01, 0.994])
    p = plot!(k, colormap=Reverse(:greys), colorrange=colorrange)
    plot_stream_nodes!()



    ax_2 = tangent_axis(fig[1,2])
	scatter!(delve_stars.xi/60, delve_stars.eta/60, markersize=1, alpha=1, color=delve_stars.A_g, rasterize = true, colormap=:greys)
    hideydecorations!(ticks=false, minorticks=false, )
    plot_stream_nodes!()
    ax_2.title[] = "extinction"



    ax_3 = tangent_axis(fig[1,3])

    x, y, d = binned_stats(delve_stars.xi / 60, delve_stars.eta / 60, collect(zip(delve_stars.rmag, delve_stars.magerr_psf_r)), five_sigma_depth)

    heatmap!(x, y, d, colormap=Reverse(:greys))
    plot_stream_nodes!()

    hideydecorations!(ticks=false, minorticks=false, )
    ax_3.title[] = "5-sigma depth"



    @savefig "delve_sky_mf_vs_depth"
    
    fig
end

# ╔═╡ 5d19eed2-531e-4bf3-bb09-60e6d17db5ac
function plot_density_map(density_map; colorlabel="", kwargs...)
	fig = Figure(size=(5, 4) .* 72)
	x, y, density = density_map

	ax = tangent_axis(fig[1,1])

	p = heatmap!(x, y, density; kwargs...)
	plot_stream_nodes!()

	Colorbar(fig[1,2], p, label=colorlabel)
	fig
end

# ╔═╡ 292f7dff-d28e-45e7-b347-5ab3fed1ab5e


# ╔═╡ Cell order:
# ╟─63137c81-a21c-47b6-9300-dee3434c88c1
# ╠═1656d4e4-6fe0-11f1-8ae3-c12843273574
# ╠═3c3ca20d-8004-48c1-aee8-8d153b917872
# ╠═93eb0c9a-d367-45cc-ba05-5ae07827a4cd
# ╠═bda899f3-6f04-42b9-b977-e36062ace3dc
# ╠═1edcde8e-619c-41e9-a4f0-b2bdd3da019a
# ╠═4a2c6097-7a0b-4933-ad9d-ecf86f3fbf45
# ╠═2d919c24-0453-4c88-b878-b07483a7734f
# ╠═2ee5319e-77a2-44fd-a7cd-1063103b2821
# ╠═dd4a4dd8-67c3-408b-a1cd-bc0247c217ce
# ╠═40649618-65db-4de5-ab28-b0c3a0031d75
# ╟─93faad9f-d26b-4811-ac9e-9cf2ac56f852
# ╠═24786e5b-529f-4048-b680-57e63c04c990
# ╠═498f8b15-a192-4858-82a3-f2898b785e09
# ╟─405fc35f-4341-42e5-82e1-bc39abab82c8
# ╠═8dec4538-6e70-4469-abe9-d1b68b295518
# ╠═dd72aad4-a428-4888-b418-76680f3cb851
# ╠═8d33efcd-4f8c-4fa7-803b-6704f07d987e
# ╠═4200e9ab-62bd-4164-ade9-fea0d2d2c57a
# ╠═242416d4-0d8c-4b9b-b242-d16100776ec3
# ╠═eaa4cabc-bc1e-42e4-8761-6fae1c724d98
# ╠═2b17e20a-c0fc-4992-868f-07cc47a3b1ef
# ╠═365a8ed2-431d-4f74-be31-8e2015751211
# ╠═5f6022e5-dfd1-4d3f-be9f-feb4d370d893
# ╠═9209bc82-f2df-45b5-9931-960fabdd9459
# ╠═af8774cf-048f-4b3f-ba26-4a6a69627f99
# ╠═bc974c1b-2fa7-442e-8193-acf72ad1e7f3
# ╠═bff74414-9c15-4b79-903e-042e5dce36cb
# ╠═a7484342-bb1a-48f6-8bb1-1c89d269c9ca
# ╠═2bffb753-47a5-4b7e-ad1b-10eec44184ea
# ╠═421ecffc-d3d7-4670-b737-d3fbf458437a
# ╠═dd659ea1-31dd-4851-9637-95255de3cd46
# ╠═5d19eed2-531e-4bf3-bb09-60e6d17db5ac
# ╠═292f7dff-d28e-45e7-b347-5ab3fed1ab5e
