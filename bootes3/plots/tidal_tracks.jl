### A Pluto.jl notebook ###
# v1.0.1

using Markdown
using InteractiveUtils

# ╔═╡ 3a02cce0-3430-11f1-abe3-ef9766dea525
begin
	import Pkg; Pkg.activate()

	using LilGuys
	using Arya, CairoMakie

	FIGDIR = "./figures"
	using PyFITS
end

# ╔═╡ 84d23982-3393-4319-95b8-ded7e66be1c8
using OrderedCollections

# ╔═╡ f912dcd3-51fe-456f-8189-b960dda0cdc8
import TOML

# ╔═╡ 84e4e3a4-63c0-4567-869a-8aa889913a6f
CairoMakie.activate!(type=:png)

# ╔═╡ c89b6ba7-4701-477b-a8c9-58b2f790b861
model_key = TOML.parsefile("model_key.toml")

# ╔═╡ 5c28d5bd-4436-444a-8c03-aac5837306ef
labels = Dict(
	"two_peri" => "two peri",
	"fiducial" => "fiducial",
	"peri_7" => "7kpc peri",
	"peri_18" => "18kpc peri",
	"lowmass" => "26kpc peri",
)

# ╔═╡ b16da089-2324-4dac-8121-353013fb9227
md"""
# Data loading
"""

# ╔═╡ 4f5c53c0-3552-4ab3-8bc9-86042b738622
model_dir = joinpath(ENV["DWARFS_ROOT"], "analysis", "bootes3")

# ╔═╡ a2daf333-f3ab-45bf-9160-a37d27bcf0b7
function get_time_f(name)
	props = TOML.parsefile(joinpath(model_dir, name, "orbital_properties.toml"))

	props["t_f_gyr"] / T2GYR
end


# ╔═╡ d8e2a511-8209-4a14-9692-0cd90d714d76
function read_scalars(name)
	df= read_fits(joinpath(model_dir, name, "profiles_scalars.fits"))
	df.time .-= get_time_f(name)
	df
end

# ╔═╡ 01bc8cb5-da44-468e-9dd8-2d9e7a242f8d
function read_stars(name, starsname)
	df = read_fits(joinpath(model_dir, name, "stars", starsname, "stellar_profiles_3d_scalars.fits"))

	df.time .-= get_time_f(name)
	df

end

# ╔═╡ 7af7cf5a-d149-4fe0-9566-d23b293af3ec
scalars = OrderedDict(
	label => read_scalars(model_key[key][2]) for (key, label) in labels
)

# ╔═╡ 026ba68d-8282-4b50-b485-b85f6a2a65a1
stars_scalars = OrderedDict(
	label => read_stars(model_key[key][2], model_key[key][3]) for (key, label) in labels
)

# ╔═╡ 43b5f031-08ac-45ae-a00b-5cdb375f979e
scalars_cored = OrderedDict(
	"NFW" => read_scalars("1e6_v30_r3.0/5_peri_18kpc"),
	"0.1 core" => read_scalars("1e5_v30_r3.0_c0.1/5_peri_18kpc"),
	"0.1 core-compact" => read_scalars("1e5_v30_r2.2_c0.1/5_peri_18kpc"),
	"1.0 core" => read_scalars("1e5_v30_r2.2_c1/5_peri_18kpc"),
)

# ╔═╡ 62b21b67-f511-473b-bae8-9cdf3c77e03a
md"""
# Plot
"""

# ╔═╡ 9fa525c0-5257-4fc5-9eb0-fba010c86868
obs_props = TOML.parsefile(joinpath(ENV["DWARFS_ROOT"], "observations/bootes3/observed_properties.toml"))

# ╔═╡ a64db7e8-3198-47e4-aa80-aa8cc19fd2bb
σv = obs_props["sigma_v"]

# ╔═╡ 57eac3a3-acaf-4981-abcd-c3d29aa99dbf
σv_range = σv .+ (-obs_props["sigma_v_em"], obs_props["sigma_v_ep"])

# ╔═╡ 76789b1e-022a-425c-ab8f-0e42f0e422f2
function plot_rmax_vmax(scalars)
	fig = Figure(size=(6, 3) .* 72)
	
	ax = Axis(fig[1,1],
			 xlabel = L"r_\text{max}\ / \ r_\text{max, 0}", 
			 ylabel = L"\text{v}_\text{max}\ / \ \text{v}_\text{max, 0}",
			 xscale=log10,
			 yscale=log10)

	for (label,df) in scalars
		filt = df.time .< 0
		lines!(df.r_circ_max[filt] ./ df.r_circ_max[1], df.v_circ_max[filt] / df.v_circ_max[1], label=label)
	end

	x, y = LilGuys.EN21_tidal_track(1, 1, x_min=0.2)
	lines!(x, y, color=:black)
	

	ax = Axis(fig[1,2],
			 xlabel = "time / Gyr", 
			 ylabel = L"\text{v}_\text{max}\ /\ \text{km}\,\text{s}^{-1}",
			 )

	for (label,df) in scalars
		lines!(df.time * T2GYR, df.v_circ_max*V2KMS, label=label, alpha=1)
	end

	axislegend(position=:lb)
	fig

end

# ╔═╡ c98463d0-b895-473f-95c6-64e237334801
plot_rmax_vmax(scalars)

# ╔═╡ ed0ebba7-5ec8-43ad-a259-419342ac00e8
@savefig "cored_tracks" plot_rmax_vmax(scalars_cored)

# ╔═╡ 114adeeb-d81d-45d9-8186-3693cb8fdeab
function plot_stellar_tracks(dm_tracks, stars_tracks; xlims=(nothing, nothing))
	fig = Figure(size=(3.3, 6) .* 72)


	ax = Axis(fig[1,1], xlabel = "time / Gyr", ylabel = L"M_\text{DM}", 
			 limits=(nothing, nothing, 0.01, 1.1), yscale=log10, yticks=[0.01, 0.1, 1.0])

	for (label, track) in dm_tracks
		lines!(track.time * T2GYR, track.bound_mass ./ track.bound_mass[1], label=label)
	end
	vlines!(0, linestyle=:dash, color=:black)
	xlims!(xlims...)

	hidexdecorations!(ticks=false, minorticks=false)

	
	ax = Axis(fig[2,1], xlabel = "time / Gyr", ylabel = L"M_\star", limits=(nothing, nothing, 0, 1.1))

	for (label, track) in stars_tracks
		lines!(track.time * T2GYR, track.bound_mass, label=label)
	end
	vlines!(0, linestyle=:dash, color=:black)
	axislegend(position=:lb, backgroundcolor=(:white, 0.8))
	xlims!(xlims...)
	hidexdecorations!(ticks=false, minorticks=false)


	ax = Axis(fig[3,1], xlabel = "time / Gyr", ylabel = L"$\sigma_\text{v}$ / km\,s$^{-1}$")

	for (label, track) in stars_tracks
		lines!(track.time * T2GYR, track.sigma_v * V2KMS)
	end
	vlines!(0, linestyle=:dash, color=:black)
	hlines!(σv, color=:black)
	hspan!(σv_range..., alpha=0.1, color=:black)
	xlims!(xlims...)


	inset_limits = (-0.3, 0.1, σv_range...)
	
	border_rect = Rect2(inset_limits[1], inset_limits[3], inset_limits[2]-inset_limits[1], inset_limits[4] - inset_limits[3])
	lines!(border_rect, color=:black, linewidth=1)
	
	ax_inset = Axis(fig[3, 1],
    width=Relative(0.25),
    height=Relative(0.25),
    halign=0.5,
    valign=0.95,	limits=inset_limits,
				   xminorticksvisible=false,
				   yminorticksvisible=false, 
				   xticklabelsize=8, 
				   yticklabelsize=8, 
				   xticks = [-0.2, 0],
				   yticks = [8, 12])

	for (label, track) in stars_scalars
		lines!(track.time * T2GYR, track.sigma_v * V2KMS)
	end
	vlines!(0, linestyle=:dash, color=:black)
	hlines!(σv, color=:black)
	hspan!(σv_range..., alpha=0.1, color=:black)

	fig
end

# ╔═╡ a9ea2a65-ffec-492a-b8c4-a07960708b52
@savefig "boundmass_sigma_v" plot_stellar_tracks(scalars, stars_scalars)

# ╔═╡ Cell order:
# ╠═3a02cce0-3430-11f1-abe3-ef9766dea525
# ╠═f912dcd3-51fe-456f-8189-b960dda0cdc8
# ╠═84d23982-3393-4319-95b8-ded7e66be1c8
# ╠═84e4e3a4-63c0-4567-869a-8aa889913a6f
# ╠═c89b6ba7-4701-477b-a8c9-58b2f790b861
# ╠═5c28d5bd-4436-444a-8c03-aac5837306ef
# ╟─b16da089-2324-4dac-8121-353013fb9227
# ╠═4f5c53c0-3552-4ab3-8bc9-86042b738622
# ╠═a2daf333-f3ab-45bf-9160-a37d27bcf0b7
# ╠═d8e2a511-8209-4a14-9692-0cd90d714d76
# ╠═01bc8cb5-da44-468e-9dd8-2d9e7a242f8d
# ╠═7af7cf5a-d149-4fe0-9566-d23b293af3ec
# ╠═026ba68d-8282-4b50-b485-b85f6a2a65a1
# ╠═43b5f031-08ac-45ae-a00b-5cdb375f979e
# ╠═62b21b67-f511-473b-bae8-9cdf3c77e03a
# ╠═a64db7e8-3198-47e4-aa80-aa8cc19fd2bb
# ╠═9fa525c0-5257-4fc5-9eb0-fba010c86868
# ╠═57eac3a3-acaf-4981-abcd-c3d29aa99dbf
# ╠═76789b1e-022a-425c-ab8f-0e42f0e422f2
# ╠═c98463d0-b895-473f-95c6-64e237334801
# ╠═ed0ebba7-5ec8-43ad-a259-419342ac00e8
# ╠═114adeeb-d81d-45d9-8186-3693cb8fdeab
# ╠═a9ea2a65-ffec-492a-b8c4-a07960708b52
