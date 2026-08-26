### A Pluto.jl notebook ###
# v1.0.1

using Markdown
using InteractiveUtils

# ╔═╡ bd5863e6-3db7-11f1-9b03-57d4b01f128c
begin
	import Pkg; Pkg.activate()


	using LilGuys; FIGDIR="./figures"
	using Arya, CairoMakie
	
	using PyFITS	
	import TOML
	using DensityEstimators
	using OrderedCollections
end

# ╔═╡ f868f5a0-91fa-49f2-9a71-033f2718cc4d
CairoMakie.activate!(type=:png)

# ╔═╡ 01773bed-8bc5-444f-bf89-507d80f6a8c9
model_key = TOML.parsefile("model_key.toml")

# ╔═╡ 141ce5fd-f3c3-4edb-bf23-379d616b4501
labels = Dict(
	"two_peri" => "two peri",
	"fiducial" => "fiducial",
	"peri_7" => "7kpc peri",
	"peri_18" => "18kpc peri",
	"lowmass" => "26kpc peri",
)

# ╔═╡ e1305938-5d93-4776-85e2-a33ddde7a787
md"""
# Data Loading
"""

# ╔═╡ 644a764d-2bc8-4ba4-8177-0cb1c13a4031
function get_centre(df)
	@assert df.index[1] == 0

	row = df[1, :]
	icrs_cen = ICRS(ra=row.ra, dec=row.dec, distance=row.distance, 
				   pmra = row.pmra, pmdec=row.pmdec, radial_velocity=row.radial_velocity)

	return icrs_cen
end

# ╔═╡ fb64ec43-4408-4963-830a-1ce056819801
function add_orbit_coords!(df, icrs_cen)
	gsr_cen = LilGuys.transform(GSR, icrs_cen)
	xi_p, eta_p = LilGuys.to_orbit_coords(df.ra, df.dec, gsr_cen.ra, gsr_cen.dec,
										 atand(gsr_cen.pmra, gsr_cen.pmdec))

	df[!, :xi_p] = xi_p
	df[!, :eta_p] = eta_p
	return df
end

# ╔═╡ b2ee468f-e3e1-4973-a2ae-82829f39cb09
function load_final_stars(modelname, starsname)
	df = read_fits(joinpath(ENV["DWARFS_ROOT"], "analysis", "bootes3", modelname, "stars", starsname, "final.fits"))
	
	icrs_cen = get_centre(df)
	add_orbit_coords!(df, icrs_cen)
	
	df
end

# ╔═╡ 637e80fd-57e1-45b3-beae-0e0e8c13f495
md"""
# Data loading
"""

# ╔═╡ a3641424-a6d3-485a-a61b-52dad7693130
modelnames = Dict(
	name => model_key[name] for name in keys(labels)
)

# ╔═╡ 44e7711f-65b3-4cc5-9f66-98bb5e4bbb8c
allstars = Dict(
	label => load_final_stars(model[2], model[3]) for (label, model) in modelnames
)

# ╔═╡ a6a87544-5fdc-4118-8948-2ce0baa7724b
md"""
# Plots
"""

# ╔═╡ 561a59d8-fd5d-4d05-b7c3-55e7267b1811
Ltot = 1e4

# ╔═╡ 01a9451b-c901-40ff-b25d-965b919138ef
function plot_stars_hist!(stars; 
		limits=20 .* (-1, 1, -1, 1), 
		bins=200, 
		colorrange=5, 
		colormap = :greys,
		kwargs...
	)
	
	w_scale = Ltot / sum(stars.weights)
	Σ = w_scale * stars.weights ./ (stars.distance) .^ 2

	h = Arya.histogram2d(stars.xi, stars.eta, bins,  weights=Σ,  normalization=:density, limits=limits)

	y = log10.(h.values)


	if colorrange isa Real
		colorrange = (maximum(y) - colorrange, maximum(y))
	end

	if isnothing(colorrange)
		colorrange = extrema(y)
	end
	if isnothing(colorrange[1])
		colorrange = (minimum(y), colorrange[2])
	end
	if isnothing(colorrange[2])
		colorrange = (colorrange[1]*maximum(y), maximum(y))
	end

	@info colorrange
	
	p = heatmap!(midpoints(h.xbins), midpoints(h.ybins), y; colorrange=colorrange, colormap=colormap, kwargs...)

	limits!(limits...)
	p
end

# ╔═╡ ee7829e9-a05a-4632-a712-49da69eaa57f
R_h = TOML.parsefile(joinpath(ENV["DWARFS_ROOT"], "observations/bootes3/observed_properties.toml"))["R_h"]

# ╔═╡ f0dd8813-c4ad-4e66-8c74-0a5c453d580a
function model_label!(text; show_R_h_label=false)
	text!(0, 1, text=text, offset=(5, -5), align=(:left, :top), fontsize=10, space=:relative, color=COLORS[8])
	
	arc!((0, 0), 4*R_h/60, 0, 2π, color=:black, linewidth=2*theme(:linewidth)[])
	arc!((0, 0), 4*R_h/60, 0, 2π, color=COLORS[3])
	if show_R_h_label
		text!(0, 4R_h/60, text=L"4\,R_h", color=COLORS[3], align=(:center, :bottom))
	end
	
end

# ╔═╡ e150322a-8445-463e-838a-c6f1ca38a4e0
function tangent_axis(gs)
	return Axis(gs, ylabel = L"\eta\ /\ \text{deg}", 
				xlabel = L"\xi\ /\ \text{deg}", 
				xreversed=true)
end

# ╔═╡ 4c5c4e4d-5f77-4cec-87be-557e3d9bd84c
function load_orbit(model)
	galaxyname, modelname, starsname = model
	orbit = LilGuys.Orbit(joinpath(ENV["DWARFS_ROOT"], "analysis", galaxyname, modelname, "centres.hdf5"))
end

# ╔═╡ b02d2cb5-b14c-4094-84d5-9d9ff8d3856d
function get_idx_f(model)
	galaxyname, modelname, starsname = model
	TOML.parsefile(joinpath(ENV["DWARFS_ROOT"], "analysis", galaxyname, modelname, "orbital_properties.toml"))["idx_f"]
end

# ╔═╡ 7c7837de-ddb2-4fc1-beaf-22aaba74d0fe
function plot_orbit(model)
	orbit = load_orbit(model)

	snap = LilGuys.Snapshot(orbit.positions, orbit.velocities, 0)
	idx_f = get_idx_f(model)
	df = LilGuys.to_gaia(snap)
	α = df.ra
	δ = df.dec

	α0 = α[idx_f]
	δ0 = δ[idx_f]
	ξ, η = LilGuys.to_tangent(α, δ, α0, δ0)

	idx_min = idx_f - 10
	idx_max = min(idx_f + 8, length(ξ))

	lines!(ξ[idx_min:idx_max], η[idx_min:idx_max])
end

# ╔═╡ 7b7bda96-6888-4441-8c8f-be2fddbc6366
function plot_pm(modelname)
	cen = get_centre(allstars[modelname])

	cen_gsr = LilGuys.transform(GSR, cen)
	# lines!([0, 0, 1] .* cen_gsr.pmra*20, [0, 0, 1] .* cen_gsr.pmdec*20, color=COLORS[2])

	x = [cen_gsr.pmra, cen_gsr.pmdec]

	x_hat = x / radii(x)

	x0 = 4*R_h/60*x_hat

	x1 = 10x
	arrows2d!(x0[1:1], x0[2:2], x1[1:1], x1[2:2], color=COLORS[3], shaftwidth=2*theme(:linewidth)[], tipwidth=6, tiplength=6 *sqrt(3)/2)
end

# ╔═╡ 9678b1c8-43cd-4db2-8999-5aacf153718c
4R_h/60

# ╔═╡ 23e5c134-10cf-48f3-ad27-0bd66fcfae54
let
	fig = Figure(size=(6, 5) .* 72)

	
	ax_lt = tangent_axis(fig[1,1])
	p = plot_stars_hist!(allstars["fiducial"])
	model_label!("fiducial (7x12kpc)", show_R_h_label=true)
	ax_lt.yticks[] = -10:10:20
	plot_pm("fiducial")

	
	ax_rt = tangent_axis(fig[1,2])
	plot_stars_hist!(allstars["peri_7"])
	model_label!("8x7kpc peri")
	plot_pm("peri_7")

	
	ax_lb = tangent_axis(fig[2,1])
	plot_stars_hist!(allstars["two_peri"])
	model_label!("2x7kpc peri")
	ax_lb.xticks=-20:10:20
	plot_pm("two_peri")


	ax_rb = tangent_axis(fig[2,2])
	plot_stars_hist!(allstars["lowmass"])
	model_label!("3x26kpc peri")
	ax_rb.xticks=-20:10:10
	plot_pm("lowmass")


	rowsize!(fig.layout, 1, Aspect(1, 1))
	rowsize!(fig.layout, 2, Aspect(1, 1))


	Colorbar(fig[1:2, 3], p, label=L"\log\, \Sigma_\star\ / \ \text{deg}^{-2}")
	
	hidexdecorations!(ax_lt)
	hidexdecorations!(ax_rt)
	hideydecorations!(ax_rt)
	hideydecorations!(ax_rb)

	for ax in [ax_lt, ax_rt, ax_rb, ax_lb]
		ax.xreversed[] = true
	end
	
	rowgap!(fig.layout, 5)
	colgap!(fig.layout, 5)

	resize_to_layout!()

	@savefig "final_stellar_streams"

	fig
end

# ╔═╡ 9c31d05f-8c6e-4d5a-864e-83b640d13a5b
md"""
# Density Profiles...
"""

# ╔═╡ d6f9e7a3-3de8-4fbf-a86f-b28c56ddcdac
Σ0 = 10^1.5

# ╔═╡ 04bcf1c6-5192-41d8-b45d-c8eb265b4251
bins = [-20:-2; -1:0.03:1; 2:20]

# ╔═╡ 85f528f3-f79c-4c51-98f3-c90f55393be3
function along_axis_density_profile(stars, bins =bins, eta_max=1)
	w_scale = 1
	filt = abs.(stars.eta_p) .< eta_max
	_, h, _ = LilGuys.histogram(stars.xi_p[filt], bins, weights=w_scale * stars.weights[filt] ./ stars.distance[filt] .^ 2, errors=:weighted)

	A = diff(bins) .* 2*eta_max 
	Σ = h ./ A

	# peak normalize
	Σ .*= Σ0 / maximum(Σ)
	return bins, Σ
end

# ╔═╡ ca8d7cdf-7411-4a1f-b57f-6a4eef6bb524
obs_props = TOML.parsefile(joinpath(ENV["DWARFS_ROOT"], "observations/bootes3/observed_properties.toml"))

# ╔═╡ 992d3a92-cc6b-4a40-9425-4563f69d5e15
j24 = let
	df = read_fits(joinpath(ENV["DWARFS_ROOT"], "observations/bootes3/samples/jax_LLR_1_sample.fits"))

	gsr_cen = LilGuys.transform(GSR, ICRS(obs_props))
	xi_p, eta_p = LilGuys.to_orbit_coords(df.ra, df.dec, gsr_cen.ra, gsr_cen.dec,
										 atand(gsr_cen.pmra, gsr_cen.pmdec))

	df[!, :xi_p] = xi_p
	df[!, :eta_p] = eta_p
	df[!, :weights] .= 1
	df
end

# ╔═╡ 0cfc6b03-6d59-4d99-a7ac-2f46926c5d9d
function along_axis_density_profile_unweighted(stars; bins = -20:0.3:20, eta_max=1)
	
	filt = abs.(stars.eta_p) .< eta_max
	_, h, e = LilGuys.histogram(stars.xi_p[filt], bins)

	A = diff(bins) .* 2*eta_max 
	return bins, h ./ A, e ./ A
end

# ╔═╡ 9992ead9-f4ce-4918-a069-d86cb652ed9a
function plot_j24_profile!()
	bins, Σ, Σ_e = along_axis_density_profile_unweighted(
		j24, bins=[-5:1:-1; -0.5:0.25:0.5; 1:1:5])

	Σ = LilGuys.Measurement.(Σ, Σ_e)
	log_Σ = log10.(Σ )
	errorscatter!(midpoints(bins), middle.(log_Σ), yerror=error_interval.(log_Σ), color=:black, markersize=3)

end

# ╔═╡ 72213f55-c60f-4213-89e8-645f21c7ff89
let
	fig = Figure()
	ax = Axis(
		fig[1,1], 
		xlabel = L"$\xi'$ / deg", 
		ylabel = L"$\log \Sigma_\star\ /\ \textrm{deg}^2$"
	)


	for label in ["peri_7", "fiducial", "two_peri", "peri_18",  "lowmass"]
		stars = allstars[label]
	
		bins, Σ = along_axis_density_profile(stars)
	
		lines!(midpoints(bins), log10.(Σ), label=labels[label])
	end

	plot_j24_profile!()

	axislegend(position=:lt)
	ylims!(-4, 2)


	resize_to_layout!()

	@savefig "along_stream_density"
	fig
end

# ╔═╡ Cell order:
# ╠═bd5863e6-3db7-11f1-9b03-57d4b01f128c
# ╠═f868f5a0-91fa-49f2-9a71-033f2718cc4d
# ╠═01773bed-8bc5-444f-bf89-507d80f6a8c9
# ╠═141ce5fd-f3c3-4edb-bf23-379d616b4501
# ╟─e1305938-5d93-4776-85e2-a33ddde7a787
# ╠═644a764d-2bc8-4ba4-8177-0cb1c13a4031
# ╠═b2ee468f-e3e1-4973-a2ae-82829f39cb09
# ╠═fb64ec43-4408-4963-830a-1ce056819801
# ╟─637e80fd-57e1-45b3-beae-0e0e8c13f495
# ╠═a3641424-a6d3-485a-a61b-52dad7693130
# ╠═44e7711f-65b3-4cc5-9f66-98bb5e4bbb8c
# ╟─a6a87544-5fdc-4118-8948-2ce0baa7724b
# ╠═561a59d8-fd5d-4d05-b7c3-55e7267b1811
# ╠═01a9451b-c901-40ff-b25d-965b919138ef
# ╠═ee7829e9-a05a-4632-a712-49da69eaa57f
# ╠═f0dd8813-c4ad-4e66-8c74-0a5c453d580a
# ╠═e150322a-8445-463e-838a-c6f1ca38a4e0
# ╠═4c5c4e4d-5f77-4cec-87be-557e3d9bd84c
# ╠═b02d2cb5-b14c-4094-84d5-9d9ff8d3856d
# ╠═7c7837de-ddb2-4fc1-beaf-22aaba74d0fe
# ╠═7b7bda96-6888-4441-8c8f-be2fddbc6366
# ╠═9678b1c8-43cd-4db2-8999-5aacf153718c
# ╠═23e5c134-10cf-48f3-ad27-0bd66fcfae54
# ╟─9c31d05f-8c6e-4d5a-864e-83b640d13a5b
# ╠═d6f9e7a3-3de8-4fbf-a86f-b28c56ddcdac
# ╠═04bcf1c6-5192-41d8-b45d-c8eb265b4251
# ╠═85f528f3-f79c-4c51-98f3-c90f55393be3
# ╠═ca8d7cdf-7411-4a1f-b57f-6a4eef6bb524
# ╠═992d3a92-cc6b-4a40-9425-4563f69d5e15
# ╠═0cfc6b03-6d59-4d99-a7ac-2f46926c5d9d
# ╠═9992ead9-f4ce-4918-a069-d86cb652ed9a
# ╠═72213f55-c60f-4213-89e8-645f21c7ff89
