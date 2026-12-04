### A Pluto.jl notebook ###
# v1.0.4

using Markdown
using InteractiveUtils

# ╔═╡ 0125bdd2-f9db-11ef-3d22-63d25909a69a
begin
	using Pkg; Pkg.activate()

	FIGDIR = "figures"

	using LilGuys
	using CairoMakie
	using Arya

end

# ╔═╡ e08319d3-44a0-48a2-8e6e-438cc6a214b3
using PyFITS

# ╔═╡ eff393bb-fbbf-4a1d-a37a-652a54ccf80b
using OrderedCollections

# ╔═╡ f5c22abc-2634-4774-8516-fbd07aa690aa
include("./paper_style.jl")

# ╔═╡ 6b330c1f-f839-4d24-917a-8d74922c07a5
import TOML

# ╔═╡ 5eaf3b50-886e-47ac-9a7c-80d693bc3c17
CairoMakie.activate!(type=:png)

# ╔═╡ e982248d-ce96-4055-87d0-e2c186b0d60b
md"""
# Setup
"""

# ╔═╡ e4d4b00a-b287-45a2-a8ff-7c196810849a
function read_orbits(modeldir)
	structs = LilGuys.read_ordered_structs(joinpath(modeldir, "orbits.hdf5"), LilGuys.Orbit)

	filt = 1:min(Nmax, length(structs))
	
	last.(structs)[filt]
end

# ╔═╡ 109c6783-929d-4780-93a5-da094e114408
function read_orbit_props(galaxyname, modelname)
	modeldir = joinpath(ENV["DWARFS_ROOT"], "orbits", galaxyname, modelname)
	return read_fits(joinpath(modeldir, "orbital_properties.fits"))
end

# ╔═╡ 13aaeb05-b895-4692-b2c9-9b1ecad46c66
modelnames = TOML.parsefile("model_key.toml")

# ╔═╡ 3c032178-8d48-4f9c-bcec-9bf704718ea9
orbits = read_orbit_props(modelnames["mw_orbits"]...)

# ╔═╡ 11c20d6a-041f-4e96-b365-9f8b853be5a0
example_orbits = OrderedDict(
	peri => TOML.parsefile(joinpath(ENV["DWARFS_ROOT"], "orbits/bootes3/EP2020_special_cases/orbit_$(peri).toml"))
	for peri in ["peri_1.5", "peri_4", "mean", "peri_12", "peri_18", "peri_26"]
)

# ╔═╡ 7926b9ff-b545-46db-8ceb-178f220c63af
Ltot = radii(hcat(orbits.Lx_f, orbits.Ly_f, orbits.Lz_f)')

# ╔═╡ 39b07483-17f1-4434-9ba2-0fc24fb03d9c
LilGuys.quantile(orbits.pericentre, [0.001, 0.01, 0.16, 0.5, 0.84, 0.99, 0.999])

# ╔═╡ 3ae87246-5fde-440a-813d-00c58fd3d5e1
let
	
	fig = Figure()
	
	# dist/pericentre axis
	ax = Axis(
		fig[1,1],
		xlabel = "Helio distance / kpc",
		ylabel = "pericentre / kpc",
		limits=(40, 58, 0, 20)
	)

	scatter!(orbits.distance, orbits.pericentre, markersize=1, alpha=0.1, color=COLORS[3])


	fig
end

# ╔═╡ 1b652c7a-ffa2-4ebf-b543-0899e6d00f0a
let
	
	fig = Figure()
	
	# dist/pericentre axis
	ax = Axis(
		fig[1,1],
	)

	scatter!(orbits.pmra, orbits.pericentre, markersize=1, alpha=0.1, color=COLORS[3])

	ax = Axis(
		fig[1,2],
	)

	scatter!(orbits.pmdec, orbits.pericentre, markersize=1, alpha=0.1, color=COLORS[3])


ax = Axis(
		fig[2,1],
	)

	scatter!(orbits.radial_velocity, orbits.pericentre, markersize=1, alpha=0.1, color=COLORS[3])



	ax = Axis(
		fig[2,2],
	)

	scatter!(orbits.distance, orbits.pericentre, markersize=1, alpha=0.1, color=COLORS[3])
	fig
end

# ╔═╡ fc906c9a-8965-4758-b447-04ad7715f289
let
	fig = Figure()

	gs1 = GridLayout(fig[1, 1])
	gs2 = GridLayout(fig[1, 2])

	
	# dist/pericentre axis
	ax = Axis(
		gs1[1,1],
		xlabel = "Helio distance / kpc",
		ylabel = "pericentre / kpc",
		limits=(34, 64, 0, 34)
	)

	scatter!(orbits.distance, orbits.pericentre, markersize=1, alpha=0.03, color=COLORS[3])

	for (i, (label, df)) in enumerate(example_orbits)
		scatter!(df["distance"], df["pericentre"], color=i, colorrange=(1, length(example_orbits)), marker=:circle, strokewidth=0)
	end

	hidexdecorations!(ticks=false, minorticks=false)


	# dist/ang moment axis



	ax_L = Axis(
		gs1[2,1],
		xlabel = "helio distance / kpc",
		ylabel = L"$L\ /\ 10^3\,\textrm{km s}^{-1}$",
		limits=(34, 64, 0, nothing)
	)
	L_scale = 1e3

	scatter!(orbits.distance, Ltot*V2KMS / L_scale, markersize=1, alpha=0.03, color=COLORS[3])

	for (i, (label, df)) in enumerate(example_orbits)
		L = radii([df["Lx_f"], df["Ly_f"], df["Lz_f"]])
		scatter!(df["distance"], L*V2KMS / L_scale, color=i, colorrange=(1, length(example_orbits)), marker=:circle, strokewidth=0)
	end



	ax_hist = Axis(
		gs2[1,1],
		xlabel = "pericentre / kpc",
		limits=(0, 34, 0, nothing),
		yticklabelsvisible=false,
	)

	stephist!(orbits.pericentre, bins=LinRange(0, 34, 60))
	for (i, (label, df)) in enumerate(example_orbits)
		scatter!(df["pericentre"], 500, color=i, colorrange=(1, length(example_orbits)), marker=:circle, strokewidth=0, label=label)
	end
	

	Legend(gs2[2, 1], ax_hist, tellwidth=false)

	@savefig "pericentre_hist_corr"
	fig

end

# ╔═╡ Cell order:
# ╠═0125bdd2-f9db-11ef-3d22-63d25909a69a
# ╠═6b330c1f-f839-4d24-917a-8d74922c07a5
# ╠═f5c22abc-2634-4774-8516-fbd07aa690aa
# ╠═e08319d3-44a0-48a2-8e6e-438cc6a214b3
# ╠═eff393bb-fbbf-4a1d-a37a-652a54ccf80b
# ╠═5eaf3b50-886e-47ac-9a7c-80d693bc3c17
# ╠═e982248d-ce96-4055-87d0-e2c186b0d60b
# ╠═e4d4b00a-b287-45a2-a8ff-7c196810849a
# ╠═109c6783-929d-4780-93a5-da094e114408
# ╠═13aaeb05-b895-4692-b2c9-9b1ecad46c66
# ╠═3c032178-8d48-4f9c-bcec-9bf704718ea9
# ╠═11c20d6a-041f-4e96-b365-9f8b853be5a0
# ╠═7926b9ff-b545-46db-8ceb-178f220c63af
# ╠═39b07483-17f1-4434-9ba2-0fc24fb03d9c
# ╠═3ae87246-5fde-440a-813d-00c58fd3d5e1
# ╠═1b652c7a-ffa2-4ebf-b543-0899e6d00f0a
# ╠═fc906c9a-8965-4758-b447-04ad7715f289
