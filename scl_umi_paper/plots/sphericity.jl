### A Pluto.jl notebook ###
# v1.0.1

using Markdown
using InteractiveUtils

# ╔═╡ 217b3ca2-65a9-11f1-bd0e-b504553e8444
begin
	import Pkg; Pkg.activate()

	using LilGuys, Arya
	using CairoMakie
	
	import TOML
	using PyFITS
end

# ╔═╡ d494fcdd-30d8-4aae-a737-8db5fb321c7c
using OrderedCollections

# ╔═╡ 0efd64c3-bf38-4ee2-9d29-54cf3ec4a5d1
name = "umi_smallperi_plummer"

# ╔═╡ 0836cbbf-fdbe-4803-849c-9be4b1c5429e
md"""
# Sphericity
This notebook calculates the following properties of the final (stellar) distribution for each model. 
1. The ellipticity of the final stellar component
2. The bound mass of the stellar component
3. The on-sky velocity dispersion of the stellar component with and without bound particles
"""

# ╔═╡ 984b3040-691d-484f-ab0b-05cba13aec90
CairoMakie.activate!(type=:png)

# ╔═╡ 93d2e774-5e88-414b-84ed-1be4d8c9ebca
import StatsBase: median, weights

# ╔═╡ 899c9b60-aa63-44e1-b0d6-0f846fe50858
model_keys = TOML.parsefile("model_key.toml")

# ╔═╡ a273b4e4-2871-4f05-b939-c2a47e48ea64
module SphereUtils
	include("sphericity_utils.jl")
end

# ╔═╡ adce841e-9d3f-4d24-abde-9f544ff276f8
galaxyname, modelname, starsname = model_keys[name]

# ╔═╡ aa58ea65-9af3-445e-b627-6a3e04c6c362
md"""
# Data Loading
"""

# ╔═╡ 9bc18f42-8bd2-48c9-a66b-2ac7d3920584
model_dir = joinpath(ENV["DWARFS_ROOT"], "analysis", galaxyname, modelname)

# ╔═╡ cf2e9266-40f3-4cc1-b989-4c52dd84183f
stars = LilGuys.read_hdf5_table(joinpath(model_dir, "../stars", starsname, "probabilities_stars.hdf5"))

# ╔═╡ 93ff0843-3773-4f54-9c05-c970bdb3a35a
out = Output(model_dir,  weights=stars.probability);

# ╔═╡ 4797adc0-2556-41be-858d-690409dd86e2
stars_onsky = read_fits(joinpath(model_dir, "stars", starsname, "final.fits"))

# ╔═╡ b2d90997-054d-4caa-9bb1-623f513b31c5
orbit_props = TOML.parsefile(joinpath(model_dir, "orbital_properties.toml"))

# ╔═╡ 991c5ec4-8c3b-449e-9f37-a25ffd875730
idx_f = orbit_props["idx_f"]

# ╔═╡ 12386b3f-e659-400b-bc95-088a53cf9e8f
snap_f = out[idx_f]

# ╔═╡ 49d87ef9-269a-4df1-8220-0ad1a924bacf
snap_i = out[1]

# ╔═╡ 6c5dbf60-e767-468a-9c67-958458c10658
md"""
We use the below interpolated profile to pass the final velocity profile to calculate the expected velocity dispersion via the jeans equations
"""

# ╔═╡ 6edff0a6-9366-4ab4-8440-3f2119f3a2ec
struct InterpProf <: LilGuys.SphericalProfile
	_interp
end

# ╔═╡ fbba7bd2-30d0-44f0-950f-0b34bc5b6767
function LilGuys.mass(prof::InterpProf, r::Real) 
	f = prof._interp
	if r < f.x[1]
		return 0
	elseif r > f.x[end]
		return f.y[end]
	else
		return f(r)
	end
end

# ╔═╡ 6b320a74-600d-4e8e-a8bd-ced2ac547ad5
struct InterpDensProf <: LilGuys.SphericalProfile
	_interp
end

# ╔═╡ dad7b2e9-c500-40d8-8bd5-ddc29b7f7b95
function LilGuys.density(prof::InterpDensProf, r::Real) 
	f = prof._interp
	if r < f.x[1]
		return 0
	elseif r > f.x[end]
		return f.y[end]
	else
		return f(r)
	end
end

# ╔═╡ bde2ac5f-1982-44b5-8ebd-054d1b414aaa
md"""
# Calculations
"""

# ╔═╡ a60d3fbd-16bd-4e22-80e6-1ef8da40a61d
filt_bound = LilGuys.bound_particles(snap_f, method=:recursive_1D)

# ╔═╡ ce738872-b99f-4536-9b3e-9e641295a4ca
ell_i = SphereUtils.ellipticity(snap_i)

# ╔═╡ 48a4b97f-72a0-4034-9593-103d83e6097d
ell_f_bound = SphereUtils.ellipticity(snap_f[filt_bound])

# ╔═╡ 83a32c70-fd87-4ca6-9255-25e2b8f936bd
ell_f = SphereUtils.ellipticity(snap_f)

# ╔═╡ 9eff3cab-5e47-4aef-a55b-d23dec8e989e
R_h = median(stars_onsky.r_ell, weights(stars_onsky.weights))

# ╔═╡ 78e37695-9265-41e3-b0bf-29a77b04c9d5
function calc_σ(stars, R_max=3*R_h)
	filt = stars.r_ell .< R_max
	return LilGuys.std(stars.radial_velocity[filt], stars.weights[filt])
end

# ╔═╡ 33b3d0df-d490-4ddb-9e09-071521e89778
R_h_kpc = median(LilGuys.arcmin2kpc.(stars_onsky.r_ell, stars_onsky.distance), weights(stars_onsky.weights))

# ╔═╡ 9cd6f926-d536-48cc-923c-8eb57d799172
M_bound = sum(snap_f.weights[filt_bound])

# ╔═╡ 21221a4d-d846-4bf7-93e3-4931cb67a03b
σv = calc_σ(stars_onsky, 3R_h)

# ╔═╡ ac85ba18-14e7-4d9e-9e5a-667aab3e27ca
md"""
### Jeans velocity dispersion
"""

# ╔═╡ d7d56bd8-9710-4b7e-b9b5-8170be6ecd6a
mass_prof_f = LilGuys.MassProfile(snap_f)

# ╔═╡ 082b28c6-e0c4-4e97-96e8-644e15d0b054
prof_f = InterpProf(LilGuys.lerp(mass_prof_f.radii, middle.(mass_prof_f.M_in)))

# ╔═╡ 166bc44a-f5c8-4c86-97d5-ef1eed61e5cf
prof_stars_obs = LilGuys.DensityProfile(snap_f, snap_f.weights)

# ╔═╡ 62651920-5837-4ac2-82fc-163d444a305f
prof_stars = InterpDensProf(LilGuys.lerp(10 .^ prof_stars_obs.log_r, middle.(prof_stars_obs.rho)))

# ╔═╡ 33f2a656-b34c-4a56-b52f-86a38a8c6e17
σv_pred = LilGuys.σv_star_mean(prof_f, prof_stars) * V2KMS

# ╔═╡ 9d43bd0d-2640-48d0-b7d1-053f70db0e3d
σv ./ σv_pred

# ╔═╡ 48929ae9-0970-464c-a6c0-5555f167637e
calc_σ(stars_onsky, 1R_h_kpc)

# ╔═╡ 88d4cac5-c5d7-4b06-b519-026ffed38f48
r_h = R_h_kpc / LilGuys.R_h(LilGuys.Exp2D()) * LilGuys.r_h(LilGuys.Exp2D())

# ╔═╡ 28e99537-b44f-4546-a9b9-c51e835e9ccc
M_h = sum(snap_f.masses[radii(snap_f) .< r_h])

# ╔═╡ 14523918-2f0e-4d06-90a1-3a240aa3d4c5
σv_wolf = sqrt(M_h / 3r_h) * V2KMS

# ╔═╡ a90a2160-6a0f-494e-8c5c-f13212b2492e
filt_bound_onsky = let
	filt_set = Set(snap_f.index[filt_bound])
	[i ∈ filt_set for i in stars_onsky.index]
end

# ╔═╡ 806f9883-9e39-4b50-a4de-db77055a7877
σv_bound = calc_σ(stars_onsky[filt_bound_onsky, :], 3R_h)

# ╔═╡ 3a93f8cd-5712-498f-909f-9a79e95c7c1e
σv ./ σv_bound

# ╔═╡ 4e7a1172-57ca-4c67-ada4-fe5bdf633f14
σv / σv_wolf

# ╔═╡ 7d4ef76e-a012-4ebe-8d5e-6a15627a2365
σv / σv_pred

# ╔═╡ 56ff91fa-479a-4cbf-a0aa-83987a441385
final_props = OrderedDict(
	:R_h => R_h,
	:R_h_kpc => R_h_kpc,
	:M_star_unbound => 1 - M_bound, 
	:ell_i => ell_i, 
	:ell_f => ell_f,
	:ell_f_bound => ell_f_bound,
	:sigma_v => σv, 
	:sigma_v_bound => σv_bound,
	:sigma_v_jeans => σv_pred,
	:sigma_v_wolf => σv_wolf,
)

# ╔═╡ d3636098-ba17-4b0f-a6dd-c7e6ca17d368
open("figures/final_stars_props.$name.toml", "w") do f
	TOML.print(f, final_props)
end

# ╔═╡ db9f469f-6d2f-4500-a1de-8fe188829b37
md"""
# Sanity checking the bound filter
"""

# ╔═╡ 31fb7306-7249-4cdb-8fb2-70a1b3f21557
# scatter(stars_onsky.xi, stars_onsky.radial_velocity, 
# 		color = filt_bound_onsky, 
# 		markersize=1, alpha=0.1,
# 	axis=(;
# 		  limits = (-50, 50, nothing, nothing),
# 		  xreversed = true,
# 		  xlabel = "xi / arcmin", 
# 		  ylabel = "RV"
# ))

# ╔═╡ cb1cf916-fd05-4bbb-9556-14af7d255874
# scatter(
# 	stars_onsky.xi[.!filt_bound_onsky], stars_onsky.eta[.!filt_bound_onsky], 
# 	markersize=1, alpha=0.1, 
# 	axis=(;
# 		  limits = 50 .* (-1, 1, -1, 1),
# 		  aspect = DataAspect(),
# 		  xreversed = true,
# 		  xlabel = "xi / arcmin", 
# 		  ylabel = "eta / arcmin"
# ))

# ╔═╡ 0263b96c-238c-4be7-be5d-34bcfb5dce80
# scatter(
# 	stars_onsky.xi[filt_bound_onsky], stars_onsky.eta[filt_bound_onsky], 
# 	markersize=1, alpha=0.1, 
# 	axis=(;
# 		  limits = 50 .* (-1, 1, -1, 1),
# 		  aspect = DataAspect(),
# 		  xreversed = true,
# 		  xlabel = "xi / arcmin", 
# 		  ylabel = "eta / arcmin"
# ))

# ╔═╡ Cell order:
# ╠═0efd64c3-bf38-4ee2-9d29-54cf3ec4a5d1
# ╟─0836cbbf-fdbe-4803-849c-9be4b1c5429e
# ╠═217b3ca2-65a9-11f1-bd0e-b504553e8444
# ╠═984b3040-691d-484f-ab0b-05cba13aec90
# ╠═93d2e774-5e88-414b-84ed-1be4d8c9ebca
# ╠═899c9b60-aa63-44e1-b0d6-0f846fe50858
# ╠═a273b4e4-2871-4f05-b939-c2a47e48ea64
# ╠═adce841e-9d3f-4d24-abde-9f544ff276f8
# ╟─aa58ea65-9af3-445e-b627-6a3e04c6c362
# ╠═9bc18f42-8bd2-48c9-a66b-2ac7d3920584
# ╠═cf2e9266-40f3-4cc1-b989-4c52dd84183f
# ╠═93ff0843-3773-4f54-9c05-c970bdb3a35a
# ╠═4797adc0-2556-41be-858d-690409dd86e2
# ╠═b2d90997-054d-4caa-9bb1-623f513b31c5
# ╠═991c5ec4-8c3b-449e-9f37-a25ffd875730
# ╠═12386b3f-e659-400b-bc95-088a53cf9e8f
# ╠═49d87ef9-269a-4df1-8220-0ad1a924bacf
# ╠═78e37695-9265-41e3-b0bf-29a77b04c9d5
# ╠═6c5dbf60-e767-468a-9c67-958458c10658
# ╠═6edff0a6-9366-4ab4-8440-3f2119f3a2ec
# ╠═fbba7bd2-30d0-44f0-950f-0b34bc5b6767
# ╠═6b320a74-600d-4e8e-a8bd-ced2ac547ad5
# ╠═dad7b2e9-c500-40d8-8bd5-ddc29b7f7b95
# ╟─bde2ac5f-1982-44b5-8ebd-054d1b414aaa
# ╠═a60d3fbd-16bd-4e22-80e6-1ef8da40a61d
# ╠═ce738872-b99f-4536-9b3e-9e641295a4ca
# ╠═48a4b97f-72a0-4034-9593-103d83e6097d
# ╠═83a32c70-fd87-4ca6-9255-25e2b8f936bd
# ╠═9eff3cab-5e47-4aef-a55b-d23dec8e989e
# ╠═33b3d0df-d490-4ddb-9e09-071521e89778
# ╠═9cd6f926-d536-48cc-923c-8eb57d799172
# ╠═21221a4d-d846-4bf7-93e3-4931cb67a03b
# ╠═806f9883-9e39-4b50-a4de-db77055a7877
# ╟─ac85ba18-14e7-4d9e-9e5a-667aab3e27ca
# ╠═d7d56bd8-9710-4b7e-b9b5-8170be6ecd6a
# ╠═082b28c6-e0c4-4e97-96e8-644e15d0b054
# ╠═166bc44a-f5c8-4c86-97d5-ef1eed61e5cf
# ╠═33f2a656-b34c-4a56-b52f-86a38a8c6e17
# ╠═62651920-5837-4ac2-82fc-163d444a305f
# ╠═3a93f8cd-5712-498f-909f-9a79e95c7c1e
# ╠═9d43bd0d-2640-48d0-b7d1-053f70db0e3d
# ╠═48929ae9-0970-464c-a6c0-5555f167637e
# ╠═14523918-2f0e-4d06-90a1-3a240aa3d4c5
# ╠═28e99537-b44f-4546-a9b9-c51e835e9ccc
# ╠═88d4cac5-c5d7-4b06-b519-026ffed38f48
# ╠═a90a2160-6a0f-494e-8c5c-f13212b2492e
# ╠═4e7a1172-57ca-4c67-ada4-fe5bdf633f14
# ╠═7d4ef76e-a012-4ebe-8d5e-6a15627a2365
# ╠═d494fcdd-30d8-4aae-a737-8db5fb321c7c
# ╠═56ff91fa-479a-4cbf-a0aa-83987a441385
# ╠═d3636098-ba17-4b0f-a6dd-c7e6ca17d368
# ╟─db9f469f-6d2f-4500-a1de-8fe188829b37
# ╠═31fb7306-7249-4cdb-8fb2-70a1b3f21557
# ╠═cb1cf916-fd05-4bbb-9556-14af7d255874
# ╠═0263b96c-238c-4be7-be5d-34bcfb5dce80
