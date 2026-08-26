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

# ╔═╡ 0836cbbf-fdbe-4803-849c-9be4b1c5429e
md"""
# Sphericity
This notebook calculates the following properties of the final (stellar) distribution for each model. 
1. The ellipticity of the final stellar component
2. The bound mass of the stellar component
3. The on-sky velocity dispersion of the stellar component with and without bound particles
"""

# ╔═╡ 899c9b60-aa63-44e1-b0d6-0f846fe50858
model_keys = TOML.parsefile("model_key.toml")

# ╔═╡ 0efd64c3-bf38-4ee2-9d29-54cf3ec4a5d1
name = "ursa_minor"

# ╔═╡ a273b4e4-2871-4f05-b939-c2a47e48ea64
module SphereUtils
	include("sphericity_utils.jl")
end

# ╔═╡ adce841e-9d3f-4d24-abde-9f544ff276f8
if name == "sculptor"
	galaxyname, modelname, starsname = model_keys["scl_smallperi"][2:3]
elseif name == "sculptor_lmc"	
	galaxyname, modelname, starsname = model_keys["scl_lmc"][2:3]
elseif name == "ursa_minor"
	galaxyname, modelname, starsname = model_keys["umi_smallperi"][2:3]
end

# ╔═╡ aa58ea65-9af3-445e-b627-6a3e04c6c362
md"""
# Data Loading
"""

# ╔═╡ cf2e9266-40f3-4cc1-b989-4c52dd84183f
stars = LilGuys.read_hdf5_table(joinpath(ENV["DWARFS_ROOT"], "analysis", galaxyname, modelname, "../stars", starsname, "probabilities_stars.hdf5"))

# ╔═╡ 93ff0843-3773-4f54-9c05-c970bdb3a35a
out = Output(joinpath(ENV["DWARFS_ROOT"], "analysis", galaxyname, modelname), weights=stars.probability);

# ╔═╡ 4797adc0-2556-41be-858d-690409dd86e2
stars_onsky = read_fits(joinpath(ENV["DWARFS_ROOT"], "analysis", galaxyname, modelname, "stars", starsname, "stars_final.fits"))

# ╔═╡ b2d90997-054d-4caa-9bb1-623f513b31c5
orbit_props = TOML.parsefile(joinpath(ENV["DWARFS_ROOT"], "analysis", galaxyname, modelname, "orbital_properties.toml"))

# ╔═╡ 991c5ec4-8c3b-449e-9f37-a25ffd875730
idx_f = orbit_props["idx_f"]

# ╔═╡ 12386b3f-e659-400b-bc95-088a53cf9e8f
snap_f = out[idx_f]

# ╔═╡ 49d87ef9-269a-4df1-8220-0ad1a924bacf
snap_i = out[1]

# ╔═╡ bde2ac5f-1982-44b5-8ebd-054d1b414aaa
md"""
# Calculations
"""

# ╔═╡ a60d3fbd-16bd-4e22-80e6-1ef8da40a61d
filt_bound = LilGuys.bound_particles(snap_f)

# ╔═╡ ce738872-b99f-4536-9b3e-9e641295a4ca
ell_i = SphereUtils.ellipticity(snap_i)

# ╔═╡ 48a4b97f-72a0-4034-9593-103d83e6097d
ell_f_bound = SphereUtils.ellipticity(snap_f[filt_bound])

# ╔═╡ 83a32c70-fd87-4ca6-9255-25e2b8f936bd
ell_f = SphereUtils.ellipticity(snap_f)

# ╔═╡ 9cd6f926-d536-48cc-923c-8eb57d799172
M_bound = sum(snap_f.weights(filt_bound))

# ╔═╡ 21221a4d-d846-4bf7-93e3-4931cb67a03b
σv = stars_onsky[stars_onsky.R_ell .< R_max]

# ╔═╡ 806f9883-9e39-4b50-a4de-db77055a7877
σv_bound = stars_onsky[(stars_onsky.R_ell .< R_max) .& filt_bound]

# ╔═╡ 77c36219-d2aa-431e-80be-b9381bdefd1c
md"""
# Test
"""

# ╔═╡ c92f8c4c-9a66-4ed8-895d-b1fb40c5c792
q = 0.95; p = 0.98

# ╔═╡ 2b158c7e-c1aa-4b31-8927-6a5d18c8412f
x_hat = vec(LilGuys.rand_unit())

# ╔═╡ d1ff9e6b-1a47-4b17-af0b-898d4327c73c
y_hat = let
	y = vec(LilGuys.rand_unit())
	y .-= y ⋅ x_hat * x_hat
	normalize(y)
end

# ╔═╡ a18480e6-4c6b-417b-bf99-8cb31ffe39d7
z_hat = x_hat × y_hat

# ╔═╡ ad8771ed-7f96-44b3-a397-d8a3951d6e16
norm(z_hat), norm(x_hat), norm(y_hat)

# ╔═╡ 05bf6a56-af54-4ea5-8409-f128174fd901
x_hat ⋅ y_hat, x_hat ⋅ z_hat, y_hat ⋅ z_hat

# ╔═╡ 4d399693-7d44-4445-ac32-ab88e36bfb82
snap_test = let
	snap = LilGuys.sample_potential(LilGuys.TruncNFW(r_s=1, M_s=1, trunc=20, xi=3), 100_000)

	a = snap.positions[1, :]
	b = snap.positions[2, :] * p
	c = snap.positions[3, :] * q

	pos_new = a' .* x_hat .+ b' .* y_hat .+ c' .* z_hat
	
	snap.positions = pos_new
	snap
end
	

# ╔═╡ 174c7549-cbed-437a-a152-f2fa52292f37
scatter(snap_test.positions[1, :], snap_test.positions[2, :], alpha=0.1, markersize=1,  axis=(;
																   limits=(-2, 2, -2, 2), aspect=DataAspect()))

# ╔═╡ 00259a94-5619-409a-94d8-5f28fe728be3
scatter(snap_test.positions[1, :], snap_test.positions[3, :], alpha=0.1, markersize=1,  axis=(;
																   limits=(-2, 2, -2, 2), aspect=DataAspect()))

# ╔═╡ aae17938-10e8-4464-ac21-1670ffc83f20
I_test = moments(snap_test)

# ╔═╡ 14b5a3b9-3427-49bd-904e-88246acb698c
λs, A = eigen(I_test)

# ╔═╡ b5b2220f-23e6-4b6e-baa1-9e2776af2481
(I_test * A[:, 3]) ./ A[:, 3] ./ λs[3]

# ╔═╡ c6281a48-847e-4338-8289-7573f229d3d8
Ainv = A'

# ╔═╡ b4881515-323f-4ddd-9b1b-48b55c5bbd62
Ainv * I_test

# ╔═╡ c51bd889-00da-4546-8336-78dbea138e0c
A * A'

# ╔═╡ 306f4202-aa8b-4140-9d69-b60d51179460
xp = Ainv * (snap_test.positions )

# ╔═╡ f7642a73-93dd-4b6b-a6b5-ea82984523d1
ap = radii(xp ./ [sqrt(λs[3] / λs[1]), sqrt(λs[2] / λs[1]), 1])

# ╔═╡ c1c9ef98-1fad-4919-b179-41b8cc1cfffe
moments(xp ./ sqrt.(λs ./ λs[3]), 
		snap_test.weights, ap)

# ╔═╡ 45384b0c-68db-4fc4-98ec-6b0b14d567bc
Ip = moments(xp, snap_test.weights, ap)

# ╔═╡ b3faa0fe-41d2-4de2-81e1-0b9c345fae3b
λs

# ╔═╡ 43323750-1b59-45ed-8e63-62fffbd5d61e
1 - q

# ╔═╡ 93167c39-5c59-4e56-8c97-6ab36d22f3ac
ellipticity(snap_test)

# ╔═╡ Cell order:
# ╠═0836cbbf-fdbe-4803-849c-9be4b1c5429e
# ╠═217b3ca2-65a9-11f1-bd0e-b504553e8444
# ╠═899c9b60-aa63-44e1-b0d6-0f846fe50858
# ╠═0efd64c3-bf38-4ee2-9d29-54cf3ec4a5d1
# ╠═a273b4e4-2871-4f05-b939-c2a47e48ea64
# ╠═adce841e-9d3f-4d24-abde-9f544ff276f8
# ╟─aa58ea65-9af3-445e-b627-6a3e04c6c362
# ╠═cf2e9266-40f3-4cc1-b989-4c52dd84183f
# ╠═93ff0843-3773-4f54-9c05-c970bdb3a35a
# ╠═4797adc0-2556-41be-858d-690409dd86e2
# ╠═b2d90997-054d-4caa-9bb1-623f513b31c5
# ╠═991c5ec4-8c3b-449e-9f37-a25ffd875730
# ╠═12386b3f-e659-400b-bc95-088a53cf9e8f
# ╠═49d87ef9-269a-4df1-8220-0ad1a924bacf
# ╟─bde2ac5f-1982-44b5-8ebd-054d1b414aaa
# ╠═a60d3fbd-16bd-4e22-80e6-1ef8da40a61d
# ╠═ce738872-b99f-4536-9b3e-9e641295a4ca
# ╠═48a4b97f-72a0-4034-9593-103d83e6097d
# ╠═83a32c70-fd87-4ca6-9255-25e2b8f936bd
# ╠═9cd6f926-d536-48cc-923c-8eb57d799172
# ╠═21221a4d-d846-4bf7-93e3-4931cb67a03b
# ╠═806f9883-9e39-4b50-a4de-db77055a7877
# ╟─77c36219-d2aa-431e-80be-b9381bdefd1c
# ╠═c92f8c4c-9a66-4ed8-895d-b1fb40c5c792
# ╠═2b158c7e-c1aa-4b31-8927-6a5d18c8412f
# ╠═d1ff9e6b-1a47-4b17-af0b-898d4327c73c
# ╠═a18480e6-4c6b-417b-bf99-8cb31ffe39d7
# ╠═ad8771ed-7f96-44b3-a397-d8a3951d6e16
# ╠═05bf6a56-af54-4ea5-8409-f128174fd901
# ╠═4d399693-7d44-4445-ac32-ab88e36bfb82
# ╠═174c7549-cbed-437a-a152-f2fa52292f37
# ╠═00259a94-5619-409a-94d8-5f28fe728be3
# ╠═aae17938-10e8-4464-ac21-1670ffc83f20
# ╠═14b5a3b9-3427-49bd-904e-88246acb698c
# ╠═b5b2220f-23e6-4b6e-baa1-9e2776af2481
# ╠═c6281a48-847e-4338-8289-7573f229d3d8
# ╠═b4881515-323f-4ddd-9b1b-48b55c5bbd62
# ╠═c51bd889-00da-4546-8336-78dbea138e0c
# ╠═306f4202-aa8b-4140-9d69-b60d51179460
# ╠═c1c9ef98-1fad-4919-b179-41b8cc1cfffe
# ╠═f7642a73-93dd-4b6b-a6b5-ea82984523d1
# ╠═45384b0c-68db-4fc4-98ec-6b0b14d567bc
# ╠═b3faa0fe-41d2-4de2-81e1-0b9c345fae3b
# ╠═43323750-1b59-45ed-8e63-62fffbd5d61e
# ╠═93167c39-5c59-4e56-8c97-6ab36d22f3ac
