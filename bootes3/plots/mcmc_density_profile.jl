### A Pluto.jl notebook ###
# v1.0.1

using Markdown
using InteractiveUtils

# ╔═╡ 02612c68-042b-11f0-2f84-e9431cc0ee83
begin
	using Pkg; Pkg.activate()

	using PlutoUI
	using CairoMakie
	using Arya

end

# ╔═╡ cb95f753-b139-4150-bed9-75cd791ceffc
using DataFrames: DataFrame

# ╔═╡ abead192-161f-4375-899f-2c769d40cbfb
using OrderedCollections

# ╔═╡ 898d2c8b-b761-4a69-b561-658a644f44df
begin
	using LilGuys
	FIGDIR = "./figures"
end

# ╔═╡ fbf40c95-37e6-4ae5-8f78-532fc3da4d77
import CSV

# ╔═╡ e1c0f486-2917-4c3f-a909-f0091ee27c58
CairoMakie.activate!(type=:png)

# ╔═╡ cec06b83-84de-4bb3-b41c-5dffcd6fe0f3
galaxyname = "bootes3"

# ╔═╡ ad174507-779f-4117-9d71-10843d42981d
function add_profile!(profiles, filename; label=filename)
	filepath = joinpath("../../observations", galaxyname, "density_profiles", filename)

	@info "reading $filepath"
	prof = LilGuys.SurfaceDensityProfile(filepath)

	profiles[label] = prof
	return prof
end

# ╔═╡ 33a4d4a2-8f2b-4339-9e89-cf3919c56918
log_r_label = L"$\log\,R_\text{ell}$ /  arcmin"

# ╔═╡ e04789ef-2f38-4233-b2bb-426deebf451f
log_Sigma_label = L"$\log\,\Sigma_\star$ / arcmin$^{-2}$"

# ╔═╡ 161937ea-277c-49a8-8648-0793e52e7414
update_theme!(ErrorScatter=(; cycle=Cycle([:color=>:color, :marker=>:marker], covary=true)))

# ╔═╡ ea2beacd-d28a-4f7f-89a5-d462e4405b7b
md"""
# Plots
"""

# ╔═╡ 494cae7d-c78d-4680-b140-7441c0b8507b
markersize=5

# ╔═╡ 21ee9c3c-6884-4240-8bd6-96a2bac74498
function plot_profiles(profiles; markersize=markersize, legend=true, ylims=(nothing, nothing))
	fig = Figure(size=(3.3*72, 3.3*72))
	
	ax = Axis(fig[1,1],
		xlabel = log_r_label,
		ylabel = log_Sigma_label,
		yticks = Makie.automatic,
	)

	for (i, (key, prof)) in enumerate(profiles)
		filt = isfinite.(prof.log_Sigma) 

		y =  LilGuys.middle.(prof.log_Sigma)
		ye = LilGuys.error_interval.(prof.log_Sigma)

		errorscatter!(
			prof.log_R[filt], y[filt], yerror=ye[filt], 
			label=key, markersize=markersize
		 )	
	end
	if legend
		axislegend(position=:lb)
	end

	ylims!(ylims...)

	fig
end

# ╔═╡ 6ccf3382-3df8-4411-8350-4979ce49525a
mcmcdir = joinpath(ENV["DWARFS_ROOT"], "observations", "bootes3", "final_derivations/mcmc")

# ╔═╡ 50e23b20-bf23-4475-8f69-cfafc42b4024
samples_plummer = CSV.read("$mcmcdir/samples.j24_1c.mcmc_ell.csv", DataFrame)

# ╔═╡ 61dc2e5c-c02e-4838-b796-e968f81ce1d5
samples_sersic = CSV.read("$mcmcdir/samples.j24_1c.mcmc_sersic_ell.csv", DataFrame)

# ╔═╡ 6bc8789d-2f0b-4c46-aec2-eb0e0f5eb379
samples_exp = CSV.read("$mcmcdir/samples.j24_1c.mcmc_ell.csv", DataFrame)

# ╔═╡ 2ad9c124-0343-4f14-98fb-1c5e753e09a1
function plot_plummer!(ax, df_out; color=COLORS[2])

	x = LinRange(0.5, 3.0, 1000)

	R = 10 .^ x

	for i in 1:100
		prof = LilGuys.Plummer(r_s=df_out.R_h[i], M=1)
		M =  df_out.N_sat[i]
		
		y = @. log10(LilGuys.surface_density(prof, R) * M)

		lines!(ax, x, y, color=color, alpha=0.1)
	end

end

# ╔═╡ abef5257-45f4-432e-9359-53a717cf6f38
function plot_sersic!(ax, df_out)
	x = LinRange(0.5, 3.0, 1000)

	R = 10 .^ x

	for i in 1:100
		prof = LilGuys.Sersic(R_h=df_out.R_h[i], n=df_out.n[i])
		M = df_out.N_sat[i] / LilGuys.mass_2D(prof, 600)
		
		y = @. log10(LilGuys.surface_density(prof, R) * M)

		lines!(ax, x, y, color=COLORS[3], alpha=0.1)
	end
end

# ╔═╡ e6ed390a-9da9-4d7b-b344-5f506411141d
function plot_exp!(ax, df_out)


	x = LinRange(0.5, 3.0, 1000)

	R = 10 .^ x

	for i in 1:100
		prof = LilGuys.Sersic(R_h=df_out.R_h[i], n=1)
		M = df_out.N_sat[i] / LilGuys.mass_2D(prof, 600)
		
		y = @. log10(LilGuys.surface_density(prof, R) * M)

		lines!(ax, x, y, color=COLORS[3], alpha=0.1)
	end



end

# ╔═╡ 866bbcf1-75e7-4556-b782-32ba92cb8035
let 
	profs = OrderedDict{String, LilGuys.SurfaceDensityProfile}()
	add_profile!(profs, "../mcmc/hist_fast_profile.toml", label="observed")

	
	fig = plot_profiles(profs, legend=false)
	plot_plummer!(fig.content[1], samples_plummer)
	plot_sersic!(fig.content[1], samples_sersic )

	ylims!(-5, -1)
	xlims!(0.6, 2.5)
	lines!([NaN], [NaN], color=COLORS[2], label="Plummer samples")
	lines!([NaN], [NaN], color=COLORS[3], label="Sérsic samples")

	axislegend(position=:lb)
	@savefig "mcmc_density_profiles"
	fig
end

# ╔═╡ 9b5e2dae-cc92-4778-aa77-d79fc1c91008


# ╔═╡ 1bf44662-9169-4757-beae-e8322ebdff7c
md"""
# Observed profiles
"""

# ╔═╡ a4aba558-5761-48a2-bffc-fa839c6dc61f
begin
	profiles = OrderedDict{String, LilGuys.SurfaceDensityProfile}()
	add_profile!(profiles, "best_eqw_profile.toml", label="all")

	add_profile!(profiles, "jax_LLR_1_eqw_profile.toml", label="members")
	add_profile!(profiles, "../mcmc/hist_fast_profile.toml", label="MCMC")

	add_profile!(profiles, "jax_LLR_1_eqw_sub_profile.toml", label="members – bkg")
	add_profile!(profiles, "delve_mf_1_eqw_profile.toml", label="DELVE MF", 
				)

	profiles
end

# ╔═╡ 38fae24c-d4f1-4a27-82e3-4d7ffc7aa6cf
let
	fig = plot_profiles(profiles)
	xlims!(0.3, 2.3)
	ylims!(-5, -0.2)

	resize_to_layout!(fig)
	@savefig "obs_profiles"
	fig
end

# ╔═╡ Cell order:
# ╠═02612c68-042b-11f0-2f84-e9431cc0ee83
# ╠═fbf40c95-37e6-4ae5-8f78-532fc3da4d77
# ╠═cb95f753-b139-4150-bed9-75cd791ceffc
# ╠═e1c0f486-2917-4c3f-a909-f0091ee27c58
# ╠═abead192-161f-4375-899f-2c769d40cbfb
# ╠═cec06b83-84de-4bb3-b41c-5dffcd6fe0f3
# ╠═898d2c8b-b761-4a69-b561-658a644f44df
# ╠═ad174507-779f-4117-9d71-10843d42981d
# ╠═33a4d4a2-8f2b-4339-9e89-cf3919c56918
# ╠═e04789ef-2f38-4233-b2bb-426deebf451f
# ╠═161937ea-277c-49a8-8648-0793e52e7414
# ╟─ea2beacd-d28a-4f7f-89a5-d462e4405b7b
# ╠═494cae7d-c78d-4680-b140-7441c0b8507b
# ╠═21ee9c3c-6884-4240-8bd6-96a2bac74498
# ╠═6ccf3382-3df8-4411-8350-4979ce49525a
# ╠═50e23b20-bf23-4475-8f69-cfafc42b4024
# ╠═61dc2e5c-c02e-4838-b796-e968f81ce1d5
# ╠═6bc8789d-2f0b-4c46-aec2-eb0e0f5eb379
# ╠═2ad9c124-0343-4f14-98fb-1c5e753e09a1
# ╠═abef5257-45f4-432e-9359-53a717cf6f38
# ╠═e6ed390a-9da9-4d7b-b344-5f506411141d
# ╠═866bbcf1-75e7-4556-b782-32ba92cb8035
# ╠═9b5e2dae-cc92-4778-aa77-d79fc1c91008
# ╠═1bf44662-9169-4757-beae-e8322ebdff7c
# ╠═a4aba558-5761-48a2-bffc-fa839c6dc61f
# ╠═38fae24c-d4f1-4a27-82e3-4d7ffc7aa6cf
