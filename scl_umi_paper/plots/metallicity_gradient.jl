### A Pluto.jl notebook ###
# v1.0.1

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

# ╔═╡ af2976f5-b269-465b-9e1d-3a6f62230128
using CSV, DataFrames

# ╔═╡ f633c12c-5351-4169-911e-2afff2403fea
using PyFITS

# ╔═╡ f5c22abc-2634-4774-8516-fbd07aa690aa
include("./paper_style.jl")

# ╔═╡ 7564bff6-1ba9-4255-a94a-606450085eba
import TOML

# ╔═╡ f4b51722-b44b-44d7-a293-1e186a4c37cb
module Utils
	include("./model_utils.jl")
end

# ╔═╡ 5eaf3b50-886e-47ac-9a7c-80d693bc3c17
CairoMakie.activate!(type=:png)

# ╔═╡ a15d7c08-4b28-4290-9a3c-96f0d35dd0ae
md"""
# Data Loading
"""

# ╔═╡ 04686bc6-3888-4df3-8f0c-502cc20ce86a
fit_scl = CSV.read(joinpath(ENV["DWARFS_ROOT"], "observations/sculptor/mcmc/summary.mcmc_2exp.csv"), DataFrame)

# ╔═╡ 1ca18923-c3cd-4ea0-9e3d-adec98ccfe6e
fit_umi = CSV.read(joinpath(ENV["DWARFS_ROOT"], "observations/ursa_minor/mcmc/summary.mcmc_2exp.csv"), DataFrame)

# ╔═╡ 4f256bd9-b96c-40c6-98b0-512ae2376ba3
multipop_scl = CSV.read(joinpath(ENV["DWARFS_ROOT"], "observations", "multipop", "processed/sculptor.mcmc_2pop_vel_fe.summary.csv"), DataFrame)

# ╔═╡ 21688d34-0e1c-4d37-a182-ca100a0623e8
multipop_umi = CSV.read(joinpath(ENV["DWARFS_ROOT"], "observations", "multipop", "processed/ursa_minor.mcmc_2pop_vel_fe.summary.csv"), DataFrame)

# ╔═╡ fdb0e872-0ba0-4471-9306-8e9b8760bc29
rv_scl = read_fits(joinpath(ENV["DWARFS_ROOT"], "observations/sculptor/velocities/processed/rv_combined_x_wide_2c_psat_0.2.fits"))

# ╔═╡ 1a95a435-acdc-45d9-8eb4-5d8edaaa98cf
rv_umi = read_fits(joinpath(ENV["DWARFS_ROOT"], "observations/ursa_minor/velocities/processed/rv_combined_x_2c_psat_0.2.fits"))

# ╔═╡ 8366afbb-c528-40cc-8035-18927f77ca3b
metals_scl = let
	df = copy(rv_scl)

	df[!, "fe_h"] = df.fe_h_t23
	df[!, "fe_h_err"] = df.fe_h_err_t23
	df[!, "study"] .= "T+23"

	filt = ismissing.(df.fe_h)
	df[filt, "fe_h"] .= df.fe_h_apogee[filt]
	df[filt, "fe_h_err"] = df.fe_h_err_apogee[filt]
	df[filt, "study"] .= "apogee"

	filt = ismissing.(df.fe_h)
	df[filt, "fe_h"] .= df.fe_h_gmos[filt]
	df[filt, "fe_h_err"] = df.fe_h_err_gmos[filt]
	df[filt, "study"] .= "S+23"

	df[.!ismissing.(df.fe_h), :]
end

# ╔═╡ 689bb4f2-c1f7-4ec8-a11f-4b4078160bc5
metals_umi = let
	df = copy(rv_umi)

	df[!, "fe_h"] = df.fe_h_p20
	df[!, "fe_h_err"] = df.fe_h_err_p20
	df[!, "study"] .= "p+20"

	filt = ismissing.(df.fe_h)
	df[filt, "fe_h"] .= df.fe_h_apogee[filt]
	df[filt, "fe_h_err"] = df.fe_h_err_apogee[filt]
	df[filt, "study"] .= "apogee"

	filt = ismissing.(df.fe_h)
	df[filt, "fe_h"] .= df.fe_h_graces[filt]
	df[filt, "fe_h_err"] .= df.fe_h_err_graces[filt]
	df[filt, "study"] .= "S+23"
	
	df[.!ismissing.(df.fe_h), :]
end

# ╔═╡ f1bc7e02-0ee8-46e1-bd7a-0d833ab306b4
df_scl = CSV.read(joinpath(ENV["DWARFS_ROOT"], "observations/sculptor/velocities/processed/vz_r_ell_binned.rv_combined_x_wide_2c_psat_0.2.csv"), DataFrame)

# ╔═╡ e4076fb8-6d7a-4bfb-883d-25f452d935e0
df_umi = CSV.read(joinpath(ENV["DWARFS_ROOT"], "observations/ursa_minor/velocities/processed/vz_r_ell_binned.rv_combined_x_2c_psat_0.2.csv"), DataFrame)

# ╔═╡ ea5a2bc1-9664-402c-a827-de3b96174605
function get_param(exp_fit, param)
	idx = only(findall(exp_fit.parameters .== [param]))
	return exp_fit.median[idx]
end

# ╔═╡ 9b6781e0-7490-45dd-b807-4f49309eb8ca
md"""
# Plots
"""

# ╔═╡ ba50a481-42ff-4ddf-b635-69452b180e7b
halo_scl = NFW(r_circ_max = 2.5, v_circ_max=25/V2KMS)

# ╔═╡ 31a9c31d-a466-4c61-aecd-5d673424fe54
halo_umi = NFW(r_circ_max=5, v_circ_max=27/V2KMS)

# ╔═╡ bd656734-acb8-4653-9fb8-684272bc2ce5
get_obs_props(galaxyname) = TOML.parsefile(joinpath(ENV["DWARFS_ROOT"], "observations", galaxyname, "observed_properties.toml"))

# ╔═╡ 94f79815-263c-4d42-8069-ad98c773db6e
bins_scl = log10.([df_scl.x_low; df_scl.x_high[end]])

# ╔═╡ 85a8e80c-d7f1-40f3-9003-03f0c21343d7
bins_umi = log10.([df_umi.x_low; df_umi.x_high[end]])

# ╔═╡ 74705326-077f-47c8-82ae-2d3c23fe853b
function get_profiles(df, dist=nothing)
	R_1 = get_param(df, "R_s")
	f_outer = get_param(df, "f_outer")
	R_2 = get_param(df, "R_s_outer")

	if !isnothing(dist)
		R_1 = LilGuys.arcmin2kpc(R_1, dist)
		R_2 = LilGuys.arcmin2kpc(R_2, dist)
	end
	
	prof = LilGuys.Exp2D(R_s=R_1, M=(1-f_outer))
	prof_outer = LilGuys.Exp2D(R_s=R_2, M=f_outer)

	return prof, prof_outer
end

# ╔═╡ 054cc22b-4595-47fb-b4b7-e04638bf77ed
function rho_sigma2_r(halo, prof, r)
	integrand(r) = LilGuys.density(prof, r) * LilGuys.mass(halo, r) / r^2

	return LilGuys.integrate(integrand, r, Inf)
end

# ╔═╡ d7807df6-55a2-43dd-821d-1e476be084b3
function lerp_rho_sigma2(halo, prof, rs)
	ys = rho_sigma2_r.(halo, prof, rs)
	return LilGuys.lerp(rs, ys)
end

# ╔═╡ caf4a15e-6005-4d28-b76a-b0c519ec6f80
function sigma_los(halo::LilGuys.SphericalProfile, prof, R)
	integrand(r) = rho_sigma2_r(halo, prof, r) * r / sqrt(r^2 - R^2)

	Sigma_sigma2 = 2*LilGuys.integrate(integrand, R* (1+1e-10), Inf)
	
	return sqrt(Sigma_sigma2 / LilGuys.surface_density(prof, R))
end

# ╔═╡ e542a4d7-75b1-4b84-aaa0-ce5b8d5e7842
md"""
# Plotting utilities
"""

# ╔═╡ 23bcdc62-1c21-47b3-b8a3-f616ed779bd3
function plot_σv_obs!(galaxyname)
	if galaxyname == "sculptor"
		df = df_scl
	elseif galaxyname == "ursa_minor"
		df = df_umi
	end

	errorscatter!(log10.(df.x), (df.σ), yerror=df.σ_em, color=:black, markersize=4)
end

# ╔═╡ ca1d0e3b-5b47-44a4-9ee0-f7583615908c
import StatsBase: median, mean, sem

# ╔═╡ fc5aaacc-72b1-41b1-9816-bd0ac47fff55
function median_plot!(x, y, y_err; bins, kwargs...)
	Nb = length(bins) - 1

	x_m = midpoints(bins)
	y_m = zeros(Nb)
	y_m_err = zeros(Nb)
	for i in 1:Nb
		filt = bins[i] .<= x .< bins[i+1]
		y_m[i] = mean(y[filt])
		y_m_err[i] = sem(y[filt]) + sqrt(1 / sum(y_err[filt] .^-2))
	end

	errorscatter!(x_m, y_m, yerror=y_m_err; color=:black, markersize=4, kwargs...)
end

# ╔═╡ 7eb7f06b-dae7-4006-8b2c-2ea7d2d03483
md"""
# The final plot
"""

# ╔═╡ 45f1bb15-dd49-4fcf-bd16-5d0bfe939f8c
smallfontsize = 0.8 * theme(:fontsize)[]

# ╔═╡ 5f3a7a29-f879-4cc2-a2a1-23eefcb247b9
color_inner = COLORS[1]

# ╔═╡ 32ace91f-f9e9-4a93-b951-6d0229611fda
color_outer = COLORS[4]

# ╔═╡ 47f1b731-d934-48c5-ac29-a092c2b0dfc9
color_combined = COLORS[5]

# ╔═╡ 4f9e9a52-9846-4307-aa7b-9cfc9583737f
function plot_mixture!(df, y_low, y_high)
	
	x = LinRange(-1, 2.5, 1000)
	R = 10 .^ x
	prof, prof_outer = get_profiles(df)
	
	y1 = @. (LilGuys.surface_density(prof, R))
	y2 = @. (LilGuys.surface_density(prof_outer, R))

	y = (y1 .* y_high .+ y2 * y_low) ./ (y1 .+ y2)
	lines!(x, y, color=color_combined, linewidth=1)

	ylims!(-6, 3)

end

# ╔═╡ 8a757f44-0ef3-4ed2-bf90-f9edbda8d102
function plot_mixture_sigma!(df, halo, galaxyname; plot_components=false)
	
	x = LinRange(-0.5, 2.5, 100)
	R = 10 .^ x
	
	dist = get_obs_props(galaxyname)["distance"]

	R_kpc = LilGuys.arcmin2kpc.(R, dist)
	x_kpc = log10.(R_kpc)
	prof, prof_outer = get_profiles(df, dist)
	prof_double = LilGuys.DoubleExp2D(prof.M, prof.R_s, prof_outer.M, prof_outer.R_s)


	σ = sigma_los.(halo, prof_double, R_kpc)


	lines!(x, σ * V2KMS, color=color_combined, linewidth=1)
	
	if plot_components
		σ1 = sigma_los.(halo, prof, R_kpc)
		σ2 = sigma_los.(halo, prof_outer, R_kpc)

		lines!(x, σ1*V2KMS, color=color_inner, linewidth=1)
		lines!(x, σ2*V2KMS, color=color_outer, linewidth=1)
	end

	ylims!(-6, 3)

end

# ╔═╡ 4bc986df-5798-4928-8ac8-a3baf1767d08
color_survey = COLORS[3]

# ╔═╡ 76a3fe79-9504-4f32-8f77-d1040fe9f968
color_sestito = COLORS[2]

# ╔═╡ 23f21352-f175-414c-8f21-e6a27f73d634
styles = Dict(
	"S+23" => (;markersize=5, color=color_sestito, marker=:star5),
	"T+23" => (; color=color_survey),
	"apogee" => (; color=color_survey),
	"p+20" => (; color=color_survey)
)

# ╔═╡ df2e12ef-ced9-4bd1-8d96-5212b705afa3
color_j24 = :black

# ╔═╡ 8bbf2aa6-0804-4f18-b5e6-4b919635663e
function plot_median_profile(gs, df, prof_obs)
	ax = Axis(gs, xlabel = "log R / arcmin", ylabel = L"$\log_{10}(\Sigma_\star\ /\ \text{arcmin}^{-2})$")
	
	errorscatter!(prof_obs.log_R, (prof_obs.log_Sigma), yerror=error_interval.(prof_obs.log_Sigma), color=color_j24, markersize=4, marker=:rect)

	
	x = LinRange(-1, 2.5, 1000)

	R = 10 .^ x
	
	prof, prof_outer = get_profiles(df)
	prof_double = LilGuys.DoubleExp2D(prof.M, prof.R_s, prof_outer.M, prof_outer.R_s)


	scale = sum(prof_obs.counts)
	y = @. log10(LilGuys.surface_density(prof, R) * scale)
	y2 = @. log10(LilGuys.surface_density(prof_outer, R) * scale)
	y3 = @. log10(LilGuys.surface_density(prof_double, R) * scale)
	lw = theme(:linewidth)[]/2
	lines!(x, y, color=color_inner, linewidth=lw)
	lines!(x, y2, color=color_outer, linewidth=lw)
	lines!(x, y3, color=color_combined, linewidth=lw)

	
	ylims!(-6, 3)

	ax

end

# ╔═╡ c2b44dcf-cc5e-4630-b4c7-46fcb1725b66
let
	fig = Figure(size=(10/3, 5) .* 72)

	ax_scl_dens = plot_median_profile(fig[1, 1], fit_scl,Utils.load_expected_density_profile("sculptor") )

	ylims!(-3.5, 2)
	ax_scl_dens.title = "Sculptor"
	
	ax_scl = Axis(fig[2,1], ylabel="[Fe/H]", xlabel=L"$\log\, R_\textrm{ell}$ / arcmin")
	for study in ["T+23", "apogee", "S+23"]
		df = metals_scl[metals_scl.study .== study, :]
		label_key = Dict("T+23" => L"$\textrm{v}_\textrm{los}$ members" => (; markersize=3), "apogee"=>nothing, "S+23"=>"S+23a/b")
		scatter!(log10.(df.R_ell), df.fe_h, markersize=2; label=label_key[study], styles[study]...)
	end

	errorscatter!(NaN, NaN, color=:black, markersize=4, label="J+24", marker=:rect)
	errorscatter!(NaN, NaN, color=:black, markersize=4, label="binned")
	lines!([NaN], [NaN], color=color_inner, label="inner model", linewidth=1)
	lines!([NaN], [NaN], color=color_outer, label="outer",  linewidth=1)
	lines!([NaN], [NaN], color=color_combined, label="inner+outer",  linewidth=1)

	median_plot!(log10.(metals_scl.R_ell), metals_scl.fe_h, metals_scl.fe_h_err, bins=bins_scl)
	# vlines!(r_trans_scl, color=COLORS[2], linewidth=theme(:linewidth)[]/2)
	plot_mixture!(fit_scl, get_param(multipop_scl, "mu_fe_b"), get_param(multipop_scl, "mu_fe_a"))

	# axislegend(position=:rt, patchsize=(5, 5), backgroundcolor=(:white, 0.8))
	ylims!(-4, -0.5)
	xlims!(-0.5, 2.2)
	ax_scl.yticks = -3:1:-1



	ax_umi_dens = plot_median_profile(fig[1, 2], fit_umi,Utils.load_expected_density_profile("ursa_minor") )
	ax_umi_dens.title = "Ursa Minor"
	ax_umi_dens.ylabel = ""
	ax_umi_dens.yticklabelsvisible = false
	ylims!(-3.5, 2)
	# vlines!(r_trans_umi, color=COLORS[2], linewidth=theme(:linewidth)[]/2)

	
	ax_umi = Axis(fig[2,2], ylabel="[Fe/H]", xlabel=L"$\log_{10}(R_\textrm{ell}\ /\  \textrm{arcmin})$")
	for study in ["p+20", "apogee", "S+23"]
		df = metals_umi[metals_umi.study .== study, :]
		scatter!(log10.(df.R_ell), df.fe_h, markersize=2; label=study, styles[study]...)
	end
	ax_umi.ylabel = ""
	ax_umi.yticklabelsvisible = false
	# axislegend(position=:lt)

	median_plot!(log10.(metals_umi.R_ell), metals_umi.fe_h, metals_umi.fe_h_err, bins=bins_umi)
	# vlines!(r_trans_umi, color=COLORS[2], linewidth=theme(:linewidth)[]/2)
	plot_mixture!(fit_umi, get_param(multipop_umi, "mu_fe_b"), get_param(multipop_umi, "mu_fe_a"))

	ylims!(-3.5, -0.5)
	xlims!(-0.5, 2.2)
	ax_umi.yticks = -3:1:-1

	ax_scl_sigma = Axis(fig[3,1], xlabel=L"$\log_{10}(R_\textrm{ell}\ /\  \textrm{arcmin})$", ylabel=L"$\sigma_\textrm{v}\ /\ \text{km s}^{-1}$")

	plot_σv_obs!("sculptor")
	plot_mixture_sigma!(fit_scl, halo_scl, "sculptor", plot_components=true)

	ylims!(4, 15)
	xlims!(-0.5, 2.2)



	ax_umi_sigma = Axis(fig[3,2], xlabel=L"$\log_{10}(R_\textrm{ell}\ /\  \textrm{arcmin})$")
	ax_umi_sigma.ylabel = ""
	ax_umi_sigma.yticklabelsvisible = false


	plot_σv_obs!("ursa_minor")
	plot_mixture_sigma!(fit_umi, halo_umi, "ursa_minor", plot_components=true)
	ylims!(4, 15)
	xlims!(-0.5, 2.2)

	linkxaxes!(ax_scl, ax_scl_dens)
	linkxaxes!(ax_umi, ax_umi_dens)

	linkyaxes!(ax_scl, ax_umi)
	linkyaxes!(ax_scl_dens, ax_umi_dens)

	# hidexdecorations!(ax_scl, ticks=false, minorticks=false)
	hidexdecorations!(ax_scl_dens, ticks=false, minorticks=false)
	hidexdecorations!(ax_scl, ticks=false, minorticks=false)

	hidexdecorations!(ax_umi_dens, ticks=false, minorticks=false)
	hidexdecorations!(ax_umi, ticks=false, minorticks=false)

	rowgap!(fig.layout, 5)
	colgap!(fig.layout, 5)

	# rowsize!(fig.layout, 1, Aspect(1, 1))
	# rowsize!(fig.layout, 2, Aspect(1, 1))


	Legend(fig[4, :], ax_scl, nbanks=3, tellheight=true)
	resize_to_layout!()


	@savefig "scl_umi_fe_h_gradient"
	fig
end

# ╔═╡ 2d8f1d30-72de-4f64-bf3a-b79c66dfeee3


# ╔═╡ Cell order:
# ╠═0125bdd2-f9db-11ef-3d22-63d25909a69a
# ╠═7564bff6-1ba9-4255-a94a-606450085eba
# ╠═af2976f5-b269-465b-9e1d-3a6f62230128
# ╠═f5c22abc-2634-4774-8516-fbd07aa690aa
# ╠═f4b51722-b44b-44d7-a293-1e186a4c37cb
# ╠═5eaf3b50-886e-47ac-9a7c-80d693bc3c17
# ╠═f633c12c-5351-4169-911e-2afff2403fea
# ╟─a15d7c08-4b28-4290-9a3c-96f0d35dd0ae
# ╠═04686bc6-3888-4df3-8f0c-502cc20ce86a
# ╠═1ca18923-c3cd-4ea0-9e3d-adec98ccfe6e
# ╠═4f256bd9-b96c-40c6-98b0-512ae2376ba3
# ╠═21688d34-0e1c-4d37-a182-ca100a0623e8
# ╠═fdb0e872-0ba0-4471-9306-8e9b8760bc29
# ╠═1a95a435-acdc-45d9-8eb4-5d8edaaa98cf
# ╠═8366afbb-c528-40cc-8035-18927f77ca3b
# ╠═689bb4f2-c1f7-4ec8-a11f-4b4078160bc5
# ╠═f1bc7e02-0ee8-46e1-bd7a-0d833ab306b4
# ╠═e4076fb8-6d7a-4bfb-883d-25f452d935e0
# ╠═ea5a2bc1-9664-402c-a827-de3b96174605
# ╟─9b6781e0-7490-45dd-b807-4f49309eb8ca
# ╠═ba50a481-42ff-4ddf-b635-69452b180e7b
# ╠═31a9c31d-a466-4c61-aecd-5d673424fe54
# ╠═bd656734-acb8-4653-9fb8-684272bc2ce5
# ╠═94f79815-263c-4d42-8069-ad98c773db6e
# ╠═85a8e80c-d7f1-40f3-9003-03f0c21343d7
# ╠═74705326-077f-47c8-82ae-2d3c23fe853b
# ╠═4f9e9a52-9846-4307-aa7b-9cfc9583737f
# ╠═054cc22b-4595-47fb-b4b7-e04638bf77ed
# ╠═d7807df6-55a2-43dd-821d-1e476be084b3
# ╠═caf4a15e-6005-4d28-b76a-b0c519ec6f80
# ╟─e542a4d7-75b1-4b84-aaa0-ce5b8d5e7842
# ╠═23bcdc62-1c21-47b3-b8a3-f616ed779bd3
# ╠═ca1d0e3b-5b47-44a4-9ee0-f7583615908c
# ╠═fc5aaacc-72b1-41b1-9816-bd0ac47fff55
# ╠═8bbf2aa6-0804-4f18-b5e6-4b919635663e
# ╠═8a757f44-0ef3-4ed2-bf90-f9edbda8d102
# ╠═7eb7f06b-dae7-4006-8b2c-2ea7d2d03483
# ╠═45f1bb15-dd49-4fcf-bd16-5d0bfe939f8c
# ╠═23f21352-f175-414c-8f21-e6a27f73d634
# ╠═5f3a7a29-f879-4cc2-a2a1-23eefcb247b9
# ╠═32ace91f-f9e9-4a93-b951-6d0229611fda
# ╠═47f1b731-d934-48c5-ac29-a092c2b0dfc9
# ╠═4bc986df-5798-4928-8ac8-a3baf1767d08
# ╠═76a3fe79-9504-4f32-8f77-d1040fe9f968
# ╠═df2e12ef-ced9-4bd1-8d96-5212b705afa3
# ╠═c2b44dcf-cc5e-4630-b4c7-46fcb1725b66
# ╠═2d8f1d30-72de-4f64-bf3a-b79c66dfeee3
