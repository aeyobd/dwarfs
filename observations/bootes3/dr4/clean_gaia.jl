### A Pluto.jl notebook ###
# v1.0.4

using Markdown
using InteractiveUtils

# ╔═╡ 944a654e-d955-4ea8-94ab-8aa5b73f9ea6
import Pkg; Pkg.activate()

# ╔═╡ 3d9e96f5-7d9b-4f07-8ca8-6da1bf731e70
using Arya

# ╔═╡ 8cff9c1e-1a19-11f0-2dd6-7bddd47fe438
using PyFITS

# ╔═╡ 3b0e285e-cefd-42ff-8c0e-dbe71ef2b720
using CairoMakie

# ╔═╡ 6a1415e7-2cdc-4fe9-88cb-43563f2141f1
using PythonCall

# ╔═╡ 73596566-f0bf-4966-9e4b-a8d451ce307d
md"""
This notebook applies the quality cuts of MV2020a/b used in J+24 for Gaia DR4
"""

# ╔═╡ 061b5be8-fc49-4fc4-9c5d-239079740900
import TOML

# ╔═╡ 31e6bedf-b347-4c83-89f6-c5c1adc7b481
import LilGuys as lguys

# ╔═╡ fc5d2521-a45b-4cfb-ae11-d8df6d80c9e0
CairoMakie.activate!(type=:png)

# ╔═╡ 35bb192f-c085-4d4b-a469-41b122315bf6
md"""
# Inputs

This notebook depends on the adopted distance, the TRGB magnitude for Boo3
"""

# ╔═╡ 0653d025-c0e1-4b98-9701-f3db2f6ebe8d
galaxy = "bootes3"

# ╔═╡ bdc91b1f-b8a9-4150-b86a-00de4c25d519
dm = 18.43

# ╔═╡ af2128b0-0464-464e-b5ca-d10d4c9f3ccb
dm_err = 0.09

# ╔═╡ ccc18cbd-43b3-4d4e-a308-727561f81c30
md"""
Use padova v1.1 with M/H =-1.70 at 12Gyr.
"""

# ╔═╡ 6c512f14-93ac-468a-be8c-9479fcb3eca9
TRGB_min = -3.064 + dm

# ╔═╡ be251430-709c-4f0a-9590-f7c48f93834b
md"""
# Loading the data
"""

# ╔═╡ c3933f11-ec53-49b0-a7c6-fc34ed8ef5c6
df = read_fits("data/boo3_dr4_cstar-result.fits")

# ╔═╡ 9beeec68-ca34-49a8-8f5b-6be279bacd13
obs_props = TOML.parsefile(joinpath(ENV["DWARFS_ROOT"], "observations", galaxy, "observed_properties.toml"))

# ╔═╡ 99b983b2-c827-4d53-89d7-7ba7e465af83
md"""
# Constructing the Gaia filter
The filter is constructed of a few components: 
- No NANs

Note that:
- CPAR is NOT included unlike MV2020ab, as we incorporate this into the likelihood. 
"""

# ╔═╡ ba34ed2a-2a1c-494a-ba1a-8ce45b1d6a04
md"""
## NaN filter
"""

# ╔═╡ 7ffbdc53-5c3d-438c-8071-59e801590b6b
md"""
Remove nans in magnitudes and astrometry. Works exactly
"""

# ╔═╡ 1b1098fd-d7cc-437f-91d2-62c90fcd97e0
sum(ismissing.(df.phot_g_mean_mag))

# ╔═╡ 69e3c284-cc10-4941-a6bf-655f3cbe79b0
sum(ismissing.(df.phot_bp_mean_mag))

# ╔═╡ 9666b674-88c2-4466-b9ce-f19682368362
sum(ismissing.(df.phot_rp_mean_mag))

# ╔═╡ 0898688e-d627-4174-a01c-192d0e7b2158
sum(ismissing.(df.pmra))

# ╔═╡ ecbb1ee7-8ef6-4fc7-a612-c09d29a2aaed
sum(ismissing.(df.parallax))

# ╔═╡ 3eca57d2-3049-4f36-ad15-3219981629dd
F_NAN = .!(
	ismissing.(df.pmra) .| ismissing.(df.pmdec)
	.| ismissing.(df.phot_g_mean_mag) .| ismissing.(df.bp_rp)
)

# ╔═╡ 02836247-daef-4cd1-9fe9-e963a840132a
sum(.!F_NAN)

# ╔═╡ 2c344123-e54c-4a94-aa58-7eb9e305084e
md"""
## CPAR filter
"""

# ╔═╡ 4b086ff9-262e-400c-886c-37ea3cb2e2e8
π_zeropoint = df.tentative_parallax_bias

# ╔═╡ e5b4caaa-c6d0-49a9-8801-4701fa93be1f
hist(df.astrometric_gof_al, bins=LinRange(-1, 10, 100))

# ╔═╡ c049e7c6-e6e8-4c91-b563-e34545b6a71f
parallax = 1 / lguys.dm2kpc(dm)

# ╔═╡ 2da0de80-0409-4f5d-93d5-9757d64c233c
π_galaxy = parallax

# ╔═╡ cfe395e1-ed32-4435-bedf-7d25a443762a
parallax_err = parallax .*  dm_err .* log(10)

# ╔═╡ 874cf235-809f-43e4-9d3c-b7b9311d1d54
π_galaxy_err = parallax_err

# ╔═╡ 1cef7e19-53ab-4c8e-9613-113e86925b10
n_sigma_pi = (df.parallax .- π_galaxy .- π_zeropoint) ./ sqrt.(π_galaxy_err .^2 .+ df.parallax_error .^ 2)

# ╔═╡ 05c56974-6a0c-4d90-a903-7156b7fae3fe
F_parallax =  (
	abs.(n_sigma_pi) .< 3
) .| (ismissing.(df.parallax))

# ╔═╡ 1f6d3e45-b7e0-4b6f-915a-27fbb4a30ff5
md"""
## Grid filter
"""

# ╔═╡ 3a4be7ce-0647-4729-819c-09fa499054b0
cmd_cuts = Dict(
    :G_max => 21,
    :G_min => TRGB_min .- 5*dm_err,
    :bp_rp_min => -0.5,
    :bp_rp_max => 2.5
)

# ╔═╡ 2f3fbd8e-96c4-40e1-91c0-d9e3bd9f2e1a
flag_pm = (abs.(df.pmra) .< 10) .& (abs.(df.pmdec) .< 10) .&
	.!ismissing.(df.pmra) .& .!ismissing.(df.pmdec)

# ╔═╡ 63fde46a-2fcb-4e14-8a6a-0d61e4339679
md"""
# Dustmap
"""

# ╔═╡ 55bd8a2a-73c6-41fa-ba3a-857cf9c7327c
dustmaps = pyimport("dustmaps.sfd")

# ╔═╡ 34a183a1-e2d9-487f-83e4-cf539f102aac
dustmap = dustmaps.SFDQuery()

# ╔═╡ 478e5197-8969-4f59-a961-022de16c5e0a
SkyCoord = pyimport("astropy.coordinates").SkyCoord

# ╔═╡ 49168719-8a5b-4e14-8566-dff652abedcd
icrss = SkyCoord(df.ra, df.dec, unit="degree", frame="icrs")

# ╔═╡ eab76e65-3c36-42ae-8d16-71783f217f70
ebv = pyconvert(Vector, dustmap(icrss))

# ╔═╡ e47d4fbd-e036-4838-abc0-400a118faa61
A0=3.1*ebv

# ╔═╡ b9c1e18b-af99-4f49-ac56-51cdeb909106
[0.996898797497605	-0.151094627275088	0.00811617845966533	0.00112388078578777	-0.0363954139970322	0.00130039018650358	-1.86964650912223E-05	0.0101370461019502	-0.000626857658939816	-0.00022281792408866] |> vec

# ╔═╡ 6bd15171-fd79-4acc-a1be-e1c4b6c13f2d
Ag, Ab, Ar = let
	cg=[0.996898797497605	-0.151094627275088	0.00811617845966533	0.00112388078578777	-0.0363954139970322	0.00130039018650358	-1.86964650912223E-05	0.0101370461019502	-0.000626857658939816	-0.00022281792408866] |> vec
	
	cb=[1.15588695424893	-0.0847034443494809	-0.0299568774254392	0.0136453881270554	-0.0224302212705318	0.000845604831344987	-1.40405387422941E-05	0.00704640717690994	-0.000584177059485871	-0.000162600404315635] |> vec
	
	cr= [0.661617310222284	-0.0177305774130661	-0.00149216519867709	-0.0012617107464187	-0.00698893222373617	5.96121926238673E-05	1.20439040076972E-06	0.000130762479473564	0.000186623080546118	7.04484751088209E-06] |> vec

	x = df.bp_rp
	terms = hcat(ones(length(df.ra)), 
				 x, x .^2., x .^3., 
				 A0, A0 .^2., A0 .^ 3,
				 A0 .* x, A0 .* x.^2, A0 .^2 .* x)

	kg = terms * (cg)
	kb =  terms * cb
	kr = terms * cr

	A0 = ifelse.(ismissing.(A0), NaN, A0)
	A0 .*kg, A0 .*kb, A0 .*kr
end

# ╔═╡ 46118ebf-6537-4611-8703-cde3aeacc8ed
flag_cmd = (TRGB_min .- 5*dm_err  .< df.phot_g_mean_mag .- Ag) .& (df.phot_g_mean_mag .- Ag .< 22 ) .&
	(-0.5   .< df.bp_rp .- Ab .+ Ar .< 2.5  ) .& 
	.!ismissing(df.phot_g_mean_mag) .& .!ismissing.(df.bp_rp)

# ╔═╡ dd5d1b18-d37d-4c30-acbf-eae5078014c9
F_ingrid = (flag_cmd .& flag_pm)

# ╔═╡ 32bd4cff-79f8-4b35-8b54-687533ca6725
@assert sum(ismissing.(F_ingrid)) == 0

# ╔═╡ fcf14f68-fbeb-4ca4-86d6-18fef427cda8
sum(F_ingrid)

# ╔═╡ 787241a9-861b-4b71-ae22-fb8d637b96c0
hist(filter(x->!ismissing(x), Ag))

# ╔═╡ da7e92d8-4182-4656-ab45-5efda19ea0ff
Ag_old, Ab_old, Ar_old = let
	cg=[0.9761, -0.1704, 0.0086, 0.0011, -0.0438, 0.0013, 0.0099]
	cb=[1.1517, -0.0871, -0.0333, 0.0173, -0.0230, 0.0006, 0.0043]
	cr=[0.6104, -0.0170, -0.0026, -0.0017, -0.0078, 0.00005, 0.0006]
	terms = hcat(ones(length(df.ra)), df.bp_rp, (df.bp_rp) .^2.,(df.bp_rp) .^3., A0, A0 .^2., (df.bp_rp) .*A0)

	kg = terms * (cg)
	kb =  terms * cb
	kr = terms * cr

	A0 = ifelse.(ismissing.(A0), NaN, A0)
	A0 .*kg, A0 .*kb, A0 .*kr
end

# ╔═╡ 7d1eb898-e5d8-4b6e-90fb-75878866adeb
ext = (Ab .- Ar)

# ╔═╡ c4c77966-fb32-44c5-ac09-3499678b902f
scatter(Ag, Ag_old ./ Ag, 
        markersize=1, alpha=0.1,
       axis = (;
              limits = (0, 0.1, 0, 2)))

# ╔═╡ c0445d2a-ec18-4d07-9d43-b7189aa6fe6e
scatter(Ar, Ar_old ./ Ar, markersize=1, alpha=0.1,
       axis = (;
              limits = (0, 0.1, 0, 2)))

# ╔═╡ 5a536afa-faac-41cc-821b-c2ca8a47f6fa
scatter(Ab, Ab ./ Ab_old, markersize=1, alpha=0.1,
       axis = (;
              limits = (0, 0.1, 0, 2)))

# ╔═╡ 4a2d9b89-7913-4539-a18c-481620d8eee2
hist(Ab .- Ar, bins=LinRange(-0.05, 0.1, 100))

# ╔═╡ 80491f2c-55bc-49a6-a312-883192e0303e
k_filt = .!ismissing.(Ab .- Ar)

# ╔═╡ 1bb6e702-d186-4231-bcdb-84d3d4c30246
let
	fig = Figure()
	ax = Axis(fig[1,1], 
			  xlabel = L"ra", 
			  ylabel = L"dec",
		aspect=DataAspect()
			 )
	
	
	p = scatter!(df.ra[k_filt], df.dec[k_filt], color=Float64.((Ab .- Ar)[k_filt]), 
				colorrange=(0, 0.05), markersize=1)

	Colorbar(fig[1,2], p, label="ABP-ARP")

	Makie.save("dustmap_$galaxy.pdf", fig)
	fig
end

# ╔═╡ 04b6aa5c-5a60-4de6-a59b-c584e8eed6ba
BP = df.phot_bp_mean_mag .- Ab

# ╔═╡ a13e4a12-35a8-44da-802c-8259518be133
RP = df.phot_rp_mean_mag .- Ar

# ╔═╡ 51b5cdc1-0a14-407b-bfaa-ac912e6f0010
GP = df.phot_g_mean_mag .- Ag

# ╔═╡ 0aeff51d-ce79-40d3-ad17-c1e5afc18d60
md"""
# Flux excess
"""

# ╔═╡ b91e8566-ce3a-458c-9a8e-0ef440ef177d
md"""
Hacked together from documentation.
The c_star is the Riello+2021-like corrected flux excess factor. The coefficients for c-star_sigma come from the Gaia Bottom of the Main Sequence Paper (unpublished) which are included in the Gaia documentation.

We likely need to reach out to the Evans+2026 (expected) gaia paper authors to determine what is appropriate here.

"""

# ╔═╡ 3fd9ba8a-5a40-4b2c-ae90-6434ddba7e05
c_star_sigma = @. 3.16899491e-03 + 1.30965721e-25 * df.phot_g_mean_mag^1.84601456e+01
	

# ╔═╡ a04d229c-5001-44ff-991e-99804fbd3a06
flag_excess = @. df.c_star .< 3c_star_sigma

# ╔═╡ b8b32430-7ced-4349-9093-f08545d87043
F_fluxexcess = flag_excess .& .!ismissing.(flag_excess) .& .!df.unreliable_g_photometry

# ╔═╡ 27cced0c-9f2b-443b-ab5d-e43bf349bce2
md"""
# RUWE filter
"""

# ╔═╡ 13cc34a7-8025-4acb-83b2-f38799a05a2c
md"""
Works exactly
"""

# ╔═╡ 6dddbddc-d080-46ef-91a4-3670eadaa8f8
F_astrom = .!ismissing.(df.astrometric_gof_al) .& (df.astrometric_gof_al .< 3) .& .!df.unreliable_astrometry

# ╔═╡ b675f57a-cb1a-40ab-a5de-7581b4284adc
sum(.!F_astrom)

# ╔═╡ ef5b90c6-1526-46ce-9ed5-8bcd224b63c2
hist(df.astrometric_gof_al, bins=LinRange(-5, 10, 100))

# ╔═╡ 8515cbfb-1385-40f6-a53a-36183be38375
md"""
# Total
"""

# ╔═╡ ead04430-df91-42f2-9a66-9e47563411db
md"""
Combination of all filters, positive satellite CMD likelihood, and within 2 arcmin.
"""

# ╔═╡ 4b12c940-5202-4903-9b5b-7598b11e4726
md"""
Also includes nonzero satellite likelihood terms and requires distance to be less than field apeture.
"""

# ╔═╡ f35de603-cf15-4a1b-9c00-f4c70308af60
F_BEST = @. F_NAN * F_fluxexcess .* F_ingrid .* F_astrom

# ╔═╡ 62fafedb-ecdb-486a-9a87-a9870d579e33
df_good = let
    df1 = copy(df[F_BEST, :])
    df1[:, :Ag] = Ag[F_BEST]
    df1[:, :Ab] = Ab[F_BEST]
    df1[:, :Ar] = Ar[F_BEST]
    df1[:, :bp_rp] .-= (Ab .- Ar)[F_BEST]
    df1[:, :G] = df1.phot_g_mean_mag .- Ag[F_BEST]

    df1
end

# ╔═╡ 59aad6a7-a40c-4907-9392-9cbaa5ecef80
hist(df_good.phot_g_mean_mag, bins=100)

# ╔═╡ 3eeaac4b-d08a-4154-a9c9-94237bf19a7f
hist(df_good.parallax, bins=100)

# ╔═╡ bc7781cc-a73a-4923-abb9-a49924da2f2d
hist(df_good.parallax_over_error, bins=LinRange(-5, 5, 100))

# ╔═╡ 7d3f7f6a-2248-4752-a1be-752757c5eb8e
hist(df_good.bp_rp)

# ╔═╡ 5ca47735-5510-4a5b-a120-dd00b8224bc4
hist(df_good.pmra_error)

# ╔═╡ 88d2efec-412e-4d71-915d-c438cc8dead5
write_fits("./data/boo3_gaia_dr4_good.fits", df_good, overwrite=true)

# ╔═╡ Cell order:
# ╠═73596566-f0bf-4966-9e4b-a8d451ce307d
# ╠═944a654e-d955-4ea8-94ab-8aa5b73f9ea6
# ╠═3d9e96f5-7d9b-4f07-8ca8-6da1bf731e70
# ╠═8cff9c1e-1a19-11f0-2dd6-7bddd47fe438
# ╠═3b0e285e-cefd-42ff-8c0e-dbe71ef2b720
# ╠═061b5be8-fc49-4fc4-9c5d-239079740900
# ╠═31e6bedf-b347-4c83-89f6-c5c1adc7b481
# ╠═fc5d2521-a45b-4cfb-ae11-d8df6d80c9e0
# ╠═35bb192f-c085-4d4b-a469-41b122315bf6
# ╠═0653d025-c0e1-4b98-9701-f3db2f6ebe8d
# ╠═bdc91b1f-b8a9-4150-b86a-00de4c25d519
# ╠═af2128b0-0464-464e-b5ca-d10d4c9f3ccb
# ╠═ccc18cbd-43b3-4d4e-a308-727561f81c30
# ╠═6c512f14-93ac-468a-be8c-9479fcb3eca9
# ╠═be251430-709c-4f0a-9590-f7c48f93834b
# ╠═c3933f11-ec53-49b0-a7c6-fc34ed8ef5c6
# ╠═9beeec68-ca34-49a8-8f5b-6be279bacd13
# ╟─99b983b2-c827-4d53-89d7-7ba7e465af83
# ╟─ba34ed2a-2a1c-494a-ba1a-8ce45b1d6a04
# ╟─7ffbdc53-5c3d-438c-8071-59e801590b6b
# ╠═1b1098fd-d7cc-437f-91d2-62c90fcd97e0
# ╠═69e3c284-cc10-4941-a6bf-655f3cbe79b0
# ╠═9666b674-88c2-4466-b9ce-f19682368362
# ╠═0898688e-d627-4174-a01c-192d0e7b2158
# ╠═ecbb1ee7-8ef6-4fc7-a612-c09d29a2aaed
# ╠═3eca57d2-3049-4f36-ad15-3219981629dd
# ╠═02836247-daef-4cd1-9fe9-e963a840132a
# ╟─2c344123-e54c-4a94-aa58-7eb9e305084e
# ╠═4b086ff9-262e-400c-886c-37ea3cb2e2e8
# ╠═e5b4caaa-c6d0-49a9-8801-4701fa93be1f
# ╠═2da0de80-0409-4f5d-93d5-9757d64c233c
# ╠═874cf235-809f-43e4-9d3c-b7b9311d1d54
# ╠═1cef7e19-53ab-4c8e-9613-113e86925b10
# ╠═05c56974-6a0c-4d90-a903-7156b7fae3fe
# ╠═c049e7c6-e6e8-4c91-b563-e34545b6a71f
# ╠═cfe395e1-ed32-4435-bedf-7d25a443762a
# ╠═1f6d3e45-b7e0-4b6f-915a-27fbb4a30ff5
# ╠═3a4be7ce-0647-4729-819c-09fa499054b0
# ╠═2f3fbd8e-96c4-40e1-91c0-d9e3bd9f2e1a
# ╠═46118ebf-6537-4611-8703-cde3aeacc8ed
# ╠═dd5d1b18-d37d-4c30-acbf-eae5078014c9
# ╠═32bd4cff-79f8-4b35-8b54-687533ca6725
# ╠═fcf14f68-fbeb-4ca4-86d6-18fef427cda8
# ╠═63fde46a-2fcb-4e14-8a6a-0d61e4339679
# ╠═787241a9-861b-4b71-ae22-fb8d637b96c0
# ╠═6a1415e7-2cdc-4fe9-88cb-43563f2141f1
# ╠═55bd8a2a-73c6-41fa-ba3a-857cf9c7327c
# ╠═34a183a1-e2d9-487f-83e4-cf539f102aac
# ╠═478e5197-8969-4f59-a961-022de16c5e0a
# ╠═49168719-8a5b-4e14-8566-dff652abedcd
# ╠═eab76e65-3c36-42ae-8d16-71783f217f70
# ╠═e47d4fbd-e036-4838-abc0-400a118faa61
# ╠═b9c1e18b-af99-4f49-ac56-51cdeb909106
# ╠═6bd15171-fd79-4acc-a1be-e1c4b6c13f2d
# ╠═da7e92d8-4182-4656-ab45-5efda19ea0ff
# ╠═7d1eb898-e5d8-4b6e-90fb-75878866adeb
# ╠═c4c77966-fb32-44c5-ac09-3499678b902f
# ╠═c0445d2a-ec18-4d07-9d43-b7189aa6fe6e
# ╠═5a536afa-faac-41cc-821b-c2ca8a47f6fa
# ╠═1bb6e702-d186-4231-bcdb-84d3d4c30246
# ╠═4a2d9b89-7913-4539-a18c-481620d8eee2
# ╠═80491f2c-55bc-49a6-a312-883192e0303e
# ╠═04b6aa5c-5a60-4de6-a59b-c584e8eed6ba
# ╠═a13e4a12-35a8-44da-802c-8259518be133
# ╠═51b5cdc1-0a14-407b-bfaa-ac912e6f0010
# ╟─0aeff51d-ce79-40d3-ad17-c1e5afc18d60
# ╠═b91e8566-ce3a-458c-9a8e-0ef440ef177d
# ╠═3fd9ba8a-5a40-4b2c-ae90-6434ddba7e05
# ╠═a04d229c-5001-44ff-991e-99804fbd3a06
# ╠═b8b32430-7ced-4349-9093-f08545d87043
# ╟─27cced0c-9f2b-443b-ab5d-e43bf349bce2
# ╠═13cc34a7-8025-4acb-83b2-f38799a05a2c
# ╠═6dddbddc-d080-46ef-91a4-3670eadaa8f8
# ╠═b675f57a-cb1a-40ab-a5de-7581b4284adc
# ╠═ef5b90c6-1526-46ce-9ed5-8bcd224b63c2
# ╟─8515cbfb-1385-40f6-a53a-36183be38375
# ╟─ead04430-df91-42f2-9a66-9e47563411db
# ╟─4b12c940-5202-4903-9b5b-7598b11e4726
# ╠═f35de603-cf15-4a1b-9c00-f4c70308af60
# ╠═62fafedb-ecdb-486a-9a87-a9870d579e33
# ╠═59aad6a7-a40c-4907-9392-9cbaa5ecef80
# ╠═3eeaac4b-d08a-4154-a9c9-94237bf19a7f
# ╠═bc7781cc-a73a-4923-abb9-a49924da2f2d
# ╠═7d3f7f6a-2248-4752-a1be-752757c5eb8e
# ╠═5ca47735-5510-4a5b-a120-dd00b8224bc4
# ╠═88d2efec-412e-4d71-915d-c438cc8dead5
