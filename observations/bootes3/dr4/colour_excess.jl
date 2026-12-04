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

# ╔═╡ 7aa0686e-59e8-40ef-980f-19892ddaf802
module SigmaClip

using Statistics

export sigma_clip, sigma_clipped_stats


# A value takes part in the statistics if it is not `missing` and, for
# numbers, finite (so NaN and ±Inf are rejected up front).
_isvalid(v) = !ismissing(v) && (v isa Number ? isfinite(v) : true)

function _initial_mask(x, mask)
    keep = BitArray(undef, size(x))
    for (k, i) in zip(eachindex(keep), eachindex(x))
        keep[k] = _isvalid(x[i])
    end
    if mask !== nothing
        size(mask) == size(x) ||
            throw(DimensionMismatch("mask has size $(size(mask)), data has size $(size(x))"))
        # user mask: `true` means "exclude this value"
        keep .&= .!mask
    end
    return keep
end

# Collect the kept values; the comprehension narrows away `Missing` from the eltype.
_kept(x, keep) = [x[i] for (k, i) in zip(eachindex(keep), eachindex(x)) if keep[k]]

# Core 1-D/whole-array clipping. Returns a BitArray, `true` = value kept.
function _clip(x::AbstractArray, mask; lower, upper, maxiters, cenfunc, stdfunc)
    keep = _initial_mask(x, mask)
    nkept = count(keep)
    iter = 0
    while (maxiters === nothing || iter < maxiters) && nkept > 1
        vals = _kept(x, keep)
        c = cenfunc(vals)
        s = stdfunc(vals)
        (isfinite(s) && s > zero(s)) || break
        lo = c - lower * s
        hi = c + upper * s
        for (k, i) in zip(eachindex(keep), eachindex(x))
            @inbounds keep[k] && (keep[k] = lo <= x[i] <= hi)
        end
        iter += 1
        n = count(keep)
        n == nkept && break      # converged: nothing new rejected
        nkept = n
    end
    return keep
end

"""
    sigma_clip(x; nsigma=3, lower=nsigma, upper=nsigma, maxiters=5,
               cenfunc=median, stdfunc=std, mask=nothing, dims=nothing) -> BitArray

Iteratively reject outliers from `x`. Each iteration computes a centre
`c = cenfunc(kept)` and spread `s = stdfunc(kept)` from the values still kept, and
rejects any value outside `[c - lower*s, c + upper*s]`. Stops after `maxiters`
iterations (`nothing` = until convergence) or as soon as nothing new is rejected.

Returns a `BitArray` the same size as `x` where `true` marks values that were **kept**.

- `missing`, `NaN` and `±Inf` are always rejected.
- `mask`: optional `AbstractArray{Bool}`, `true` = exclude this value from the start.
- `dims`: if given, clip independently along those dimensions (e.g. `dims=1`
  clips each column separately); otherwise the whole array is clipped as one sample.
- `cenfunc` / `stdfunc` can be any function of a vector, e.g. `mean`, `mad_std`, or
  `v -> std(v; corrected=false)` to match astropy's default (ddof=0).

Works for any element type supporting the arithmetic and comparisons used,
including integers, floats, and unit-carrying numbers.
"""
function sigma_clip(x::AbstractArray;
                    nsigma::Real = 3,
                    lower::Real = nsigma,
                    upper::Real = nsigma,
                    maxiters::Union{Integer,Nothing} = 5,
                    cenfunc = median,
                    stdfunc = std,
                    mask::Union{Nothing,AbstractArray{Bool}} = nothing,
                    dims = nothing)
    kw = (; lower, upper, maxiters, cenfunc, stdfunc)
    dims === nothing && return _clip(x, mask; kw...)

    # Clip slice by slice: mapslices over the linear indices hands us each slice's
    # indices, which we use to view both the data and the mask.
    keep = falses(size(x))
    li = LinearIndices(x)
    xs = vec(x)  # linear-indexable copy-free view for most arrays
    ms = mask === nothing ? nothing : vec(mask)
    mapslices(li; dims) do idx
        idx = vec(idx)
        keep[idx] = _clip(view(xs, idx), ms === nothing ? nothing : view(ms, idx); kw...)
        0
    end
    return keep
end

function _stats(vals)
    if isempty(vals)
        T = float(nonmissingtype(eltype(vals)))
        nan = T <: AbstractFloat ? T(NaN) : NaN
        return (mean = nan, median = nan, std = nan, n = 0)
    end
    return (mean = mean(vals), median = median(vals), std = std(vals), n = length(vals))
end

"""
    sigma_clipped_stats(x; dims=nothing, kwargs...) -> NamedTuple

Sigma-clip `x` (see [`sigma_clip`](@ref) for keyword arguments) and return
`(mean, median, std, n)` of the values that survived, where `n` is the number kept.
`std` here is always the sample standard deviation of the survivors; the `stdfunc`
keyword only controls the spread used for clipping.

With `dims`, each field is an array with the reduced dimensions set to length 1,
like `mean(x; dims)`. If every value in a sample is rejected, its stats are `NaN`
and `n` is 0.
"""
function sigma_clipped_stats(x::AbstractArray; dims = nothing, kwargs...)
    keep = sigma_clip(x; dims, kwargs...)
    dims === nothing && return _stats(_kept(x, keep))

    li = LinearIndices(x)
    xs, ks = vec(x), vec(keep)
    per_slice = mapslices(li; dims) do idx
        idx = vec(idx)
        Ref(_stats(_kept(view(xs, idx), view(ks, idx))))
    end
    s = getindex.(per_slice)
    return (mean = getfield.(s, :mean), median = getfield.(s, :median),
            std = getfield.(s, :std), n = getfield.(s, :n))
end

end # module

# ╔═╡ 73596566-f0bf-4966-9e4b-a8d451ce307d
md"""
This notebook investigates the Colour excess factor in the field of Bootes 3 and estimates a reasonable limit for the distribution
"""

# ╔═╡ 061b5be8-fc49-4fc4-9c5d-239079740900
import TOML

# ╔═╡ 31e6bedf-b347-4c83-89f6-c5c1adc7b481
import LilGuys as lguys

# ╔═╡ fc5d2521-a45b-4cfb-ae11-d8df6d80c9e0
CairoMakie.activate!(type=:png)

# ╔═╡ be251430-709c-4f0a-9590-f7c48f93834b
md"""
# Loading the data
"""

# ╔═╡ c3933f11-ec53-49b0-a7c6-fc34ed8ef5c6
df = read_fits("data/boo3_dr4_cstar-result.fits")

# ╔═╡ dc5ea085-5bd5-491b-ab18-61d6c148cebf
df_dr3 = read_fits("../data/j24_1c.fits")

# ╔═╡ 0aeff51d-ce79-40d3-ad17-c1e5afc18d60
md"""
# Flux excess
"""

# ╔═╡ b91e8566-ce3a-458c-9a8e-0ef440ef177d
md"""
Works excatly. Riello 2021.
"""

# ╔═╡ d9b556f4-c0c5-4866-b8af-759d34799615
flux_excess = (df.phot_bp_mean_flux .+ df.phot_rp_mean_flux) ./ df.phot_g_mean_flux

# ╔═╡ 6c4b0d0d-dab0-48c6-9c94-5b566fde6cd4
function flux_correction(x)
	if x === missing
		return NaN
	end
	if x < 0.5
		return 1.154360 + 0.033772*x + 0.032277*x^2
	elseif x < 4.0
		return 1.162004 + 0.011464*x + 0.049255*x^2 + -0.005879x^3
	else
		return 1.057572 + 0.140537*x
	end
end

# ╔═╡ c4f01609-86dd-4920-bb5b-5e2e8650d474
c_star_dr3 = flux_excess .- flux_correction.(df.bp_rp)

# ╔═╡ 3603d904-5742-43ad-a7d3-c6783edc8947
c_star_dr3_dr3 = df_dr3.phot_bp_rp_excess_factor .- flux_correction.(df_dr3.bp_rp)

# ╔═╡ a66927a5-957f-4af3-92dd-5bafee629917
let
    fig = Figure()
    ax = Axis(
        fig[1,1], 
        limits=(-0.5, 3, -0.1, 0.11),
        xlabel = "BP - RP (mag)", 
        ylabel = "C*",
    )
    
    scatter!(df.bp_rp, df.c_star, markersize=1, alpha=0.01)
    hlines!(0)

    fig
end

# ╔═╡ f8700372-4f76-4c60-bbd6-0f3e89fc2271
let
    fig = Figure()
    ax = Axis(
        fig[1,1], 
        limits=(-0.5, 3, -0.1, 0.11),
        xlabel = "BP - RP (mag)", 
        ylabel = "C*",
    )
    
    scatter!(df_dr3.bp_rp, c_star_dr3_dr3, markersize=1, alpha=0.01)
    hlines!(0)

    fig
end

# ╔═╡ bbce942f-75dc-44da-8c5c-ac0a12ddff3b
md"""
The above plot demonstrates that the locus of the C* is nearly zero across a range of colours, and is thus suitable for our analysis. 
"""

# ╔═╡ acf70ea8-7d1b-46cc-8ec8-c82c682e4dc5
let
    fig = Figure()
    ax = Axis(
        fig[1,1],
        xlabel = "C*",
    )

    hist!(df.c_star, bins=LinRange(-0.2, 1, 100))

    fig
end

# ╔═╡ 74935aef-91af-4ecb-a06e-9c9785619eff
let
    fig = Figure()
    ax = Axis(
        fig[1,1], 
        xlabel = "C Gaia DR3",
        ylabel = "C Gaia DR4",
        aspect = DataAspect(),
        limits = (-0.5, 1.5, -0.5, 1.5)
    )
    
    scatter!(c_star_dr3, df.c_star, markersize=1, alpha=0.1)

    fig
end

# ╔═╡ a04d229c-5001-44ff-991e-99804fbd3a06
sigma_star_dr3 = @. ( 0.0059898 + 8.817481e-12 * df.phot_g_mean_mag .^ 7.618399)

# ╔═╡ b0c4ef66-c5e3-43a9-8975-327db6050e69
mag_bins = 10:0.1:22

# ╔═╡ 3e09f624-5b3c-4eb0-9217-307a932fe114
begin
    binned_stats = []
    binned_stats_dr3 = []
    
    for idx in 1:length(mag_bins) - 1
        filt = df.phot_g_mean_mag .>= mag_bins[idx]
        filt .&= df.phot_g_mean_mag .< mag_bins[idx+1]
        stats = SigmaClip.sigma_clipped_stats(df.c_star[filt])
        push!(binned_stats, stats)

    
        filt = .!ismissing.(df_dr3.phot_g_mean_mag)
            
        filt .&= df_dr3.phot_g_mean_mag .>= mag_bins[idx]
        filt .&= df_dr3.phot_g_mean_mag .< mag_bins[idx+1]
        # filt .&= .!ismissing.(c_star_dr3_dr3)
        stats = SigmaClip.sigma_clipped_stats(c_star_dr3_dr3[filt])
        push!(binned_stats_dr3, stats)

    end


end

# ╔═╡ e177dc56-2e80-4dfb-9942-8fa161f5fa0d
let
    fig = Figure()
    ax = Axis(fig[1,1], 
             xlabel = "G mag",
             ylabel = "C*",
              limits = (14, 22, -0.1, 0.5),
             )

    
    scatter!(df.phot_g_mean_mag, df.c_star, markersize=1, alpha=0.3)
    
    scatter!(df.phot_g_mean_mag, sigma_star_dr3, markersize=1, alpha=0.3)

    x = midpoints(mag_bins)
    y = [x.median for x in binned_stats]

    yerr = [x.std for x in binned_stats]
    scatter!(x, y)
    scatter!(x, y .+ yerr)

    fig
end

# ╔═╡ 06b1db4b-239e-476b-81ef-0a30edfbb4d4
let
    fig = Figure()
    ax = Axis(fig[1,1], 
             xlabel = "G mag",
             ylabel = "C*",
              limits = (14, 22, -0.1, 0.5),
             )

    
    scatter!(df_dr3.phot_g_mean_mag, c_star_dr3_dr3, markersize=1, alpha=0.3)
    
    scatter!(df.phot_g_mean_mag, sigma_star_dr3, markersize=1, alpha=0.3)

    x = midpoints(mag_bins)
    y = [x.median for x in binned_stats_dr3]

    yerr = [x.std for x in binned_stats_dr3]
    scatter!(x, y)
    scatter!(x, y .+ yerr)

    fig
end

# ╔═╡ d909beac-8c99-42e2-9a7c-34b07f111f13
c_star_sigma = @. 3.16899491e-03 + 1.30965721e-25 * df.phot_g_mean_mag^1.84601456e+01
	# from Eq. 25.13 in Gaia DR4 documentation

# ╔═╡ b8c99d60-036c-4080-9409-7680f7d71cfe
let
    f = scatter(df.phot_g_mean_mag, c_star_sigma)
    
    scatter!(df.phot_g_mean_mag, 3 *( 0.0059898 .+ 8.817481e-12 * df.phot_g_mean_mag .^ 7.618399))

    f
end

# ╔═╡ Cell order:
# ╠═73596566-f0bf-4966-9e4b-a8d451ce307d
# ╠═944a654e-d955-4ea8-94ab-8aa5b73f9ea6
# ╠═3d9e96f5-7d9b-4f07-8ca8-6da1bf731e70
# ╠═8cff9c1e-1a19-11f0-2dd6-7bddd47fe438
# ╠═3b0e285e-cefd-42ff-8c0e-dbe71ef2b720
# ╠═061b5be8-fc49-4fc4-9c5d-239079740900
# ╠═31e6bedf-b347-4c83-89f6-c5c1adc7b481
# ╠═fc5d2521-a45b-4cfb-ae11-d8df6d80c9e0
# ╠═be251430-709c-4f0a-9590-f7c48f93834b
# ╠═c3933f11-ec53-49b0-a7c6-fc34ed8ef5c6
# ╠═dc5ea085-5bd5-491b-ab18-61d6c148cebf
# ╟─0aeff51d-ce79-40d3-ad17-c1e5afc18d60
# ╠═b91e8566-ce3a-458c-9a8e-0ef440ef177d
# ╠═d9b556f4-c0c5-4866-b8af-759d34799615
# ╠═6c4b0d0d-dab0-48c6-9c94-5b566fde6cd4
# ╠═c4f01609-86dd-4920-bb5b-5e2e8650d474
# ╠═3603d904-5742-43ad-a7d3-c6783edc8947
# ╠═a66927a5-957f-4af3-92dd-5bafee629917
# ╠═f8700372-4f76-4c60-bbd6-0f3e89fc2271
# ╠═bbce942f-75dc-44da-8c5c-ac0a12ddff3b
# ╠═acf70ea8-7d1b-46cc-8ec8-c82c682e4dc5
# ╠═74935aef-91af-4ecb-a06e-9c9785619eff
# ╠═a04d229c-5001-44ff-991e-99804fbd3a06
# ╠═e177dc56-2e80-4dfb-9942-8fa161f5fa0d
# ╠═06b1db4b-239e-476b-81ef-0a30edfbb4d4
# ╠═b0c4ef66-c5e3-43a9-8975-327db6050e69
# ╠═7aa0686e-59e8-40ef-980f-19892ddaf802
# ╠═3e09f624-5b3c-4eb0-9217-307a932fe114
# ╠═d909beac-8c99-42e2-9a7c-34b07f111f13
# ╠═b8c99d60-036c-4080-9409-7680f7d71cfe
