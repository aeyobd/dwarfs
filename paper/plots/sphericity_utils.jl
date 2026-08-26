import LinearAlgebra: eigvals, eigen, norm, normalize, ⋅, ×
using LilGuys

function moments(snap)
	m = snap.weights
	x = snap.positions .- snap.x_cen
	return moments(x, m)
end


function moments(x, m)
	I = (m' .* x ./ (radii(x) .^ 2)') * x'

	return I ./ sum(m)

end


function moments(x, m, r)
	I = (m' .* x ./ (r .^ 2)') * x'

	return I ./ sum(m)

end

function ellipticity(args...)
	λs = iterate_eigen(args...)
	return 1 - sqrt(minimum(λs) / maximum(λs))
end


function iterate_eigen(snap)
	I = moments(snap)
	λs_new, A = eigen(I)

	λs_old = zeros(3)
	
	for i in 1:100
		# transform to rotated coordinates
		A_inv = inv(A)
		xp =  A_inv * (snap.positions .- snap.x_cen)
		q, p, _ = sqrt.(λs_new ./ λs_new[3])
		r = radii(xp ./ [q, p, 1])
		
		I = moments((snap.positions .- snap.x_cen), snap.weights, r)

		# printing diags
		println("iter $i")
		println("basis = ", round.(A, digits=2))
		println("p, q = ", p, "\t", q)
		println("λ = ", round.(λs_new, digits=3))

		
		λs_old = copy(λs_new)
		λs_new, A = eigen(I)

		if radii(log10.(λs_old ./ λs_new)) < 0.0001
			break
		end
	end

	return λs_new
end
