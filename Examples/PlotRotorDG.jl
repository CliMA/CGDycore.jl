# usage: julia --project Examples/PlotRotorDG.jl <state.bin> <out prefix> [title]
# x-z sections of u, w, theta and the TKE e of the DG rotor run (Jobs/NHCart/DG/RotorCartDG) along
# the first y row of nodes. <state.bin> is serialize(Array(U)) of the final state, <state.bin>.X is
# serialize((Array(Metric.X), Array(DG.Glob))).
using Serialization, Plots
gr()
U = deserialize(ARGS[1])
X, Glob = deserialize(ARGS[1] * ".X")
out = ARGS[2]
ttl = length(ARGS) >= 3 ? ARGS[3] : ""
nQ, M, _, nz, NF = size(X)
y0 = minimum(X[:, :, 2, :, :])
# columns: x -> list of (z, values)
cols = Dict{Float64,Vector{NTuple{5,Float64}}}()
for IF in 1:NF, ID in 1:nQ
  abs(X[ID, 1, 2, 1, IF] - y0) < 1e-3 || continue
  ind = Glob[ID, IF]
  x = round(Float64(X[ID, 1, 1, 1, IF]), digits = 1)
  v = get!(cols, x, NTuple{5,Float64}[])
  for Iz in 1:nz, K in 1:M
    rho = U[K, Iz, ind, 1]
    push!(v, (X[ID, K, 3, Iz, IF], U[K, Iz, ind, 2] / rho, U[K, Iz, ind, 4] / rho,
      U[K, Iz, ind, 5] / rho, U[K, Iz, ind, 6] / rho))
  end
end
xs = sort(collect(keys(cols)))
xmin, xmax, ztop = -30.0e3, 50.0e3, 8.0e3
xs = filter(x -> xmin <= x <= xmax, xs)
zr = collect(range(0, ztop, length = 321))
F = [fill(NaN, length(zr), length(xs)) for _ in 1:4]
for (j, x) in enumerate(xs)
  v = sort(cols[x], by = first)
  zc = first.(v)
  for (i, z) in enumerate(zr)
    z < zc[1] && continue
    k = searchsortedlast(zc, z)
    k >= length(zc) && continue
    t = zc[k+1] > zc[k] ? (z - zc[k]) / (zc[k+1] - zc[k]) : 0.0
    for f in 1:4
      F[f][i, j] = (1 - t) * v[k][f+1] + t * v[k+1][f+1]
    end
  end
end
xk = xs ./ 1e3
zk = zr ./ 1e3
opts = (xlabel = "x [km]", ylabel = "z [km]", size = (900, 380), dpi = 150, left_margin = 4Plots.mm,
  bottom_margin = 4Plots.mm)
mx(A) = maximum(abs, filter(!isnan, A))
p1 = heatmap(xk, zk, F[1]; c = :viridis, title = "u [m/s] $ttl", opts...)
contour!(p1, xk, zk, F[3]; levels = 250:2:340, c = :white, lw = 0.6, colorbar_entry = false)
wm = mx(F[2])
p2 = heatmap(xk, zk, F[2]; c = :RdBu, clims = (-wm, wm), title = "w [m/s] $ttl", opts...)
contour!(p2, xk, zk, F[3]; levels = 250:2:340, c = :black, lw = 0.5, colorbar_entry = false)
p3 = heatmap(xk, zk, F[4]; c = :inferno, title = "TKE e [m^2/s^2] $ttl", opts..., ylims = (0, 3))
savefig(p1, out * "_u.png")
savefig(p2, out * "_w.png")
savefig(p3, out * "_tke.png")
println("u in ", extrema(filter(!isnan, F[1])), "  w in ", extrema(filter(!isnan, F[2])),
  "  e max ", maximum(filter(!isnan, F[4])))
