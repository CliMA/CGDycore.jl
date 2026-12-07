# Nodal DGSEM diffusion in weak form (GLL, SBP: strong form with face terms), pointwise:
#   q = dphi/dz:   q_i = c (D phi)_i + c/w_M (phi*_top - phi_M) d_iM - c/w_1 (phi*_bot - phi_1) d_i1
#   dphi/dt:       r_i = c (D s)_i   + c/w_M (s*_top   - s_M)   d_iM - c/w_1 (s*_bot   - s_1)   d_i1
# s = K q. Interface fluxes: BR1 (phi* and s* central), BR2 (phi* central, s* central average of
# K (c D phi + eta * local lifting of the face jump)), LDG (alternating, the current code).
# Boundaries: phi* = phi at both, s*_top = 0, s*_bot = -F (upward surface flux F).
# CGSEM FV 30 x 100 m against DG order 3, 10 x 300 m, H = 3000 m.
include("lib.jl")

function rhs_br(d::DG, phi, K, F, flux; eta = 2.0)
  M = d.M; P = reshape(phi, M, d.ne); w = d.w; ne = d.ne
  c = 2 ./ d.h
  # face values phi*: face f between element f-1 (top node M) and f (node 1), f = 1 .. ne+1
  ps = zeros(ne + 1)
  ps[1] = P[1,1]; ps[ne+1] = P[M,ne]
  for f in 2:ne
    ps[f] = flux == :ldg ? P[M,f-1] : (P[M,f-1] + P[1,f]) / 2
  end
  Q = similar(P); S = similar(P)
  for e in 1:ne
    q = c[e] * (d.D * P[:,e])
    q[M] += c[e] / w[M] * (ps[e+1] - P[M,e])
    q[1] -= c[e] / w[1] * (ps[e] - P[1,e])
    Q[:,e] = q; S[:,e] = K * q
  end
  ss = zeros(ne + 1); ss[1] = -F; ss[ne+1] = 0.0
  for f in 2:ne
    if flux == :br1
      ss[f] = (S[M,f-1] + S[1,f]) / 2
    elseif flux == :ldg
      ss[f] = S[1,f]
    else # BR2: own derivative plus eta times the lifting of this face only
      lo = K * (c[f-1] * (d.D * P[:,f-1])[M] + eta * c[f-1] / w[M] * (ps[f] - P[M,f-1]))
      up = K * (c[f]   * (d.D * P[:,f])[1]   - eta * c[f]   / w[1] * (ps[f] - P[1,f]))
      ss[f] = (lo + up) / 2
    end
  end
  R = similar(P)
  for e in 1:ne
    r = c[e] * (d.D * S[:,e])
    r[M] += c[e] / w[M] * (ss[e+1] - S[M,e])
    r[1] -= c[e] / w[1] * (ss[e] - S[1,e])
    R[:,e] = r
  end
  vec(R)
end
function linop_br(d::DG, K, flux)
  n = d.ne * d.M
  hcat([rhs_br(d, Matrix(1.0I, n, n)[:,j], K, 0.0, flux) for j in 1:n]...),
    rhs_br(d, zeros(n), K, 1.0, flux)
end
function basis(d::DG, e, z)
  xi = 2 * (z - sum(d.h[1:e-1])) / d.h[e] - 1
  [prod((xi - d.x[k]) / (d.x[j] - d.x[k]) for k in 1:d.M if k != j) for j in 1:d.M]
end
function ppoint(d::DG, z)
  e = findfirst(cumsum(d.h) .>= z); v = zeros(d.ne * d.M)
  v[(e-1)*d.M+1:e*d.M] = basis(d, e, z); v
end

H = 3000.0
fv = FV(fill(100.0, 30)); dg = DG(fill(300.0, 10), 4)
times = [3600.0, 6 * 3600.0, 86400.0]
fluxes = (:ldg, :br1, :br2)
zs = [0.0, 50.0, 100.0, 150.0, 250.0, 350.0]   # pointwise comparison heights
pval(phi) = [dot(ppoint(dg, z), phi) for z in zs]

println("DG nodes: ", round.(dg.z[1:8], digits=1))
for fl in fluxes
  A, _ = linop_br(dg, 1.0, fl)
  ev = eigvals(A)
  @printf("%s: max Re(eig) = %.2e, min Re(eig) = %.3e, symmetric in W: %s\n", fl, maximum(real(ev)),
    minimum(real(ev)), norm(Diagonal(repeat(dg.w .* 150, dg.ne)) * A - (Diagonal(repeat(dg.w .* 150, dg.ne)) * A)') < 1e-10)
end

println("\n== constant flux F = 1: point values at z = ", zs, " m (FV: cell values at 50,150,250,350)")
for K in (1.0, 10.0), t in times
  @printf("-- K = %4.1f  t = %4.1f h\n   exact %s\n", K, t/3600,
    join([@sprintf("%8.2f", exact(z, t, K, H)) for z in zs]))
  Af, bf = linop(fv, K); pf = evolve(Af, bf, t)
  @printf("   FV    %8s%8.2f%8s%8.2f%8.2f%8.2f\n", "", pf[1], "", pf[2], pf[3], pf[4])
  for fl in fluxes
    A, b = linop_br(dg, K, fl); pd = evolve(A, b, t)
    @printf("   %-5s %s\n", fl, join([@sprintf("%8.2f", v) for v in pval(pd)]))
  end
end

println("\n== bulk flux F = CU (1 - phi_a), CU = 0.022 m/s, K = 1, pointwise exchange states")
CU = 0.022; K = 1.0
ref = FV(fill(1.0, 3000)); Ar, br = linop(ref, K)
Af, bf = linop(fv, K)
for t in times
  pr = evolve(Ar - CU * br * (ea = zeros(3000); ea[50] = 0.5; ea[51] = 0.5; ea)', CU * br, t)
  @printf("-- t = %4.1f h  reference 1 m FV, phi_a = phi(50 m): flux = %.4f  phi(0.5,50,150,250) = %s\n",
    t/3600, CU * (1 - pr[50]/2 - pr[51]/2), join([@sprintf("%7.4f", pr[k]) for k in (1, 50, 150, 250)]))
  pf = evolve(Af - CU * bf * emean(fv)', CU * bf, t)
  @printf("   FV 100 m (cell 1 at 50 m)          flux = %.4f  phi(50,150,250)     = %s\n",
    CU * (1 - pf[1]), join([@sprintf("%7.4f", pf[k]) for k in 1:3]))
  for fl in fluxes, (name, za) in (("node 1, z=0", 0.0), ("node 2, z=82.9", dg.z[2]), ("z = 50 m", 50.0))
    A, b = linop_br(dg, K, fl); e = ppoint(dg, za)
    pd = evolve(A - CU * b * e', CU * b, t)
    @printf("   %-4s %-16s flux = %.4f  phi(0,50,150,250) = %s\n", fl, name,
      CU * (1 - dot(e, pd)), join([@sprintf("%7.4f", dot(ppoint(dg, z), pd)) for z in (0.0, 50.0, 150.0, 250.0)]))
  end
end
