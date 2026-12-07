# CGSEM FV 30 x 100 m against DGSEM order 3 with 10 x 300 m elements (node spacing about
# 100 m), H = 3000 m. DG values are compared as means of the polynomial over the FV cells.
# Exchange state of the DG bulk flux: element mean (code), polynomial at z = 50 m, polynomial
# mean over 0-100 m (the FV cell 1).
include("lib.jl")

# Lagrange basis of element e at height z
function basis(d::DG, e, z)
  xi = 2 * (z - sum(d.h[1:e-1])) / d.h[e] - 1
  [prod((xi - d.x[k]) / (d.x[j] - d.x[k]) for k in 1:d.M if k != j) for j in 1:d.M]
end
# linear functional: mean of the DG polynomial over [a,b] inside one element
function pmean(d::DG, a, b)
  e = findfirst(cumsum(d.h) .>= b - 1e-9); v = zeros(d.ne * d.M)
  xg, wg = gll(5)
  for i in 1:5
    v[(e-1)*d.M+1:e*d.M] .+= wg[i] / 2 .* basis(d, e, a + (xg[i] + 1) * (b - a) / 2)
  end
  v
end
function ppoint(d::DG, z)
  e = findfirst(cumsum(d.h) .>= z); v = zeros(d.ne * d.M)
  v[(e-1)*d.M+1:e*d.M] = basis(d, e, z); v
end

H = 3000.0
fv = FV(fill(100.0, 30)); dg = DG(fill(300.0, 10), 4)
Af, bf = linop(fv, 1.0)
cellmeans(phi) = [dot(pmean(dg, 100(k-1), 100k), phi) for k in 1:6]
times = [3600.0, 6 * 3600.0, 86400.0]

println("DG nodes in the lowest element: ", round.(dg.z[1:4], digits=1), " m")
println("\n== constant flux F = 1; means over the 100 m layers 1-6 (exact, FV, DG polynomial)")
for K in (1.0, 10.0)
  A, b = linop(dg, K); Af, bf = linop(fv, K)
  for t in times
    pf = evolve(Af, bf, t); pd = evolve(A, b, t)
    ex = [exmean(100(k-1), 100k, t, K, H) for k in 1:6] # 5-point GLL per 100 m
    @printf("-- K = %4.1f t = %4.1f h\n   exact %s\n   FV    %s\n   DG    %s\n", K, t/3600,
      join([@sprintf("%8.2f", v) for v in ex]), join([@sprintf("%8.2f", v) for v in pf[1:6]]),
      join([@sprintf("%8.2f", v) for v in cellmeans(pd)]))
  end
end

println("\n== bulk flux F = CU (1 - phi_a), CU = 0.022 m/s, K = 1 m^2/s")
CU = 0.022; K = 1.0
A, b = linop(dg, K); Af, bf = linop(fv, K)
ref = FV(fill(1.0, 3000)); Ar, br = linop(ref, K); ea = zeros(3000); ea[1:100] .= 0.01
ex = [("elem mean 0-300 m", emean(dg)), ("point z = 50 m", ppoint(dg, 50.0)),
      ("mean 0-100 m", pmean(dg, 0.0, 100.0))]
for t in times
  pr = evolve(Ar - CU * br * ea', CU * br, t)
  pf = evolve(Af - CU * bf * emean(fv)', CU * bf, t)
  @printf("-- t = %4.1f h\n   reference 1 m FV         flux = %.4f  layers %s\n", t/3600,
    CU * (1 - dot(ea, pr)), join([@sprintf("%7.4f", sum(pr[100(k-1)+1:100k]) / 100) for k in 1:4]))
  @printf("   FV 100 m                 flux = %.4f  layers %s\n", CU * (1 - pf[1]),
    join([@sprintf("%7.4f", v) for v in pf[1:4]]))
  for (name, e) in ex
    pd = evolve(A - CU * b * e', CU * b, t)
    @printf("   DG 300 m, %-15s flux = %.4f  layers %s  surface node %.4f\n", name,
      CU * (1 - dot(e, pd)), join([@sprintf("%7.4f", v) for v in cellmeans(pd)[1:4]]), pd[1])
  end
end
