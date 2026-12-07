include("lib.jl")
H = 3000.0
grids = [("FV 100 m",       FV(fill(100.0, 30))),
         ("DG p1 100 m",    DG(fill(100.0, 30), 2)),
         ("DG p3 100 m",    DG(fill(100.0, 30), 4)),
         ("DG p3 300 m",    DG(fill(300.0, 10), 4))]
times = [3600.0, 6 * 3600.0, 86400.0]

println("== constant flux F = 1, K const; phi at the surface (DG node 1, FV: cell 1 at 50 m)")
println("   and the mean of the lowest 100 m (DG: lowest element mean, p3 300 m: mean of 300 m)")
for K in (1.0, 10.0)
  println("-- K = $K m^2/s")
  for t in times
    @printf("  t = %5.1f h   exact: phi(0) = %8.2f phi(50) = %8.2f mean0-100 = %8.2f mean0-300 = %8.2f\n",
      t / 3600, exact(0.0, t, K, H), exact(50.0, t, K, H), exmean100(t, K, H), exmean(0.0, 300.0, t, K, H))
    for (name, g) in grids
      A, b = linop(g, K); phi = evolve(A, b, t)
      ex = [exact(z, t, K, H) for z in g.z]
      if g isa DG
        @printf("    %-12s node1 = %8.2f (err %7.2f)  node2 = %8.2f (exact %8.2f)  elem mean = %8.2f  max nodal err = %6.2f\n",
          name, phi[1], phi[1] - ex[1], phi[2], ex[2], dot(emean(g), phi), maximum(abs.(phi - ex)))
      else
        @printf("    %-12s cell1 = %8.2f (exact mean %8.2f)  cell2 = %8.2f  max err vs point value = %6.2f\n",
          name, phi[1], exmean100(t, K, H), phi[2], maximum(abs.(phi - ex)))
      end
    end
  end
end

# bulk flux F = CU (phi_s - phi_a), phi_a the exchange state; reference: FV with 1 m cells
# and phi_a the mean of the lowest 100 m
println("\n== bulk flux F = CU (1 - phi_a), CU = 0.022 m/s, K = 1 m^2/s (TJ16: C = 4.4e-3, |v| = 5, K = C|v| z_a)")
CU = 0.022; K = 1.0
ref = FV(fill(1.0, 3000)); Ar, br = linop(ref, K); ea = zeros(3000); ea[1:100] .= 0.01
cases = [("FV 100 m, cell 1",        FV(fill(100.0, 30)), :mean),
         ("DG p1 100 m, elem mean",  DG(fill(100.0, 30), 2), :mean),
         ("DG p3 100 m, elem mean",  DG(fill(100.0, 30), 4), :mean),
         ("DG p3 100 m, node 1",     DG(fill(100.0, 30), 4), :node),
         ("DG p3 300 m, elem mean",  DG(fill(300.0, 10), 4), :mean)]
for t in times
  pr = evolve(Ar - CU * br * ea', CU * br, t)
  @printf("  t = %5.1f h  reference (1 m FV): flux = %.4f  mean0-100 = %.4f  phi(0.5 m) = %.4f\n",
    t / 3600, CU * (1 - dot(ea, pr)), dot(ea, pr), pr[1])
  for (name, g, ex) in cases
    A, b = linop(g, K); e = ex == :mean ? emean(g) : enode(g)
    phi = evolve(A - CU * b * e', CU * b, t)
    m = dot(emean(g), phi)
    @printf("    %-24s flux = %.4f  phi_a = %.4f  lowest mean = %.4f  surface value = %.4f\n",
      name, CU * (1 - dot(e, phi)), dot(e, phi), m, phi[1])
  end
end
