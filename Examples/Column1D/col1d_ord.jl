# DGSEM order 1 (30 x 100 m), order 2 (15 x 200 m), order 3 (10 x 300 m) against CGSEM FV
# 30 x 100 m and the exact solution / 1 m FV reference, H = 3000 m; LDG and BR1 interface flux.
# Refinement (2x, 4x elements) shows whether the differences are discretization errors.
include("brlib.jl")
H = 3000.0
times = [3600.0, 6 * 3600.0, 86400.0]
cases(r) = [("p1 $(30r)x$(100÷r)", DG(fill(100.0/r, 30r), 2)), ("p2 $(15r)x$(200÷r)", DG(fill(200.0/r, 15r), 3)),
            ("p3 $(10r)x$(300÷r)", DG(fill(300.0/r, 10r), 4))]
zs = [0.0, 50.0, 100.0, 150.0, 250.0]
println("== constant flux F = 1, K = 1: point values at z = ", zs)
for t in times
  @printf("-- t = %4.1f h\n   exact          %s\n", t/3600, join([@sprintf("%8.2f", exact(z, t, 1.0, H)) for z in zs]))
  Af, bf = linop(FV(fill(100.0, 30)), 1.0); pf = evolve(Af, bf, t)
  @printf("   FV 30x100      %8s%8.2f%8s%8.2f%8.2f\n", "", pf[1], "", pf[2], pf[3])
  for r in (1, 2), (name, d) in cases(r), fl in (:ldg, :br1)
    A, b = linop_br(d, 1.0, fl); p = evolve(A, b, t)
    err = maximum(abs.(p - [exact(z, t, 1.0, H) for z in d.z]))
    @printf("   %-10s %-4s %s  max nodal err %6.3f\n", name, fl,
      join([@sprintf("%8.2f", dot(ppoint(d, z), p)) for z in zs]), err)
  end
end
println("\n== bulk flux F = CU (1 - phi_a), CU = 0.022, K = 1; flux and phi(0, 50, 150) m")
CU = 0.022
ref = FV(fill(1.0, 3000)); Ar, br = linop(ref, 1.0); ea = zeros(3000); ea[50:51] .= 0.5
Af, bf = linop(FV(fill(100.0, 30)), 1.0)
for t in times
  pr = evolve(Ar - CU * br * ea', CU * br, t)
  pf = evolve(Af - CU * bf * emean(FV(fill(100.0, 30)))', CU * bf, t)
  @printf("-- t = %4.1f h  ref 1 m (phi_a = phi(50)): flux %.4f  phi %.4f %.4f %.4f\n     FV 30x100: flux %.4f  phi(50,150) %.4f %.4f\n",
    t/3600, CU*(1-dot(ea,pr)), pr[1], dot(ea,pr), (pr[150]+pr[151])/2, CU*(1-pf[1]), pf[1], pf[2])
  for r in (1, 2, 4), (name, d) in cases(r)
    A, b = linop_br(d, 1.0, :br1)
    line = @sprintf("     %-10s", name)
    for (lab, e) in (("node1", ppoint(d, 0.0)), ("elmean", emean(d)), ("z50", ppoint(d, 50.0)))
      p = evolve(A - CU * b * e', CU * b, t)
      line *= @sprintf("  %s: %.4f (phi0 %.3f)", lab, CU * (1 - dot(e, p)), p[1])
    end
    println(line)
  end
end
