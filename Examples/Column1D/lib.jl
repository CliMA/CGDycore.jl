# 1-D tracer column: surface flux at z = 0, constant K, no flux at the top H.
# FV (CGSEM vertical: cell means, flux into the lowest cell) against DG LDG of
# DGSEMPhysics.tex (alternating fluxes, surface flux as bottom-face flux into the
# surface node). Time integration exact (matrix exponential), so only the space
# discretization differs. rho = 1.
using LinearAlgebra, Printf

function gll(M)
  M == 2 && return [-1.0, 1.0], [1.0, 1.0]
  M == 3 && return [-1.0, 0.0, 1.0], [1/3, 4/3, 1/3]
  M == 4 && return [-1.0, -1/sqrt(5), 1/sqrt(5), 1.0], [1/6, 5/6, 5/6, 1/6]
  M == 5 && return [-1.0, -sqrt(3/7), 0.0, sqrt(3/7), 1.0], [1/10, 49/90, 32/45, 49/90, 1/10]
end
function dmat(x)
  M = length(x); D = zeros(M, M)
  lam = [1 / prod(x[j] - x[k] for k in 1:M if k != j) for j in 1:M]
  for i in 1:M, j in 1:M
    i != j && (D[i,j] = lam[j] / lam[i] / (x[i] - x[j]))
  end
  for i in 1:M; D[i,i] = -sum(D[i,:]); end
  return D
end

struct DG; ne; M; h; x; w; D; z; end
function DG(hs, M)
  x, w = gll(M); zb = [0; cumsum(hs)[1:end-1]]
  z = vcat([zb[e] .+ (x .+ 1) .* hs[e] / 2 for e in eachindex(hs)]...)
  DG(length(hs), M, hs, x, w, dmat(x), z)
end
# dphi/dt for the column with upward surface flux F (VerticalDiffusionDGKernel!)
function rhs(d::DG, phi, K, F)
  M = d.M; P = reshape(phi, M, d.ne); S = similar(P); R = similar(P)
  for e in 1:d.ne
    c = 2 / d.h[e]; g = d.D * P[:,e]
    e > 1 && (g[1] += (P[1,e] - P[M,e-1]) / d.w[1])
    S[:,e] = c * K * g            # sigma = J c K c g = K dphi/dz
  end
  for e in 1:d.ne
    c = 2 / d.h[e]; r = d.D * S[:,e]
    stop = e < d.ne ? S[1,e+1] : 0.0
    sbot = e > 1 ? S[1,e] : -F
    r[M] += (stop - S[M,e]) / d.w[M]
    r[1] -= (sbot - S[1,e]) / d.w[1]
    R[:,e] = c * r
  end
  vec(R)
end
function linop(d::DG, K)
  n = d.ne * d.M
  hcat([rhs(d, Matrix(1.0I, n, n)[:,j], K, 0.0) for j in 1:n]...), rhs(d, zeros(n), K, 1.0)
end
# mean of the lowest element, of the surface node
emean(d::DG) = (v = zeros(d.ne * d.M); v[1:d.M] = d.w / 2; return v)
enode(d::DG) = (v = zeros(d.ne * d.M); v[1] = 1; return v)

struct FV; dz; z; end
FV(dz) = FV(dz, cumsum(dz) .- dz / 2)
function linop(f::FV, K)
  n = length(f.dz); A = zeros(n, n); b = zeros(n); b[1] = 1 / f.dz[1]
  for k in 1:n-1
    t = K / (f.z[k+1] - f.z[k])
    A[k,k] -= t / f.dz[k]; A[k,k+1] += t / f.dz[k]
    A[k+1,k+1] -= t / f.dz[k+1]; A[k+1,k] += t / f.dz[k+1]
  end
  A, b
end
emean(f::FV) = (v = zeros(length(f.dz)); v[1] = 1; return v)

# phi(t) for dphi/dt = A phi + s, phi(0) = 0
function evolve(A, s, t)
  n = size(A,1); E = exp([A s; zeros(1, n+1)] * t)
  E[1:n, n+1]
end

# exact solution, constant flux F = 1
function exact(z, t, K, H; N = 20000)
  v = t / H + ((H - z)^2 / (2H) - H / 6) / K
  for n in 1:N
    v -= 2H / (K * n^2 * pi^2) * cos(n * pi * z / H) * exp(-K * n^2 * pi^2 * t / H^2)
  end
  v
end
function exmean(a, b, t, K, H)
  xg, wg = gll(5)
  sum(wg[i] * exact(a + (xg[i]+1)*(b-a)/2, t, K, H) for i in 1:5) / 2
end
exmean100(t, K, H) = sum(exmean(z, z + 10, t, K, H) for z in 0:10:90) / 10

