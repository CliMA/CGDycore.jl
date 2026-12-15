# Restart files for CGSEM and DGSEM (ADIOS2 BP5), independent of the MPI decomposition.
# The key is the global element number FG (Grid.Faces[iF].FG of the owned faces 1:Grid.NumFaces).
# A field with the layout of U, (M, nz, DoF, NV) with the horizontal nodes Glob[ij, iF] (CG: M = 1,
# continuous nodes; DG: M = OrdPolyZ + 1), is written element by element as the global array
# (N^2, M, nz, NV, NumFacesGlobal); a CG node shared by elements appears in each of them with the
# same value. A column field (DoF) is written as (N^2, NumFacesGlobal). Every rank packs its
# elements on the device in the order of FG and writes one block per contiguous run of FG numbers,
# reading selects the runs of the reading rank, so the number of ranks may change.
# Scalars (time, step, ...) are global values, the metadata are attributes, checked on reading.
# The file is written to name * ".tmp" and renamed after closing.

const RestartVersion = 1

struct RestartLayout{IT1}
  # global element numbers of the owned elements in increasing order
  FG::Vector{Int}
  # local element index of the k-th element in FG order (device)
  Perm::IT1
  # contiguous runs of FG: (first position in FG order, first FG, length)
  Runs::Vector{NTuple{3,Int}}
  NumFacesGlobal::Int
end

function RestartLayout(backend,Grid)
  NF = Grid.NumFaces
  FGL = [Grid.Faces[iF].FG for iF = 1 : NF]
  p = sortperm(FGL)
  FG = FGL[p]
  Runs = NTuple{3,Int}[]
  k = 1
  while k <= NF
    l = k
    while l < NF && FG[l+1] == FG[l] + 1
      l += 1
    end
    push!(Runs, (k, FG[k], l - k + 1))
    k = l + 1
  end
  NumFacesGlobal = MPI.Allreduce(NF > 0 ? maximum(FG) : 0, max, MPI.COMM_WORLD)
  Perm = KernelAbstractions.zeros(backend,Int,NF)
  copyto!(Perm,p)
  return RestartLayout{typeof(Perm)}(FG,Perm,Runs,NumFacesGlobal)
end

@kernel inbounds = true function PackRestartKernel!(P,@Const(U),@Const(Glob),@Const(Perm))
  ij, K, Iz = @index(Global, NTuple)
  N2 = @uniform @ndrange()[1]
  M = @uniform @ndrange()[2]
  Nz = @uniform @ndrange()[3]
  NF = @uniform size(P,5)
  NV = @uniform size(P,4)

  for e = 1 : NF
    ID = Glob[ij,Perm[e]]
    for iv = 1 : NV
      P[ij,K,Iz,iv,e] = U[K,Iz,ID,iv]
    end
  end
end

@kernel inbounds = true function UnpackRestartKernel!(U,@Const(P),@Const(Glob),@Const(Perm))
  ij, K, Iz = @index(Global, NTuple)
  NF = @uniform size(P,5)
  NV = @uniform size(P,4)

  for e = 1 : NF
    ID = Glob[ij,Perm[e]]
    for iv = 1 : NV
      U[K,Iz,ID,iv] = P[ij,K,Iz,iv,e]
    end
  end
end

@kernel inbounds = true function PackColumnKernel!(P,@Const(A),@Const(Glob),@Const(Perm))
  ij, e = @index(Global, NTuple)
  P[ij,e] = A[Glob[ij,Perm[e]]]
end

@kernel inbounds = true function UnpackColumnKernel!(A,@Const(P),@Const(Glob),@Const(Perm))
  ij, e = @index(Global, NTuple)
  A[Glob[ij,Perm[e]]] = P[ij,e]
end

# packed copy of U (M, nz, DoF, NV) on the host, element order of L, Float64
function PackRestart(U,Glob,L::RestartLayout)
  backend = get_backend(U)
  M, Nz, _, NV = size(U)
  N2, NF = size(Glob,1), length(L.FG)
  P = KernelAbstractions.zeros(backend,eltype(U),N2,M,Nz,NV,NF)
  if NF > 0
    KPack! = PackRestartKernel!(backend,(N2,M,1))
    KPack!(P,U,Glob,L.Perm,ndrange=(N2,M,Nz))
    KernelAbstractions.synchronize(backend)
  end
  return Float64.(Array(P))
end

function UnpackRestart!(U,PH,Glob,L::RestartLayout)
  backend = get_backend(U)
  M, Nz, _, _ = size(U)
  N2, NF = size(Glob,1), length(L.FG)
  NF == 0 && return U
  P = KernelAbstractions.zeros(backend,eltype(U),size(PH))
  copyto!(P,eltype(U).(PH))
  KUnpack! = UnpackRestartKernel!(backend,(N2,M,1))
  KUnpack!(U,P,Glob,L.Perm,ndrange=(N2,M,Nz))
  KernelAbstractions.synchronize(backend)
  return U
end

function PackColumn(A,Glob,L::RestartLayout)
  backend = get_backend(A)
  N2, NF = size(Glob,1), length(L.FG)
  P = KernelAbstractions.zeros(backend,eltype(A),N2,NF)
  if NF > 0
    KPack! = PackColumnKernel!(backend,(N2,1))
    KPack!(P,A,Glob,L.Perm,ndrange=(N2,NF))
    KernelAbstractions.synchronize(backend)
  end
  return Float64.(Array(P))
end

function UnpackColumn!(A,PH,Glob,L::RestartLayout)
  backend = get_backend(A)
  N2, NF = size(Glob,1), length(L.FG)
  NF == 0 && return A
  P = KernelAbstractions.zeros(backend,eltype(A),size(PH))
  copyto!(P,eltype(A).(PH))
  KUnpack! = UnpackColumnKernel!(backend,(N2,1))
  KUnpack!(A,P,Glob,L.Perm,ndrange=(N2,NF))
  KernelAbstractions.synchronize(backend)
  return A
end

function adios_set_parameter!(io, key, value)
  err = ccall((:adios2_set_parameter, ADIOS2.libadios2_c), Cint, (Ptr{Cvoid}, Cstring, Cstring),
    io.ptr, key, value)
  err == 0 || error("ADIOS2: adios2_set_parameter $key failed ($err)")
end

# String attribute: ADIOS2.data allocates exactly the length of the string, the C library writes a
# terminating 0 behind it, which corrupts the Julia heap when the length is a multiple of 8
function adios_attribute_value(a)
  type(a) === String && is_value(a) || return data(a)
  len = Ref{Csize_t}(0)
  err = ccall((:adios2_attribute_string_data, ADIOS2.libadios2_c), Cint, (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Csize_t}),
    a.ptr, C_NULL, len)
  err == 0 || error("ADIOS2: length of the attribute $(ADIOS2.name(a)) ($err)")
  buffer = zeros(UInt8, len[] + 64)
  n = Ref{Csize_t}(0)
  err = GC.@preserve buffer ccall((:adios2_attribute_data, ADIOS2.libadios2_c), Cint, (Ptr{UInt8}, Ptr{Csize_t}, Ptr{Cvoid}),
    buffer, n, a.ptr)
  err == 0 || error("ADIOS2: attribute $(ADIOS2.name(a)) ($err)")
  return String(buffer[1:len[]])
end

"""
    RestartWrite(filename, Glob, L; fields, columns, globals, scalars, meta)

Writes the restart `filename` (an ADIOS2 BP5 directory). `fields`: name => array with the layout
of U (M, nz, DoF, NV); `columns`: name => array (DoF); `globals`: name => Float64 array, the same
on all ranks, written by rank 0; `scalars`: name => Float64 or Int; `meta`: name => String or
number, attributes checked by `RestartRead!`. Collective over MPI.COMM_WORLD.
"""
function RestartWrite(filename,Glob,L::RestartLayout;fields=Pair{String,Any}[],
  columns=Pair{String,Any}[],globals=Pair{String,Any}[],scalars=Pair{String,Any}[],
  meta=Pair{String,Any}[])
  comm = MPI.COMM_WORLD
  rank = MPI.Comm_rank(comm)
  N2 = size(Glob,1)
  tmp = filename * ".tmp"
  rank == 0 && rm(tmp; force=true, recursive=true)
  MPI.Barrier(comm)
  adios = adios_init_mpi(comm)
  io = declare_io(adios, "Restart")
  set_engine(io, "BP5")
  define_attribute(io, "RestartVersion", RestartVersion)
  for (key, value) in meta
    define_attribute(io, key, value isa AbstractString ? String(value) : value)
  end
  engine = open(io, tmp, mode_write)
  begin_step(engine)
  # all scalars as global values, written by rank 0
  for (key, value) in scalars
    var = define_variable(io, key, typeof(value))
    rank == 0 && put!(engine, var, value)
  end
  # host buffers must live until perform_puts!
  buffers = Any[]
  for (key, A) in globals
    AH = Float64.(Array(A))
    push!(buffers, AH)
    var = define_variable(io, key, Float64, size(AH), Tuple(zeros(Int,ndims(AH))), size(AH))
    rank == 0 && put!(engine, var, AH)
  end
  for (key, A) in fields
    PH = PackRestart(A, Glob, L)
    push!(buffers, PH)
    _, M, Nz, NV, _ = size(PH)
    var = define_variable(io, key, Float64, (N2,M,Nz,NV,L.NumFacesGlobal), (0,0,0,0,0),
      (N2,M,Nz,NV,1))
    for (k, fg, n) in L.Runs
      set_selection(var, (0,0,0,0,fg-1), (N2,M,Nz,NV,n))
      put!(engine, var, view(PH,:,:,:,:,k:k+n-1))
    end
  end
  for (key, A) in columns
    PH = PackColumn(A, Glob, L)
    push!(buffers, PH)
    var = define_variable(io, key, Float64, (N2,L.NumFacesGlobal), (0,0), (N2,1))
    for (k, fg, n) in L.Runs
      set_selection(var, (0,fg-1), (N2,n))
      put!(engine, var, view(PH,:,k:k+n-1))
    end
  end
  end_step(engine)
  close(engine)
  adios_finalize(adios)
  MPI.Barrier(comm)
  if rank == 0
    rm(filename; force=true, recursive=true)
    mv(tmp, filename)
  end
  MPI.Barrier(comm)
  return filename
end

"""
    scalars = RestartRead!(filename, Glob, L; fields, columns, globals, meta, optional)

Reads the restart `filename` into the arrays of `fields` (name => array with the layout of U),
`columns` (name => array (DoF)) and `globals` (name => array, read on all ranks), checks the
attributes of `meta` (name => expected value; an error names every difference) and returns the
scalars as a Dict. A missing array is an error unless its name is in `optional`; the missing
optional names are returned under "missing". Collective over MPI.COMM_WORLD.
"""
function RestartRead!(filename,Glob,L::RestartLayout;fields=Pair{String,Any}[],
  columns=Pair{String,Any}[],globals=Pair{String,Any}[],meta=Pair{String,Any}[],
  optional=String[])
  isdir(filename) || error("Restart: $filename not found")
  comm = MPI.COMM_WORLD
  N2 = size(Glob,1)
  adios = adios_init_mpi(comm)
  io = declare_io(adios, "RestartRead")
  set_engine(io, "BP5")
  engine = open(io, filename, mode_readRandomAccess)
  # metadata
  att(key) = (a = inquire_attribute(io, key); a === nothing ? nothing : adios_attribute_value(a))
  version = att("RestartVersion")
  version == RestartVersion || error("Restart: version $version in $filename, expected $RestartVersion")
  diffs = String[]
  for (key, value) in meta
    got = att(key)
    if got === nothing
      push!(diffs, "$key missing (expected $value)")
    elseif !(got == value || (got isa AbstractFloat && value isa Real && isapprox(got, value; rtol=1e-12)))
      push!(diffs, "$key = $got, expected $value")
    end
  end
  isempty(diffs) || error("Restart: $filename does not fit this run:\n  " * join(diffs, "\n  "))
  # scalars
  scalars = Dict{String,Any}()
  for var in something(inquire_all_variables(io), Variable[])
    if ndims(var) == 0
      r = Ref{type(var)}()
      get(engine, var, r, mode_sync)
      scalars[ADIOS2.name(var)] = r[]
    end
  end
  scalars["missing"] = String[]
  function inquire(key)
    var = inquire_variable(io, key)
    if var === nothing
      key in optional || error("Restart: $key missing in $filename")
      push!(scalars["missing"], key)
    end
    return var
  end
  for (key, A) in globals
    var = inquire(key)
    var === nothing && continue
    Tuple(shape(var)) == size(A) || error("Restart: $key has shape $(shape(var)), expected $(size(A))")
    AH = zeros(Float64, size(A))
    get(engine, var, AH, mode_sync)
    copyto!(A, eltype(A).(AH))
  end
  buffers = Any[]
  targets = Any[]
  for (key, A) in fields
    var = inquire(key)
    var === nothing && continue
    sh = shape(var)
    M, Nz, _, NV = size(A)
    (sh[1], sh[2], sh[3], sh[4], sh[5]) == (N2, M, Nz, NV, L.NumFacesGlobal) ||
      error("Restart: field $key has shape $sh, expected $((N2,M,Nz,NV,L.NumFacesGlobal))")
    PH = zeros(Float64, N2, M, Nz, NV, length(L.FG))
    for (k, fg, n) in L.Runs
      set_selection(var, (0,0,0,0,fg-1), (N2,M,Nz,NV,n))
      get(engine, var, view(PH,:,:,:,:,k:k+n-1), mode_sync)
    end
    push!(buffers, PH); push!(targets, (A, :field))
  end
  for (key, A) in columns
    var = inquire(key)
    var === nothing && continue
    PH = zeros(Float64, N2, length(L.FG))
    for (k, fg, n) in L.Runs
      set_selection(var, (0,fg-1), (N2,n))
      get(engine, var, view(PH,:,k:k+n-1), mode_sync)
    end
    push!(buffers, PH); push!(targets, (A, :column))
  end
  close(engine)
  adios_finalize(adios)
  for (PH, (A, kind)) in zip(buffers, targets)
    kind === :field ? UnpackRestart!(A, PH, Glob, L) : UnpackColumn!(A, PH, Glob, L)
  end
  return scalars
end

# File name of the restart at time t [s], sortable: restart_<t in s, 12 digits>.bp
RestartFileName(dir,t) = joinpath(dir, "restart_" * lpad(round(Int,t), 12, '0') * ".bp")

# metadata of a run, compared when the restart is read
function RestartMeta(U,FE,Grid,Global)
  Model = Global.Model
  DG = FE isa FiniteElements.DGElement
  return Pair{String,Any}["Discretization" => DG ? "DG" : "CG",
    "OrdPoly" => FE.OrdPoly, "OrdPolyZ" => FE.OrdPolyZ, "nz" => Grid.nz,
    "NumV" => Model.NumV, "NumTr" => Model.NumTr, "NumVariables" => size(U,4),
    "ModelType" => Model.ModelType, "State" => Model.State, "H" => Float64(Grid.H)]
end

# zonal-mean sums of all ranks, added on rank 0 (written there), zero on the other ranks
function ZonalMeanGlobals(ZM)
  ZM === nothing && return Pair{String,Any}[]
  arrays = (ZM.Sum, ZM.SumW, ZM.SumS, ZM.SumWS)
  comm = MPI.COMM_WORLD
  if MPI.Comm_size(comm) > 1
    arrays = map(A -> (R = MPI.Reduce(A,+,comm;root=0); R === nothing ? zero(A) : R), arrays)
  end
  return Pair{String,Any}["ZonalSum" => arrays[1], "ZonalSumW" => arrays[2],
    "ZonalSumS" => arrays[3], "ZonalSumWS" => arrays[4]]
end

"""
    RestartWriteState(dir, t, step, U, FE, Grid, Global, L; UAver, iAv)

Writes the restart of the time stepper at time `t` [s] to `dir`: U, the accumulated precipitation
(Model.Condensation), the time average (UAver, iAv) if present, the zonal-mean sums and clocks
(Model.ZonalMean), the next sample time of the water budget, the output counter, the vertical
faces Grid.z and the metadata of `RestartMeta`; `dir/latest` names the newest restart, the
newest Global.Output.RestartKeep restarts are kept. Collective; returns the wall time of the write.
"""
function RestartWriteState(dir,t,step,U,FE,Grid,Global,L::RestartLayout;UAver=nothing,iAv=0)
  rank = MPI.Comm_rank(MPI.COMM_WORLD)
  Model = Global.Model
  wall = @elapsed begin
    rank == 0 && mkpath(dir)
    file = RestartFileName(dir,t)
    fields = Pair{String,Any}["U" => U]
    UAver === nothing || push!(fields, "UAver" => UAver)
    columns = Pair{String,Any}[]
    C = Model.Condensation
    C === nothing || push!(columns, "PrecipAcc" => C.PrecipAcc)
    # Int values as Float64, an Int scalar comes back as Float64
    scalars = Pair{String,Any}["time" => Float64(t), "step" => Float64(step), "iAv" => Float64(iAv),
      "vtk" => Float64(Global.Output.vtk)]
    ZM = Model.ZonalMean
    if ZM !== nothing
      append!(scalars, ["ZonalClock" => ZM.Clock, "ZonalLastTime" => ZM.LastTime,
        "ZonalNextTime" => ZM.NextTime, "ZonalSamples" => Float64(ZM.nSample)])
    end
    WB = Model.WaterBudget
    WB === nothing || push!(scalars, "BudgetNextTime" => WB.NextTime)
    meta = RestartMeta(U,FE,Grid,Global)
    push!(meta, "zFaces" => join(string.(Array(Grid.z)), " "))
    RestartWrite(file, FE.Glob, L; fields=fields, columns=columns, globals=ZonalMeanGlobals(ZM),
      scalars=scalars, meta=meta)
    if rank == 0
      write(joinpath(dir, "latest"), basename(file) * "\n")
      old = sort(filter(f -> occursin(r"^restart_\d{12}\.bp$", f), readdir(dir)))
      for f in old[1:max(length(old) - Global.Output.RestartKeep, 0)]
        rm(joinpath(dir, f); force=true, recursive=true)
      end
    end
    MPI.Barrier(MPI.COMM_WORLD)
  end
  return wall
end

# a restart file, or a restart directory: the restart named in its `latest`
function RestartResolve(path)
  latest = joinpath(path, "latest")
  isfile(latest) && return joinpath(path, strip(read(latest, String)))
  isdir(path) || error("Restart: $path not found")
  return path
end

"""
    scalars = RestartReadState!(path, U, FE, Grid, Global)

Starts a run from the restart `path` (a file or a restart directory, see `RestartResolve`):
reads U and the accumulated precipitation, checks the metadata and the vertical faces against the
run, sets Global.TimeStepper.StartTime, the output counter, the zonal-mean sums and clocks and the
water budget clock, and keeps the file in Global.Output.RestartFile for the time average, which
the time stepper reads (`RestartReadAverage!`). Returns the scalars. Collective.
"""
function RestartReadState!(path,U,FE,Grid,Global)
  t0 = Base.time()
  Model = Global.Model
  rank = MPI.Comm_rank(MPI.COMM_WORLD)
  file = RestartResolve(path)
  L = RestartLayout(get_backend(U),Grid)
  meta = RestartMeta(U,FE,Grid,Global)
  push!(meta, "zFaces" => join(string.(Array(Grid.z)), " "))
  columns = Pair{String,Any}[]
  C = Model.Condensation
  C === nothing || push!(columns, "PrecipAcc" => C.PrecipAcc)
  ZM = Model.ZonalMean
  globals = Pair{String,Any}[]
  if ZM !== nothing
    globals = Pair{String,Any}["ZonalSum" => ZM.Sum, "ZonalSumW" => ZM.SumW,
      "ZonalSumS" => ZM.SumS, "ZonalSumWS" => ZM.SumWS]
  end
  sc = RestartRead!(file, FE.Glob, L; fields=["U" => U], columns=columns, globals=globals,
    meta=meta, optional=["PrecipAcc","ZonalSum","ZonalSumW","ZonalSumS","ZonalSumWS"])
  Global.TimeStepper.StartTime = sc["time"]
  Global.Output.vtk = round(Int, get(sc, "vtk", 0.0))
  Global.Output.RestartFile = file
  if ZM !== nothing
    if "ZonalSum" in sc["missing"] || !haskey(sc, "ZonalClock")
      rank == 0 && @warn "Restart: no zonal means in $file, they start again"
    else
      # the sums of all ranks are on rank 0, the final MPI.Reduce adds them
      if rank > 0
        fill!(ZM.Sum, 0); fill!(ZM.SumW, 0); fill!(ZM.SumS, 0); fill!(ZM.SumWS, 0)
      end
      ZM.Clock = sc["ZonalClock"]; ZM.LastTime = sc["ZonalLastTime"]
      ZM.NextTime = sc["ZonalNextTime"]; ZM.nSample = round(Int, sc["ZonalSamples"])
    end
  end
  WB = Model.WaterBudget
  if WB !== nothing && haskey(sc, "BudgetNextTime")
    WB.NextTime = sc["BudgetNextTime"]
  end
  if C !== nothing && "PrecipAcc" in sc["missing"]
    rank == 0 && @warn "Restart: no accumulated precipitation in $file, it starts at zero"
  end
  rank == 0 && @info "Restart: $file read, time $(sc["time"]) s, in $(round(Base.time() - t0,digits=2)) s"
  return sc
end

"""
    iAv = RestartReadAverage!(UAver, FE, Grid, Global)

Reads the time average of Global.Output.RestartFile into UAver once (the first call of the time
stepper after `RestartReadState!`); returns the number of samples, 0 if there is none.
"""
function RestartReadAverage!(UAver,FE,Grid,Global)
  file = Global.Output.RestartFile
  isempty(file) && return 0
  Global.Output.RestartFile = ""
  L = RestartLayout(get_backend(UAver),Grid)
  sc = RestartRead!(file, FE.Glob, L; fields=["UAver" => UAver], optional=["UAver"])
  "UAver" in sc["missing"] && return 0
  return round(Int, sc["iAv"])
end
