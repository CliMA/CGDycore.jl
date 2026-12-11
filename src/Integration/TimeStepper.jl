function TimeStepper(IntMethod,dt,U,Fcn,Jac,FE,Exchange,Metric,Trans,Phys,Param,Grid,
  Global,ElemType::Grids.ElementType,VelForm)

  backend = get_backend(U)
  FT = eltype(U)
  TimeStepper = Global.TimeStepper
  Output = Global.Output
  Proc = Global.ParallelCom.Proc
  ProcNumber = Global.ParallelCom.ProcNumber
  NumV = Global.Model.NumV
  NumTr = Global.Model.NumTr
  NumAux = Global.Model.NumAux
  ND = Global.Model.NDEDMF
  nz = Global.Grid.nz
  M = FE.Mz

  # all prognostic columns of U (NumV, Tke, tracers, EDMF)
  CacheInt = Cache(backend,FT,IntMethod,FE,M,nz,size(U,4))
  CacheAux = CacheAuxStruct(backend,FT,FE,M,nz,Global.Model,Grid)
  if IntMethod.JacComp 
    JCache = CacheJac(backend,FT,M,nz,Global.Model,FE)
  else
    JCache = nothing  
  end  
  Aux = CacheAux.Aux
  KV = CacheAux.KV
  if Global.Model.GPAuxPos > 0
    DGSEM.GeoPot(Aux,FE,Metric,Exchange,Global)
  end  


  # Simulation period
  time=[0.0]
  dtau = FT(TimeStepper.dtau)
  SimDays = TimeStepper.SimDays
  SimHours = TimeStepper.SimHours
  SimMinutes = TimeStepper.SimMinutes
  SimSeconds = TimeStepper.SimSeconds
  SimTime = TimeStepper.SimTime
  PrintDays = Output.PrintDays
  PrintHours = Output.PrintHours
  PrintMinutes = Output.PrintMinutes
  PrintSeconds = Output.PrintSeconds
  PrintTime = Output.PrintTime
  PrintStartTime = Output.PrintStartTime
  StartAverageDays = Output.StartAverageDays
  SimTime = 24*3600*SimDays+3600*SimHours+60*SimMinutes+SimSeconds+SimTime
  nIter=ceil(SimTime/dtau)
  PrintInt=ceil((24*3600*PrintDays+3600*PrintHours+60*PrintMinutes+PrintSeconds+PrintTime)/dtau)

  StartAverageTime = StartAverageDays * 3600 * 24
  if StartAverageTime >= 0 && StartAverageTime < SimTime
    UAver = KernelAbstractions.zeros(backend,FT,size(U))
    @. UAver = 0
    iAv = 1
  end
  PrintStartInt=0

  Outputs.unstructured_vtkSphere(U,Trans,FE,Metric,Phys,Global,VelForm,Grid.Form,Proc,ProcNumber;Thermo=Aux,KV=KV)

  @time begin
    @inbounds for i = 1 : nIter
      Δt = @elapsed begin
        TimeIntegration!(IntMethod,U,dt,Fcn,CacheAux,Jac,FE,Metric,Phys,CacheInt,JCache,Exchange,
          Global,Param,VelForm)
        ProjectState!(U,FE,Metric,Global)
        dtG, = dt
        time[1] += dtG
        if Proc == 1
          @show sum(abs.(U))
        end  
        if mod(i,PrintInt) == 0
          @. @views U[:,:,FE.BoundaryDoF,3] = FT(0)  
          Outputs.unstructured_vtkSphere(U,Trans,FE,Metric,Phys,Global,VelForm,Grid.Form,Proc,ProcNumber;Thermo=Aux,KV=KV)
        end
        if time[1] >= StartAverageTime && StartAverageTime >= 0.0
          Statistics.AverageInTime!(UAver,U,iAv)
          iAv += 1
        end
        if Global.Model.ZonalMean !== nothing
          Statistics.ZonalMeanSample!(Global.Model.ZonalMean,time[1],U,view(Aux,:,:,:,1),
            Global.SurfaceData.Data,Metric,Phys,Global.Model)
          if mod(i,PrintInt) == 0
            Statistics.ZonalMeanWrite(Global.Model.ZonalMean,time[1])
            # CG layout only
            Global.Model.ZonalMean.M == 1 &&
              Statistics.ExtremaPrint(time[1],U,view(Aux,:,:,:,1),Metric,Phys,Global.Model)
          end
        end
        if Global.Model.WaterBudget !== nothing
          Statistics.WaterBudgetSample!(Global.Model.WaterBudget,time[1],U,view(Aux,:,:,:,1),
            Global.SurfaceData.Data,Metric,Phys,Global.Model)
        end
      end
      percent = i/nIter*100
      if Proc == 1
        @info "Iteration: $i took $Δt, $percent% complete"
      end
    end
  end  
  @. @views U[:,:,FE.BoundaryDoF,3] = FT(0)  
  Outputs.unstructured_vtkSphere(U,Trans,FE,Metric,Phys,Global,VelForm,Grid.Form,Proc,ProcNumber;Thermo=Aux,KV=KV)
  if StartAverageTime >= 0 && StartAverageTime < SimTime
    Outputs.unstructured_vtkSphere(UAver,Trans,FE,Metric,Phys,Global,Proc,ProcNumber;Thermo=Aux)
    Outputs.unstructured_vtkSphere(UAver,Trans,FE,Metric,Phys,Global,VelForm,Grid.Form,Proc,ProcNumber;Thermo=Aux,KV=KV)
  end  
  if Global.Model.ZonalMean !== nothing
    Statistics.ZonalMeanWrite(Global.Model.ZonalMean,time[1])
  end
  Outputs.close_output!(Global)
end

