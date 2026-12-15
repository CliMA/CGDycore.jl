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


  # Simulation period, from the start time (restart, chunks of the bench scripts)
  time=[TimeStepper.StartTime]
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
  # --EndDays: not beyond the end of the whole run
  if TimeStepper.EndTime > 0
    SimTime = max(min(SimTime,TimeStepper.EndTime - TimeStepper.StartTime),0.0)
  end
  nIter=ceil(SimTime/dtau - 1.0e-6)
  TimeStepper.WallStop = false
  PrintInt=ceil((24*3600*PrintDays+3600*PrintHours+60*PrintMinutes+PrintSeconds+PrintTime)/dtau)

  StartAverageTime = StartAverageDays * 3600 * 24
  # averaging if it starts before the end of this call (the time goes on from StartTime)
  Average = StartAverageTime >= 0 && StartAverageTime < TimeStepper.StartTime + SimTime
  if Average
    UAver = KernelAbstractions.zeros(backend,FT,size(U))
    @. UAver = 0
    iAv = 1
    # the average of the restart the run started from
    iAvR = Outputs.RestartReadAverage!(UAver,FE,Grid,Global)
    iAvR > 0 && (iAv = iAvR)
  end
  PrintStartInt=0

  # restart every RestartTime, at the end and before the end of the Slurm job
  Restart = Output.RestartTime > 0
  if Restart
    RL = Outputs.RestartLayout(backend,Grid)
    RestartInt = max(round(Int,Output.RestartTime/dtau),1)
    WallEnd = parse(Float64,get(ENV,"SLURM_JOB_END_TIME","Inf"))
  end
  # no new restart if there is nothing to do (the run has reached EndTime)
  RestartTimeLast = nIter == 0 ? time[1] : -1.0
  UAverR = Average ? UAver : nothing
  iAvW() = UAverR === nothing ? 0 : iAv
  # the step is counted from time 0
  function WriteRestart()
    w = Outputs.RestartWriteState(Output.RestartDir,time[1],round(Int,time[1]/dtau),U,FE,Grid,Global,RL;
      UAver=UAverR,iAv=iAvW())
    RestartTimeLast = time[1]
    if Proc == 1
      @info "restart $(Outputs.RestartFileName(Output.RestartDir,time[1])) written in $(round(w,digits=2)) s"
    end
  end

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
      if Restart
        # every 10 steps, all ranks stop if one is near the end of the job (Base.time(): Unix time)
        Stop = false
        if mod(i,10) == 0
          Stop = MPI.Allreduce(Int(WallEnd - Base.time() < Output.RestartWallMargin), max,
            MPI.COMM_WORLD) > 0
        end
        if mod(i,RestartInt) == 0 || Stop
          WriteRestart()
        end
        if Stop
          Proc == 1 && @info "stop at time $(time[1]) s, end of the Slurm job in less than $(Output.RestartWallMargin) s"
          TimeStepper.WallStop = true
          break
        end
      end
    end
  end  
  if Restart && RestartTimeLast != time[1]
    WriteRestart()
  end
  # end of the whole run: the next jobs of a chain (Jobs/chain.sh) stop at once
  if Restart && TimeStepper.EndTime > 0 && time[1] >= TimeStepper.EndTime - 0.5 * dtau && Proc == 1
    write(joinpath(Output.RestartDir,"finished"),"$(time[1])\n")
    @info "end of the run at time $(time[1]) s"
  end
  TimeStepper.StartTime = time[1]
  @. @views U[:,:,FE.BoundaryDoF,3] = FT(0)  
  Outputs.unstructured_vtkSphere(U,Trans,FE,Metric,Phys,Global,VelForm,Grid.Form,Proc,ProcNumber;Thermo=Aux,KV=KV)
  if Average
    Outputs.unstructured_vtkSphere(UAver,Trans,FE,Metric,Phys,Global,VelForm,Grid.Form,Proc,ProcNumber;Thermo=Aux,KV=KV)
  end  
  if Global.Model.ZonalMean !== nothing
    Statistics.ZonalMeanWrite(Global.Model.ZonalMean,time[1])
  end
  Outputs.close_output!(Global)
end

