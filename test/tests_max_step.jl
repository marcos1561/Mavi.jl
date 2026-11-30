module TestMaxStep

using Test
using Mavi
using Mavi.StaticArrays: SVector
import Mavi.Configs as Cfg
import Mavi.States as States
import Mavi.Experiments as Exp
import Mavi.Rings.States as RingStates

function particle_system(; active_state=nothing, time=0.0)
    positions = [SVector(1.0, 1.0), SVector(3.0, 1.0), SVector(6.0, 1.0)]
    state = States.SecondLawState(positions, fill(SVector(0.0, 0.0), 3), active_state)
    potential = Cfg.HarmTruncCfg(k_rep=1.0, k_atr=0.0, dist_eq=1.0, dist_max=1.2)
    return Mavi.System(
        state=state,
        dynamic_cfg=potential,
        space_cfg=Cfg.SpaceCfg(
            geometry_cfg=Cfg.RectangleCfg(length=20.0, height=20.0),
            wall_type=Cfg.PotentialWalls(potential=potential),
        ),
        int_cfg=Cfg.IntCfg(dt=0.25),
        time_info=Mavi.Systems.TimeInfo(0, time),
    )
end

@testset "Maximum particle step" begin
    exp_cfg = Exp.ExperimentCfg(tf=5.0, root="unused")
    cfg = Exp.MaxStepCfg(sampler=Exp.LinearSamplerCfg(to=0.0, dt=1.0))

    @testset "Snapshot on sample, displacement on the next step" begin
        system = particle_system()
        col = Exp.get_collector(cfg, exp_cfg, system)
        @test isempty(col.state.times)
        @test col.state.pending_time == 0.0
        Exp.collect(col, system)
        @test isempty(col.state.max_steps)

        system.time_info.time = 0.25
        system.state.pos[1] += SVector(3.0, 4.0)
        system.state.pos[2] += SVector(0.0, 2.0)
        Exp.collect(col, system)
        @test col.state.times == [0.0]
        @test col.state.max_steps == [5.0]
        @test isnothing(col.state.pending_time)

        # Intermediate steps neither snapshot positions nor append results.
        snapshot = copy(col.state.sample_pos)
        for t in (0.5, 0.75)
            system.time_info.time = t
            system.state.pos[1] += SVector(10.0, 0.0)
            Exp.collect(col, system)
        end
        @test col.state.sample_pos == snapshot
        @test col.state.max_steps == [5.0]

        system.time_info.time = 1.0
        Exp.collect(col, system)
        @test col.state.pending_time == 1.0
        @test col.state.times == [0.0]

        # A pending snapshot must survive a checkpoint and same-time callbacks.
        mktempdir() do root
            Mavi.MaviSerder.save_component_serial(col.state, root, "state")
            saved_state = Mavi.MaviSerder.load_component_serial(joinpath(root, "state"))
            resumed = Exp.get_collector(cfg, exp_cfg, system, saved_state)
            Exp.collect(resumed, system)
            @test resumed.state.times == [0.0]
            system.time_info.time = 1.25
            system.state.pos[1] += SVector(0.0, 2.0)
            Exp.collect(resumed, system)
            @test resumed.state.times == [0.0, 1.0]
            @test resumed.state.max_steps == [5.0, 2.0]
            Exp.save_col_cfg_type(resumed, root)
            Exp.save_data(resumed, root)
            loaded = Exp.load_data(root)
            @test loaded.state.times == resumed.state.times
            @test loaded.state.max_steps == resumed.state.max_steps
        end
    end

    @testset "Adjacent samples can finish and start measurements together" begin
        system = particle_system()
        every_step = Exp.MaxStepCfg(sampler=Exp.LinearSamplerCfg(to=0.0, dt=0.25))
        col = Exp.get_collector(every_step, exp_cfg, system)
        system.time_info.time = 0.25
        system.state.pos[1] += SVector(3.0, 4.0)
        Exp.collect(col, system)
        Exp.collect(col, system)
        @test col.state.times == [0.0]
        @test col.state.max_steps == [5.0]
        @test col.state.pending_time == 0.25
        system.time_info.time = 0.5
        system.state.pos[1] += SVector(0.0, 2.0)
        Exp.collect(col, system)
        @test col.state.times == [0.0, 0.25]
        @test col.state.max_steps == [5.0, 2.0]
    end

    @testset "Active particle IDs and empty steps" begin
        system = particle_system(active_state=States.ActiveState([true, true, false]))
        col = Exp.get_collector(cfg, exp_cfg, system)
        system.state.part_ids.mask .= [true, false, true]
        States.update_ids!(system.state)
        system.state.pos[1] += SVector(0.0, 2.0)
        system.state.pos[2] += SVector(1000.0, 0.0)
        system.state.pos[3] += SVector(1000.0, 0.0)
        system.time_info.time = 0.25
        Exp.collect(col, system)
        @test col.state.max_steps == [2.0]

        system.time_info.time = 1.0
        Exp.collect(col, system)
        system.state.part_ids.mask .= false
        States.update_ids!(system.state)
        system.time_info.time = 1.25
        Exp.collect(col, system)
        @test isnan(col.state.max_steps[end])
        system.time_info.time = 2.0
        Exp.collect(col, system)
        system.state.part_ids.mask[1] = true
        States.update_ids!(system.state)
        system.time_info.time = 2.25
        Exp.collect(col, system)
        @test isnan(col.state.max_steps[end])
        system.time_info.time = 3.0
        Exp.collect(col, system)
        system.time_info.time = 3.25
        Exp.collect(col, system)
        @test col.state.max_steps[end] == 0.0
    end

    @testset "Log sampling and late starts" begin
        system = particle_system()
        log_cfg = Exp.MaxStepCfg(sampler=Exp.LogSamplerCfg(xo=0.0, dx=1.0, base=2.0))
        col = Exp.get_collector(log_cfg, exp_cfg, system)
        for t in 0.25:0.25:4.25
            system.time_info.time = t
            system.state.pos[1] = SVector(t, 1.0)
            Exp.collect(col, system)
        end
        @test col.state.times == [1.0, 2.0, 4.0]
        @test col.state.max_steps == [0.25, 0.25, 0.25]

        system = particle_system(time=0.25)
        col = Exp.get_collector(cfg, exp_cfg, system)
        for t in (0.5, 0.75, 1.0)
            system.time_info.time = t
            system.state.pos[1] += SVector(10.0, 0.0)
            Exp.collect(col, system)
        end
        @test isempty(col.state.max_steps)
        system.time_info.time = 1.25
        system.state.pos[1] += SVector(3.0, 4.0)
        Exp.collect(col, system)
        @test col.state.times == [1.0]
        @test col.state.max_steps == [5.0]
    end

    @testset "Reused ring slots have different particle identities" begin
        positions = [SVector(1.0, 1.0), SVector(2.0, 1.0), SVector(1.0, 2.0)]
        rings = RingStates.RingsState(
            rings_pos=reshape(positions, 3, 1), pol=[0.0],
            active_state=States.ActiveState([true]),
        )
        old_key = Exp.max_step_particle_key(rings, 1)
        RingStates.remove_ring!(rings, 1)
        RingStates.add_ring!(rings, positions .+ Ref(SVector(10.0, 0.0)), 0.0)
        States.update_ids!(rings)
        @test Exp.max_step_particle_key(rings, 1) != old_key
    end

    @testset "Experiment checkpoint with a pending measurement" begin
        mktempdir() do root
            system = particle_system()
            exp_cfg = Exp.ExperimentCfg(
                tf=2.0, root=root, save_final_state=false,
                checkpoint_cfg=Exp.CheckpointCfg(delta_time=0.5),
            )
            collectors = Exp.ManyColsCfg(cfgs=(max_step=cfg,))
            function step!(system)
                system.state.pos[1] += SVector(0.75, 1.0)
                Mavi.Integration.update_time!(system)
            end
            experiment = Exp.Experiment(exp_cfg, collectors, system, step!)
            prog_kwargs = (formatter=Mavi.Utils.Progress.SilenceFormatter(),)
            Exp.run_experiment(experiment, system -> system.time_info.time == 1.0; prog_kwargs)
            resumed = Exp.load_experiment(root, step!)
            @test resumed.col.cfg.cfgs.max_step isa Exp.MaxStepCfg
            @test resumed.col.cols.max_step.state.pending_time == 1.0
            Exp.run_experiment(resumed; prog_kwargs)
            data = Exp.load_data(joinpath(root, "data", "max_step")).state
            @test data.times == [0.0, 1.0]
            @test data.max_steps == [1.25, 1.25]
            @test data.pending_time == 2.0
        end
    end
end

end # module
