module FieldQuantityTests

using Test
using Mavi
using Mavi.StaticArrays: SVector
import Mavi.Configs as Cfg
import Mavi.Experiments as Exp
import Mavi.States as States
import Mavi.Rings.States as RingStates
import Mavi.Rings.Configs as RingCfg

function ring_system(; variable=true)
    offsets = [SVector(0.25, 0.0), SVector(0.0, 0.25),
               SVector(-0.25, 0.0), SVector(0.0, -0.25)]
    centers = [SVector(3.0, 3.0), SVector(7.0, 3.0), SVector(5.0, 3.0)]
    rings = RingStates.RingsState(
        rings_pos=[center + offset for offset in offsets, center in centers],
        pol=zeros(3),
        active_state=variable ? States.ActiveState([true, false, true]) : nothing,
    )
    potential = Cfg.HarmTruncCfg(k_rep=1.0, k_atr=0.0, dist_eq=1.0, dist_max=1.2)
    return Mavi.Rings.RingsSystem(
        state=rings,
        space_cfg=Cfg.SpaceCfg(
            geometry_cfg=Cfg.RectangleCfg(length=10.0, height=10.0),
            wall_type=Cfg.PotentialWalls(potential=potential),
        ),
        dynamic_cfg=RingCfg.RingsCfg(
            p0=3.5, relax_time=1.0, vo=1.0, mobility=1.0, rot_diff=0.0,
            k_area=1.0, k_spring=2.0, l_spring=0.8, num_particles=4,
            interaction_finder=potential,
        ),
        int_cfg=RingCfg.RingsIntCfg(dt=0.25, device=Cfg.Sequencial()),
    )
end

@testset "Field quantity unique IDs" begin
    mktempdir() do root
        system = ring_system()
        # This odd ID cannot be represented exactly by Float64.
        initial_uid = Int(2)^54 + 1
        system.state.rings_ids.uids[1] = initial_uid
        cfg = Exp.FieldQuantitiesCfg(
            sampler=Exp.LinearSamplerCfg(to=0.0, dt=1.0),
            masker=Cfg.RectangleCfg(length=6.0, height=6.0),
            cfgs=[Exp.PosCfg(), Exp.UidCfg()], max_num_entities=3,
        )
        exp_cfg = Exp.ExperimentCfg(tf=2.0, root=root)
        col = Exp.get_collector(cfg, exp_cfg, system)
        uid_idx = findfirst(==("uid"), col.cfg.names)
        pos_idx = findfirst(==("pos"), col.cfg.names)
        uids = col.state.quantities_states[uid_idx]
        positions = col.state.quantities_states[pos_idx]
        @test eltype(uids) === Int
        @test size(uids) == (1, 3, 3)

        Exp.collect(col, system)
        @test col.state.num_entities == [2]
        @test col.state.ids[1:2, 1] == [1, 3]
        @test uids[1, 1:2, 1] == [initial_uid, 3]
        @test positions[:, 1, 1] ≈ [3.0, 3.0]
        @test positions[:, 2, 1] ≈ [5.0, 3.0]

        RingStates.remove_ring!(system.state, 1)
        @test RingStates.add_ring!(system.state, copy(system.state.rings_pos[:, 1]), 0.0) == 1
        RingStates.update_ids!(system.state)
        system.time_info.time = 0.25
        Exp.collect(col, system)
        @test col.state.current_id == 1
        @test uids[1, 1, 1] == initial_uid

        system.time_info.time = 1.0
        Exp.collect(col, system)
        @test col.state.ids[1:2, 2] == [1, 3]
        @test uids[1, 1:2, 2] == [initial_uid + 1, 3]
        @test uids[1, 1, 1] == initial_uid

        RingStates.remove_ring!(system.state, 1)
        RingStates.remove_ring!(system.state, 3)
        RingStates.update_ids!(system.state)
        system.time_info.time = 2.0
        Exp.collect(col, system)
        @test col.state.num_entities == [2, 2, 0]
        @test col.state.times == [0.0, 1.0, 2.0]
        @test col.state.overflow == [false, false, false]

        Exp.save_data(col, root)
        restored = Exp.load_data(root)
        @test restored.cfg.cfgs[uid_idx] isa Exp.UidCfg
        @test eltype(restored.state.quantities_states[uid_idx]) === Int
        @test restored.state.quantities_states[uid_idx][1, 1:2, 2] == [initial_uid + 1, 3]

        fixed_system = ring_system(variable=false)
        fixed_col = Exp.get_collector(cfg, exp_cfg, fixed_system)
        Exp.collect(fixed_col, fixed_system)
        @test fixed_col.state.ids[1:2, 1] == [1, 3]
        @test fixed_col.state.quantities_states[uid_idx][1, 1:2, 1] == [1, 3]
    end

    fixed_particles = States.SecondLawState([SVector(0.0, 0.0)], [SVector(0.0, 0.0)])
    @test States.get_entity_uid(fixed_particles, 1) == 1
    variable_particles = States.SecondLawState(
        [SVector(0.0, 0.0)], [SVector(0.0, 0.0)], States.ActiveState(true),
    )
    @test_throws ArgumentError States.get_entity_uid(variable_particles, 1)
end

end
