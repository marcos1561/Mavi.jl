module Systems

export System, StandardSys
export particles_radius, get_forces, clean_forces!, get_num_total_particles, is_valid_pair, get_particle_radius, get_entities_pos, reset_time

using StaticArrays, Serialization, JSON3, StructTypes, Random

import Mavi
using Mavi.States
using Mavi.SpaceChecks
using Mavi.ChunksMod
using Mavi.Configs
using Mavi.MovableObjects

function get_chunks(chunks_cfg::Union{ChunksCfg, Nothing}, space_cfg::SpaceCfg, pos, dynamic_cfg, extra_info=nothing)
    if isnothing(chunks_cfg)
        return nothing
    end

    bounding_box = Configs.get_bounding_box(space_cfg.geometry_cfg) 
    chunks_space_cfg = SpaceCfg(
        wall_type=space_cfg.wall_type,
        geometry_cfg=bounding_box,
    )

    Chunks(chunks_cfg.num_cols, chunks_cfg.num_rows,
        chunks_space_cfg, pos, minimum(Configs.particle_radius(dynamic_cfg)), extra_info=extra_info,
    )  
end

mutable struct TimeInfo
    num_steps::Int
    time::Float64
end
function reset(time_info::TimeInfo) 
    time_info.num_steps = 0
    time_info.time = 0
end

abstract type SystemType end
# StructTypes.StructType(::Type{S}) where S <: SystemType = StructTypes.Struct()
struct StandardSys <: SystemType end

"""
Base struct that represent a system of particles.

d=1: x axis
d=2: y axis
"""
struct System{T, ND, NT, 
    StateT<:State{ND, T}, WallTypeT<:WallType, GeometryCfgT<:GeometryCfg, DynamicCfgT<:DynamicCfg, IntCfgT<:AbstractIntCfg,
    ChunksT<:Union{Nothing, Chunks}, SysT<:SystemType, 
    SpaceDataT<:Union{Nothing, SpaceData}, InfoT, DebugT, RNGT<:AbstractRNG}
    state::StateT
    space_cfg::SpaceCfg{WallTypeT, GeometryCfgT}
    dynamic_cfg::DynamicCfgT
    int_cfg::IntCfgT
    chunks::ChunksT
    
    """
    Total force of all particles. One should use get_forces(system) to
    get the forces.

    forces[i, thread id] = Total force on particle i.
    """
    forces::SVector{NT, Vector{SVector{ND, T}}}
    # forces_local::Union{Array{T, 3}, Nothing}
    
    space_data::SpaceDataT

    time_info::TimeInfo

    info::InfoT
    debug_info::DebugT
    type::SysT
    rng::RNGT
end

function Base.show(io::IO, system::System{T, ND}) where {T, ND}
    time_info = system.time_info
    print(io, "System(", nameof(typeof(system.type)), ", ", ND, "D, active_particles=",
        get_num_total_particles(system), ", time=", time_info.time, ", steps=", time_info.num_steps, ')')
end

function Base.show(io::IO, ::MIME"text/plain", system::System)
    show(io, system)
    get(io, :compact, false) && return

    space_cfg = system.space_cfg
    int_cfg = system.int_cfg
    print(io,
        "\n  state = ", nameof(typeof(system.state)),
        "\n  active entities = ", length(get_entities_ids(system)),
        "\n  dynamics = ", nameof(typeof(system.dynamic_cfg)),
        "\n  geometry = ", nameof(typeof(space_cfg.geometry_cfg)),
        "\n  walls = ", nameof(typeof(space_cfg.wall_type)),
        "\n  integration = ", nameof(typeof(int_cfg)),
    )
    if int_cfg isa IntCfg
        print(io, "(dt=", int_cfg.dt, ", device=", nameof(typeof(int_cfg.device)), ')')
    end

    print(io, "\n  chunks = ")
    chunks = system.chunks
    if chunks === nothing
        print(io, "none")
    else
        print(io, chunks.num_cols, " × ", chunks.num_rows)
    end
end

function System(;state::State{ND, T}, space_cfg, dynamic_cfg, int_cfg, 
    chunks=nothing, info=nothing, debug_info=nothing, time_info=nothing, 
    sys_type=:standard, rng=nothing) where {ND, T}
    all_inside, out_ids = check_inside(state, space_cfg.geometry_cfg, get_particles_ids(state))
    if all_inside == false
        throw("Particles with ids=$(out_ids) outside space.")
    end

    if sys_type == :standard
        sys_type = StandardSys()
    end

    if isnothing(time_info)
        time_info = TimeInfo(0, 0.0)
    end

    num_forces_slices = 1
    if int_cfg.device isa Threaded
        num_forces_slices = Threads.nthreads()
    end

    positions = get_particles_pos(state)
    num_p = length(positions)
    forces = SVector{num_forces_slices, Vector{SVector{ND, T}}}([
        Vector{SVector{ND, T}}(undef, num_p) for _ in 1:num_forces_slices
    ])

    if isnothing(chunks)
        chunks = get_chunks(int_cfg.chunks_cfg, space_cfg, positions, dynamic_cfg, state) 
    end

    if !isnothing(chunks)
        update_chunks!(chunks)
    end

    if isnothing(rng)
        rng=Random.GLOBAL_RNG
    end

    space_data = get_space_data(space_cfg)

    system = System(state, space_cfg, dynamic_cfg, int_cfg, chunks, forces, space_data, time_info, info, debug_info, sys_type, rng)
    system_setup(system)
    return system
end

system_setup(system) = system_setup(system.type, system)
function system_setup(sys_type, system) 
    system_base_setup(sys_type, system)
    system_end_setup(sys_type, system)
end
function system_base_setup(sys_type, system) end
function system_end_setup(sys_type, system) end

reset_time(system) = reset(system.time_info)

# @inline get_forces(system) = @view system.forces[:, :, 1]
@inline get_forces(system) = system.forces[1]

function clean_movable_objects_forces!(movable_objects) end
function clean_movable_objects_forces!(movable_objects::Vector{M}) where M <: MovableObject
    zero_force = zero(movable_objects[1].force)
    for object in movable_objects
        object.force = zero_force
    end
end
clean_movable_objects_forces!(system::System) = clean_movable_objects_forces!(get_movable_objects(system.state))

@inline function clean_forces!(system)
    for f in system.forces
        f .= Scalar(zero(eltype(f)))
    end
    clean_movable_objects_forces!(system)
end

Configs.particle_radius(system::System) = particle_radius(system.dynamic_cfg)

function particles_radius(dynamic_cfg, state)
    p_radius = particle_radius(dynamic_cfg)
    if p_radius isa Number
        return fill(p_radius, get_num_total_particles(state))
    else
        return p_radius
    end
end
particles_radius(system::System) = particles_radius(system.dynamic_cfg, system.state)

get_particle_radius(dynamic_cfg, state, idx) = particle_radius(dynamic_cfg)
get_particle_radius(system::System, idx) = get_particle_radius(system.dynamic_cfg, system.state, idx)

get_entity_radius(dynamic_cfg, state, idx) = get_particle_radius(dynamic_cfg, state, idx)
get_entity_radius(system::System, idx) = get_entity_radius(system.dynamic_cfg, system.state, idx)

@inline is_valid_pair(state::State, dynamic_cfg, i, j) = true
@inline is_valid_pair(system, i, j) = is_valid_pair(system.state, system.dynamic_cfg, i, j)

get_particle_vel(system, id) = get_particle_vel(system.dynamic_cfg, system.state, system, id)
get_particle_vel(dynamic_cfg, state::SecondLawState, system, id) = state.vel[id]
function get_particle_vel(dynamic_cfg::SzaboCfg, state::SelfPropelledState, system, id)
    pol_angle = States.get_particle_pol(state, id)
    pol = SVector(cos(pol_angle), sin(pol_angle))
    force = get_forces(system)[id]
    return dynamic_cfg.vo * pol + dynamic_cfg.mobility * force
end

get_entity_vel(dynamic_cfg, state, system, id) = get_particle_vel(dynamic_cfg, state, system, id)
@inline get_entity_vel(system, id) = get_entity_vel(system.dynamic_cfg, system.state, system, id)


States.get_particles_pos(system::System) = get_particles_pos(system.state)

States.get_entity_pos(state, system, id) = get_entity_pos(state, id)
States.get_entities_pos(state, system) = get_entities_pos(state)
States.get_entity_pos(system::System, id) = get_entity_pos(system.state, system, id)
States.get_entities_pos(system::System) = get_entities_pos(system.state, system)

States.get_num_total_particles(system::System) = get_num_total_particles(system.state)

States.get_particles_ids(system::System) = get_particles_ids(system.state)
States.get_entities_ids(system::System) = get_entities_ids(system.state)

States.update_ids!(system::System) = update_ids!(system.state)

States.add_force_to_entity!(system, f, eid) = add_force_to_entity!(system.state, get_forces(system), f, eid) 

function system_deepcopy(system, sys_type)
    System(
        state=deepcopy(system.state),
        space_cfg=deepcopy(system.space_cfg),
        dynamic_cfg=deepcopy(system.dynamic_cfg),
        int_cfg=deepcopy(system.int_cfg),
        info=deepcopy(system.info),
        debug_info=deepcopy(system.debug_info),
        time_info=deepcopy(system.time_info),
        sys_type=sys_type,
        rng=deepcopy(system.rng),
    )
end

Base.deepcopy(system::System) = system_deepcopy(system, system.type)

end
