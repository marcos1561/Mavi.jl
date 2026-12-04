# ==
# Maskers
# ==
skip_entity(masker::Mavi.Configs.GeometryCfg, cm_i, entity_id, system) = !Mavi.Configs.is_inside(cm_i, masker)

# ==
# Field Quantity
# ==

abstract type FieldQuantityCfg end
MaviSerder.StructTypes.StructType(::Type{T}) where T <: FieldQuantityCfg = MaviSerder.StructTypes.Struct()

function get_quantity_state(q_cfg, max_num_entities, num_collects, NumT, system)
    shape = get_quantity_shape(q_cfg, system)
    N = 2 + length(shape)
    return Array{NumT, N}(undef, shape..., max_num_entities, num_collects)
end

get_default_name(a::Type{FieldQuantityCfg}) = throw(ArgumentError("not implemented for $a"))

# function load_quantity_data(::Type{FieldQuantityCfg}, path)
#     return deserialize(joinpath(path, "data.bin"))
# end

struct PosCfg <: FieldQuantityCfg end
get_default_name(::Type{PosCfg}) = "pos"

function collect_quantity(q_cfg::PosCfg, q_state, state, valid_entities_ids, collect_flag, system)
    if !collect_flag
        return
    end

    current_id = state.current_id
    for (idx, i) in enumerate(valid_entities_ids)
        q_state[:, idx, current_id] .= Mavi.States.get_entity_pos(system, i)
    end
end

get_quantity_shape(q_cfg::PosCfg, system) = (length(system.state.pos[1]),)


struct VelCfg <: FieldQuantityCfg end
get_default_name(::Type{VelCfg}) = "vel"

function collect_quantity(q_cfg::VelCfg, q_state, state, valid_entities_ids, collect_flag, system)
    if !collect_flag
        return
    end

    current_id = state.current_id
    for (idx, i) in enumerate(valid_entities_ids)
        q_state[:, idx, current_id] .= Mavi.Systems.get_entity_vel(system, i)
    end
end

get_quantity_shape(q_cfg::VelCfg, system) = get_quantity_shape(PosCfg(), system)


struct PolCfg <: FieldQuantityCfg end
get_default_name(::Type{PolCfg}) = "pol"

function collect_quantity(q_cfg::PolCfg, q_state, state, valid_entities_ids, collect_flag, system)
    if !collect_flag
        return
    end

    current_id = state.current_id
    for (idx, i) in enumerate(valid_entities_ids)
        q_state[:, idx, current_id] .= Mavi.States.get_entity_pol(system.state, i)
    end
end

get_quantity_shape(q_cfg::PolCfg, system) = (1,)

"""
    UidCfg()

Collect persistent entity IDs under the default name `"uid"`. Values are stored
as `Int` in an array of size `(1, max_num_entities, num_collects)`, aligned with
the other quantities and `col.state.ids`. Only the first
`col.state.num_entities[k]` entities of sample `k` are valid.

For variable-population rings, record `rings_ids.uids` so that a reused ring
index receives a different ID. For fixed populations, use the entity index.
Other variable-population states must implement `Mavi.States.get_entity_uid`.
"""
struct UidCfg <: FieldQuantityCfg end
get_default_name(::Type{UidCfg}) = "uid"
get_quantity_shape(::UidCfg, system) = (1,)

function get_quantity_state(q_cfg::UidCfg, max_num_entities, num_collects, NumT, system)
    return Array{Int, 3}(undef, 1, max_num_entities, num_collects)
end

function collect_quantity(::UidCfg, q_state, state, valid_entities_ids, collect_flag, system)
    if !collect_flag
        return
    end

    for (idx, i) in enumerate(valid_entities_ids)
        q_state[1, idx, state.current_id] = Mavi.States.get_entity_uid(system.state, i)
    end
end

# ==
# Field Quantities
# ==

struct FieldQuantitiesCfg{S, FG, M}  <: ColCfg
    sampler::S
    masker::M
    cfgs::FG
    names::Vector{String}
    max_num_entities::Int
end
function FieldQuantitiesCfg(; sampler, masker, cfgs, max_num_entities)
    if cfgs isa FieldQuantityCfg
        cfgs = Dict(get_default_name(typeof(cfgs))=>cfgs)
    elseif cfgs isa Vector
        cfgs = Dict(get_default_name(typeof(c)) => c for c in cfgs)
    end
    
    if !(cfgs isa Dict)
        throw(ArgumentError("`cfgs` must be one of the following: `FieldQuantityCfg`, `Vector{FieldQuantityCfg}` or  `Dict{String, FieldQuantityCfg}`, but it is $(typeof(cfgs))"))
    end

    @show cfgs

    cfg_list = Tuple(values(cfgs))
    names = string.(keys(cfgs))

    FieldQuantitiesCfg(sampler, masker, cfg_list, names, max_num_entities)
end

function get_collector(col_cfg::FieldQuantitiesCfg, exp_cfg::ExperimentCfg, system::System, state=nothing)
    if isnothing(state)
        q_states = []

        ti = system.time_info.time
        current_i = get_first_collect_index(col_cfg.sampler, ti)
        sampler = get_sampler(col_cfg.sampler; current_i=current_i)
        num_collects = get_num_collects(sampler.cfg, exp_cfg.tf, ti)

        NumT = eltype(system.state.pos[1])
        for q_cfg in col_cfg.cfgs
            push!(q_states, get_quantity_state(
                q_cfg, col_cfg.max_num_entities, num_collects, NumT, system
            ))
        end
        ids = Array{Int, 2}(undef, col_cfg.max_num_entities, num_collects)
        
        NumT = typeof(system.time_info.time)
        state = FieldQuantitiesState(
            sampler, Tuple(q_states), ids, Int[], Bool[], NumT[], 0, num_collects,
        )
    end

    FieldQuantitiesCol(col_cfg, state)
end

mutable struct FieldQuantitiesState{S, QS, T}  <: ColState
    sampler::S
    quantities_states::QS
    ids::Matrix{Int}
    # valid_entities_ids::ValidEntitiesIds
    num_entities::Vector{Int}
    # One flag per collected sample, true when matching entities did not fit.
    overflow::Vector{Bool}
    times::Vector{T}
    current_id::Int
    num_collects::Int
end

struct FieldQuantitiesCol{C, S} <: Collector
    cfg::C
    state::S
end

function collect(col::FieldQuantitiesCol, system; force_collect=false)
    time_info = system.time_info
    state = col.state

    collect_sampler = to_collect(state.sampler, time_info)
    collect_flag = (collect_sampler || force_collect) && (state.current_id < state.num_collects)

    if collect_sampler
        update_sampler(state.sampler, time_info)
    end

    space_cfg = system.space_cfg
    main_space_cfg = Mavi.Configs.SpaceCfg(
        wall_type = Mavi.Configs.get_main_wall(space_cfg),
        geometry_cfg = Mavi.Configs.get_main_geometry(space_cfg),
    )

    if collect_flag
        state.current_id += 1
        num_valid = 0
        has_overflow = false
        ids = @view state.ids[:, state.current_id]
        max_num_entities = col.cfg.max_num_entities
        for entity_id in Mavi.States.get_entities_ids(system)
            cm_i = Mavi.States.get_entity_pos(system, entity_id)
            cm_i = Mavi.Configs.wrap_position(cm_i, main_space_cfg)
            if skip_entity(col.cfg.masker, cm_i, entity_id, system)
                continue
            end
            
            if num_valid >= max_num_entities
                has_overflow = true
                break
            end

            num_valid += 1
            ids[num_valid] = entity_id
        end

        push!(state.times, time_info.time)
        push!(state.num_entities, num_valid)
        push!(state.overflow, has_overflow)
    end

    current_id = state.current_id
    valid_entities_ids = if current_id == 0
        Int[]
    else
        @view state.ids[1:state.num_entities[current_id], current_id]
    end
    for (q_cfg, q_state) in zip(col.cfg.cfgs, col.state.quantities_states)
        collect_quantity(q_cfg, q_state, state, valid_entities_ids, collect_flag, system)
    end

    # if collect_flag
    #     num_entities = length(valid_entities_ids)
    #     push!(state.times, system.time_info.time)
    #     push!(state.num_entities, num_entities)
    #     state.ids[1:num_entities, state.current_id] = valid_entities_ids 
    #     state.current_id += 1
    # end
end

function save_data(col::FieldQuantitiesCol, path)
    T_string = string(typeof(col.cfg))
    serialize(joinpath(path, "cfg_type.bin"), T_string)
    serialize(joinpath(path, "data.bin"), col)
end

function load_data(::Type{C}, path) where C <: FieldQuantitiesCfg
    deserialize(joinpath(path, "data.bin"))
end
