"""
    MaxStepCfg(; sampler_cfg)

At each scheduled sample, snapshot the particle positions. On the next integration
step, record the maximum Euclidean displacement from that snapshot. Other steps
do not access particle positions. Call `collect` after every integration step,
as `run_experiment` does.

Each entry in `state.times` is the snapshot time, and `state.max_steps` measures
the immediately following integration step. A snapshot taken at the final time
remains pending until another integration step is performed.
Only particles present at both step endpoints contribute; a step with no matching
particles records `NaN`. Positions are used as stored, without periodic unwrapping.

Works with the general `Mavi.States` particle API. Particle indices must retain
their identity between steps; systems that reuse indices can specialize
`max_step_particle_key(state, particle_id)` to return `(index, generation)`.
"""
@kwdef struct MaxStepCfg{S<:SamplerCfg} <: ColCfg
    sampler_cfg::S
end

mutable struct MaxStepState{S, P, T, D} <: ColState
    sampler::S
    sample_pos::Dict{Tuple{Int, Int}, P}
    times::Vector{T}
    max_steps::Vector{D}
    pending_time::Union{Nothing, T}
    last_time::Union{Nothing, T}
end

struct MaxStepCol{C, S} <: Collector
    cfg::C
    state::S
end

max_step_particle_key(state, particle_id) = (particle_id, 0)

function get_collector(cfg::MaxStepCfg, ::ExperimentCfg, system::System, state=nothing)
    if !isnothing(state)
        return MaxStepCol(cfg, state)
    end

    t = system.time_info.time
    current_i = get_first_collect_index(cfg.sampler_cfg, t)
    sampler = get_sampler(cfg.sampler_cfg; current_i)
    P = eltype(Mavi.States.get_particles_pos(system.state))
    T = typeof(t)
    D = typeof(float(zero(eltype(P))))
    state = MaxStepState(
        sampler, Dict{Tuple{Int, Int}, P}(), T[], D[], nothing, nothing,
    )
    col = MaxStepCol(cfg, state)
    collect(col, system)
    return col
end

function collect(col::MaxStepCol, system::System)
    state = col.state
    time_info = system.time_info
    t = time_info.time
    if !isnothing(state.last_time) && t <= state.last_time
        return nothing
    end
    state.last_time = t
    collect_sample = to_collect(state.sampler, time_info)
    has_pending = !isnothing(state.pending_time)
    (has_pending || collect_sample) || return nothing

    if has_pending
        max_step_sq = zero(eltype(state.max_steps))
        has_common_particle = false
        for particle_id in Mavi.States.get_particles_ids(system.state)
            key = max_step_particle_key(system.state, particle_id)
            if haskey(state.sample_pos, key)
                pos = Mavi.States.get_particle_pos(system.state, particle_id)
                step_sq = sum(abs2, pos - state.sample_pos[key])
                max_step_sq = max(max_step_sq, step_sq)
                has_common_particle = true
            end
        end
        push!(state.times, state.pending_time)
        push!(state.max_steps, has_common_particle ? sqrt(max_step_sq) : NaN)
        state.pending_time = nothing
    end

    if collect_sample
        empty!(state.sample_pos)
        for particle_id in Mavi.States.get_particles_ids(system.state)
            key = max_step_particle_key(system.state, particle_id)
            pos = Mavi.States.get_particle_pos(system.state, particle_id)
            state.sample_pos[key] = copy(pos)
        end
        state.pending_time = t
        update_sampler(state.sampler, time_info)
    end
    return nothing
end
