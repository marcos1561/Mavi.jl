module Experiments

export Experiment, ExperimentCfg, CheckpointCfg, run_experiment, load_experiment
export ExperimentBatch, run_experiment_batch, add_experiments, load_experiment_batch, load_experiment_batch_values, set_final_time, load_experiment_configs
export DelayedCfg, ManyColsCfg
export CartesianProdVals, VectorVals, CurveVals, EnsembleValues
export get_all_exp_value, get_exp_value, indices_with_fixed, get_exp_range, add_exp_values!, ensemble_get_system_func
export load_data
export MaxStepCfg

using Serialization, JSON3, Setfield, DataStructures, Dates
using Base.Threads
import StructTypes

import Mavi
using Mavi.Systems
using Mavi.MaviSerder
using Mavi.Errors
using Mavi.Integration: get_step_function, system_initialization

using Mavi.Utils.Progress

# Module Configs
COL_DIRNAME = "data"
FINAL_STATE_NAME = "final_state"
CHECKPOINT_DIRNAME = "checkpoint"
CHECKPOINT_INFO_NAME = "checkpoint_info.bin"
EXP_COL_CONFIGS_NAME = "experiment_configs.json"
COL_CFG_TYPE_FILENAME = "cfg_type.bin"
COL_FILENAME = "col.bin"

include("./collectors/samplers.jl")

abstract type ColCfg end
abstract type ColState end
abstract type Collector end

# TODO: Em alguns `get_collector` a coleta é feita de forma forçada, no entanto, isso não
# deve ser feito quando um checkpoint é carregado, ou seja, a coleta forçada apenas deve
# ocorrer quando o coletor é criada pela primeira vez, fora de `get_collector`.

function get_collector(col_cfg::ColCfg, exp_cfg, system, state=nothing) end
collect(col::Collector, system, args...; kwarg...)  = throw(NotImplementedError(col))
function final_collect(col::Collector, system) end

save_data(col::Collector, path) = serialize(joinpath(path, COL_FILENAME), col)

function load_data(path)
    # T_string = string(deserialize(joinpath(path, COL_CFG_TYPE_FILENAME)))
    # T = eval(Meta.parse(T_string))
    T = MaviSerder.eval_saved_expression(deserialize(joinpath(path, COL_CFG_TYPE_FILENAME)))
    load_data(T, path)
end
load_data(::Type{C}, path) where C <: ColCfg = deserialize(joinpath(path, COL_FILENAME))

stop_col_func(col::Collector) = false

create_data_path(::Collector, path) = mkpath(path)

function save_col_cfg_type(col::Collector, path)
    col_cfg = col.cfg
    # COL_CFG_T_string = string(typeof(col_cfg))
    COL_CFG_T_string = MaviSerder.get_obj_save_data_json(col_cfg).type
    serialize(joinpath(path, COL_CFG_TYPE_FILENAME), COL_CFG_T_string)
end

# = 
# Experiment
# = 

@kwdef struct CheckpointCfg
    delta_time::Float64
    save_data::Bool=false
end

mutable struct Checkpoint
    last_used::String
    last_time::Float64
    is_valid::Dict{String, Bool}
end
Checkpoint(last_time) = Checkpoint("2",  last_time, Dict("1"=>false, "2"=>false))

@kwdef struct ExperimentCfg 
    tf::Float64
    root::String
    save_final_state::Bool=true
    checkpoint_cfg::Union{Nothing, CheckpointCfg}=nothing
end

struct Experiment{S<:System, F<:Union{Nothing, Function}, C<:Union{Nothing, Checkpoint}} 
    cfg::ExperimentCfg
    col::Collector
    system::S
    custom_step::F
    checkpoint::C
end
function Experiment(
    cfg::ExperimentCfg, col_cfg::ColCfg, system::System, 
    custom_step=nothing)
    
    if isnothing(custom_step)
        custom_step = get_step_function(system.type, system)
    end

    checkpoint = nothing
    if !isnothing(cfg.checkpoint_cfg)
        checkpoint = Checkpoint(system.time_info.time)
    end

    Experiment(cfg, get_collector(col_cfg, cfg, system), system, custom_step, checkpoint)
end

save_experiment_configs(experiment::Experiment) = save_experiment_configs(
    experiment.col.cfg, experiment.cfg
)

function save_experiment_configs(col_cfg, exp_cfg)
    open(joinpath(exp_cfg.root, EXP_COL_CONFIGS_NAME), "w") do io
        JSON3.pretty(io, 
            Dict(
                "experiment" => get_obj_save_data_json(exp_cfg), 
                "collector" => get_obj_save_data_json(col_cfg), 
            ),
        )
    end
end

function run_experiment(experiment::Experiment, stop_func=nothing; prog_kwargs=nothing, save_system_on_error=true)
    if isnothing(prog_kwargs)
        prog_kwargs = ()
    end

    system = experiment.system
    col = experiment.col
    cfg = experiment.cfg

    if isnothing(stop_func)
        stop_func = (system) -> false
    end
    
    save_system_configs(system, cfg.root)
    save_experiment_configs(experiment)
    
    col_path = joinpath(cfg.root, COL_DIRNAME)
    create_data_path(col, col_path)
    save_col_cfg_type(col, col_path)

    if !isnothing(experiment.checkpoint)
        mkpath(joinpath(cfg.root, CHECKPOINT_DIRNAME, "1"))
        mkpath(joinpath(cfg.root, CHECKPOINT_DIRNAME, "2"))
    end

    experiment_step! = experiment.custom_step
    if isnothing(experiment_step!)
        experiment_step! = get_step_function(system)
    end

    prog = ProgContinuos(init=system.time_info.time, final=cfg.tf; prog_kwargs...)

    try
        system_initialization(system)
        while system.time_info.time < cfg.tf
            experiment_step!(system)
            collect(col, system)
            check_checkpoint(cfg.checkpoint_cfg, experiment)
            show_progress(prog, system.time_info.time)

            if stop_col_func(col)
                break
            end

            if stop_func(system)
                break
            end
        end
        final_collect(col, system)
        save_data(col, col_path)
        check_checkpoint(cfg.checkpoint_cfg, experiment, force_save=true)
    catch err
        if save_system_on_error
            exp_root = experiment.cfg.root
            save_system(experiment.system, mkpath(joinpath(exp_root, "error_system")))
            save_data(experiment.col, mkpath(joinpath(exp_root, "error_col")))
        end
        rethrow()
    end

    if cfg.save_final_state
        save_system(system, joinpath(cfg.root, FINAL_STATE_NAME))
        # save_component_serial(system.state, cfg.root, FINAL_STATE_NAME)
    end

    show_finish(prog)

    open(joinpath(cfg.root, ".done"), "w") do f
        write(f, "Experiment concluded on $(Dates.now())\n")
    end
    
    return
end

abstract type ExpValues end

Base.length(exp_values::ExpValues) = length(exp_values.values)
Base.eachindex(exp_values::ExpValues) = eachindex(exp_values.values)
get_exp_value(exp_values::ExpValues, idx) = exp_values.values[idx] 
get_all_exp_value(exp_values::ExpValues) = exp_values.values 
get_system_outer(exp_values::ExpValues, init_system, idx, get_system) = get_system(
    init_system, get_exp_value(exp_values, idx), idx
)

function add_exp_values!(exp_values::ExpValues, new_vals)
    for v in new_vals
        push!(exp_values.values, v)
    end
end

struct VectorVals{T} <: ExpValues 
    values::Vector{T}
end

struct CartesianProdVals{RT, V} <: ExpValues
    names::Vector{Symbol}
    ranges::Vector{RT}
    values::V
end
function CartesianProdVals(; names, ranges)
    prod = Base.collect(Iterators.product(ranges...))
    CartesianProdVals(names, ranges, vec(prod))
end

function indices_with_fixed(exp_values::CartesianProdVals, fixed::Dict{Symbol, Int})
    name_to_idx = Dict(s => i for (i, s) in enumerate(exp_values.names))
    fixed_values = Dict(name_to_idx[n] => exp_values.ranges[name_to_idx[n]][i] for (n, i) in pairs(fixed))
    result = Int[]
    for (idx, val) in enumerate(exp_values.values)
        if all(val[k] == v for (k, v) in fixed_values)
            push!(result, idx)
        end
    end
    return result
end

function get_exp_value(exp_values::CartesianProdVals, idx, name::Symbol)
    name_to_idx = Dict(s => i for (i, s) in enumerate(exp_values.names))
    return exp_values.values[idx][name_to_idx[name]]
end

function add_exp_values!(exp_values::CartesianProdVals, name, new_vals)
    ranges_for_new_values = []
    # ranges_new = []
    for (idx, r) in enumerate(exp_values.ranges)
        if exp_values.names[idx] == name
            push!(ranges_for_new_values, new_vals)
            exp_values.ranges[idx] = vcat(r, new_vals)
            # push!(ranges_new, vcat(r, new_vals))
        else
            push!(ranges_for_new_values, r)
            # push!(ranges_new, r)
        end
    end

    extra_values = vec(Base.collect(Iterators.product(ranges_for_new_values...)))
    append!(exp_values.values, extra_values)
    return exp_values
    # return CartesianProdVals(
    #     exp_values.names,
    #     ranges_new,
    #     vcat(exp_values.values, extra_values),
    # )
end

function get_exp_range(exp_values::CartesianProdVals, name) 
    name_to_idx = Dict(s => i for (i, s) in enumerate(exp_values.names))
    return exp_values.ranges[name_to_idx[name]]
end

struct CurveVals{T1, T2, V} <: ExpValues
    parameter_name::Union{Symbol, Nothing}
    parameter_range::Vector{T1}
    curve_values::Vector{Vector{T2}}
    values_idx::Vector{Tuple{Int, Int}}
    values::V
end
function CurveVals(; parameter_range, curve_values, parameter_name=nothing)
    if length(parameter_range) != length(curve_values)
        error("Length of parameter_range ($(length(parameter_range))) must match length of curve_values ($(length(curve_values)))")
    end
    
    parameter_range = Base.collect(parameter_range)
    curve_values_new = Vector{eltype(curve_values[1])}[]
    for c_values in curve_values
        push!(curve_values_new, Base.collect(c_values))
    end
    curve_values = curve_values_new

    values = Tuple{eltype(parameter_range), eltype(curve_values[1])}[]
    values_idx = Tuple{Int, Int}[]
    for (p_idx, p) in enumerate(parameter_range)
        for (c_idx, c_value) in enumerate(curve_values[p_idx])
            push!(values, (p, c_value))
            push!(values_idx, (p_idx, c_idx))
        end
    end

    CurveVals(parameter_name, parameter_range, curve_values, values_idx, values)
end

function add_curve_values!(exp_values::CurveVals; parameter_idx, new_values)
    c_values = exp_values.curve_values[parameter_idx]
    values = exp_values.values
    values_idx = exp_values.values_idx
    par_value = exp_values.parameter_range[parameter_idx]
    for nv in new_values
        if nv in c_values
            continue
        end 
        push!(c_values, nv)
        push!(values, (par_value, nv))
        push!(values_idx, (parameter_idx, length(c_values)))
    end
end

function add_new_curve!(exp_values::CurveVals; parameter_value, curve_values)
    push!(exp_values.parameter_range, parameter_value)
    push!(exp_values.curve_values, curve_values)

    values = exp_values.values
    values_idx = exp_values.values_idx

    par_idx = length(exp_values.parameter_range)
    for (c_idx, c_value) in enumerate(curve_values)
        push!(values, (parameter_value, c_value))
        push!(values_idx, (par_idx, c_idx))
    end
end

function curve_indices(exp_values::CurveVals, parameter_idx)
    exp_indices = []
    for (exp_idx, v_idx) in enumerate(exp_values.values_idx)
        if v_idx[1] == parameter_idx
            push!(exp_indices, exp_idx)
        end
    end

    return exp_indices
end

function curve_values(exp_values::CurveVals, parameter_idx)
    exp_values.curve_values[parameter_idx]
end

"Merge v2 into v1"
function merge!(v1::CurveVals, v2::CurveVals)
    for (v, cv) in zip(v2.parameter_range, v2.curve_values)
        add_new_curve!(v1, parameter_value=v, curve_values=cv)
    end
end

function EnsembleValues(;ensemble_path::Union{String, Vector{String}, Vector{Vector{String}}}, parameter_range, parameter_name=nothing)
    if ensemble_path isa String
        path_list = filter(isdir, readdir(ensemble_path, join=true))
        curve_values = [copy(path_list) for _ in 1:length(parameter_range)]
    elseif ensemble_path isa Vector{String}
        n_par = length(parameter_range)
        n_ens = length(ensemble_path)
        if n_ens != n_par
            error("If `ensemble_path` is a `Vector`, then its length must me `length(parameter_range)=$n_par`, but it is $n_ens.")
        end
        curve_values = [filter(isdir, readdir(p, join=true)) for p in ensemble_path]
    else
        n_par = length(parameter_range)
        n_ens = length(ensemble_path)
        if n_ens != n_par
            error("If `ensemble_path` is a `Vector`, then its length must me `length(parameter_range)=$n_par`, but it is $n_ens.")
        end
        curve_values = ensemble_path
    end

    CurveVals(
        parameter_range=parameter_range,
        curve_values=curve_values,
        parameter_name=parameter_name
    )
end

function ensemble_get_system_func(get_system)
    function func(_, exp_value, idx)
        init_system = load_system(exp_value[2])
        return get_system(init_system, exp_value[1], idx)
    end
end

struct ExperimentBatch{C<:ColCfg, S<:System, V, F}
    exp_cfg::ExperimentCfg
    col_cfg::C
    init_system::S
    values::V
    custom_step::F
end
function ExperimentBatch(; exp_cfg, col_cfg, init_system, values, custom_step=nothing)
    if isnothing(custom_step)
        custom_step = get_step_function(init_system.type, init_system)
    end

    if values isa Union{Vector, LinRange}
        values = VectorVals(Base.collect(values))
    end

    ExperimentBatch(exp_cfg, col_cfg, init_system, values, custom_step)
end

function add_experiments(experiment_batch::ExperimentBatch, extra_values)
    add_exp_values!(experiment_batch.values, extra_values)
    # new_values = vcat(experiment_batch.values, extra_values)

    # ExperimentBatch(
    #     experiment_batch.exp_cfg,
    #     experiment_batch.col_cfg,
    #     experiment_batch.init_system,
    #     new_values,
    #     experiment_batch.custom_step,
    # ) 
end

function set_final_time(experiment::Experiment, tf)
    experiment = @set experiment.cfg.tf = tf
    
    done_path = joinpath(experiment.cfg.root, ".done")
    if isfile(done_path)
        rm(done_path)
    end

    save_experiment_configs(experiment)

    return experiment
end

function set_final_time(experiment_batch::ExperimentBatch, tf)
    experiment_batch = @set experiment_batch.exp_cfg.tf = tf

    root = experiment_batch.exp_cfg.root 
    for entry in readdir(joinpath(root, "data"), join=true)
        done_path = joinpath(entry, ".done")
        if isfile(done_path)
            rm(done_path)
        end

        cfg_path = joinpath(entry, EXP_COL_CONFIGS_NAME)
        if isfile(cfg_path)
            configs = load_configs(cfg_path)
            exp_cfg = configs[:experiment]
            exp_cfg = @set exp_cfg.tf = tf
            save_experiment_configs(configs[:collector], exp_cfg)
        end
    end

    save_experiment_configs(
        experiment_batch.col_cfg,
        experiment_batch.exp_cfg,
    )

    return experiment_batch
end

abstract type LogType end

function experiment_log(logger::Nothing, idx, mssg; before=nothing) end
function experiment_log_error(logger::Nothing, idx, error, backtrace=nothing) end

struct SequencialLog{T} <: LogType 
    io::T
end
SequencialLog() = SequencialLog(stdout)

function experiment_log(logger::SequencialLog, idx, mssg; before=nothing)
    !isnothing(before) && println(before) 
    println(logger.io, "$idx: ", mssg)
end

function experiment_log_error(logger::SequencialLog, idx, error, backtrace=nothing)
    io = logger.io
    println(io, "Error in experiment $idx: $error")
    if !isnothing(backtrace)
        println(io, "Stacktrace:")
        showerror(io, error, backtrace)
    end
    println(io, "")
end

struct ThreadsLog <: LogType
    thread_id::Int
    log_file::String
end
function ThreadsLog(; thread_id, log_dir)
    mkpath(log_dir)
    log_file = joinpath(log_dir, "thread_$(thread_id).log")
    ThreadsLog(thread_id, log_file)
end

function experiment_log(logger::ThreadsLog, idx, mssg; before=nothing)
    open(logger.log_file, "a") do io
        experiment_log(SequencialLog(io), idx, mssg, before=before)
    end
end

function experiment_log_error(logger::ThreadsLog, idx, error, backtrace=nothing)
    open(logger.log_file, "a") do io
        experiment_log_error(SequencialLog(io), idx, error, backtrace)
    end
end

function run_experiment_batch(experiment_batch::ExperimentBatch, get_system, stop_func=nothing; verbose=true, use_threads=true)
    exp_cfg = experiment_batch.exp_cfg
    col_cfg = experiment_batch.col_cfg
    init_system = experiment_batch.init_system
    values = experiment_batch.values

    mkpath(exp_cfg.root)

    open(joinpath(exp_cfg.root, EXP_COL_CONFIGS_NAME), "w") do io
        JSON3.pretty(io, 
            Dict(
                "experiment" => get_obj_save_data_json(exp_cfg), 
                "collector" => get_obj_save_data_json(col_cfg), 
            ),
        )
    end
    serialize(joinpath(exp_cfg.root, "values.bin"), values)
    save_system(init_system, joinpath(exp_cfg.root, "init_system"))

    results = Vector{Union{Nothing, Exception}}(undef, length(values))

    t1 = time()

    logger = nothing

    if use_threads
        @threads for i in eachindex(values)
            if verbose
                logger = ThreadsLog(
                    thread_id=Threads.threadid(), 
                    log_dir=joinpath(exp_cfg.root, "logs"),
                )
            end
            process_experiment(i, experiment_batch, get_system, stop_func, results, logger)
        end
    else
        for i in eachindex(values)
            if verbose
                logger = SequencialLog()
            end
            process_experiment(i, experiment_batch, get_system, stop_func, results, logger)
        end
    end

    # Report results
    if verbose
        failed_experiments = findall(x -> x isa Exception, results)
        if !isempty(failed_experiments)
            println("\nFailed experiments: ", failed_experiments)
        end

        t2 = time()
        println("\nTotal time: ", Progress.seconds_to_hhmmss(t2 - t1))
    end
end

function process_experiment(idx, experiment_batch, get_system, stop_func, results, exp_logger)
    exp_cfg = experiment_batch.exp_cfg
    col_cfg = experiment_batch.col_cfg
    init_system = experiment_batch.init_system
    values = experiment_batch.values
    step_func = experiment_batch.custom_step
    
    try
        exp_root = joinpath(exp_cfg.root, "data", string(idx))
        done_path = joinpath(exp_root, ".done")
        
        if isfile(done_path)
            experiment_log(exp_logger, idx, "Experiment already completed")
            results[idx] = nothing
            return
        end
        
        experiment = nothing
        try
            experiment = load_experiment(exp_root, step_func)
            experiment_log(exp_logger, idx, "Experiment Loaded!")
        catch e
            exp_cfg_i = ExperimentCfg(
                tf=exp_cfg.tf,
                root=exp_root,
                save_final_state=exp_cfg.save_final_state,
                checkpoint_cfg=exp_cfg.checkpoint_cfg,
            )

            system = get_system_outer(values, init_system, idx, get_system)
            experiment = Experiment(
                exp_cfg_i, col_cfg, system, 
                step_func,
            )
        end
        
        try
            formatter = isnothing(exp_logger) ? SilenceFormatter() : NormalFormatter(string(idx))
            run_experiment(experiment, stop_func, prog_kwargs=(formatter=formatter,))
        catch e
            experiment_log(exp_logger, idx, "Error during experiment", before="\n")
            experiment_log_error(exp_logger, idx, e, catch_backtrace())
            
            # save_system(experiment.system, mkpath(joinpath(exp_root, "error_system")))
            # save_data(experiment.col, mkpath(joinpath(exp_root, "error_col")))
        end

        results[idx] = nothing
    catch e
        results[idx] = e
        experiment_log(exp_logger, idx, "Error setting up experiment", before="\n")
        experiment_log_error(exp_logger, idx, e, catch_backtrace())
    end
end

# = 
# Collectors Manager
# = 

@kwdef struct ManyColsCfg{C<:NamedTuple} <: ColCfg
    cfgs::C
end
# Preserve the JSON object shape for an empty collector configuration.
StructTypes.StructType(::Type{ManyColsCfg{NamedTuple{(), Tuple{}}}}) = StructTypes.CustomStruct()
StructTypes.lower(cfg::ManyColsCfg{NamedTuple{(), Tuple{}}}) = (; cfgs=cfg.cfgs)
StructTypes.construct(::Type{ManyColsCfg{NamedTuple{(), Tuple{}}}}, ::AbstractDict) = ManyColsCfg((;))

struct ManyColsState{S<:NamedTuple} <: ColState
    states::S
end

struct ManyCols{C, S, ColT<:NamedTuple} <: Collector
    cfg::ManyColsCfg{C}
    state::ManyColsState{S}
    cols::ColT
end

function get_collector(cfg::ManyColsCfg, exp_cfg::ExperimentCfg, system::System, state=nothing)
    cols = []
    cols_states = []
    for (col_name, col_cfg) in pairs(cfg.cfgs)
        col_state = nothing
        if !isnothing(state)
            col_state = state.states[col_name]
        end
        
        col = get_collector(col_cfg, exp_cfg, system, col_state)
        push!(cols, (col_name, col))
        push!(cols_states, (col_name, col.state))
    end

    ManyCols(cfg, ManyColsState(NamedTuple(cols_states)), NamedTuple(cols))
end

function collect(col::ManyCols, system::System)
    for col_i in values(col.cols)
        collect(col_i, system)
    end
end

function final_collect(col::ManyCols, system)
    for col_i in values(col.cols)
        final_collect(col_i, system)
    end
end

function create_data_path(col::ManyCols, path)
    for col_name in keys(col.cols)
        mkpath(joinpath(path, string(col_name)))
    end
end

function save_col_cfg_type(col::ManyCols, path)
    for (col_name, col) in pairs(col.cols)
        save_col_cfg_type(col, joinpath(path, string(col_name)))
    end
end

function save_data(col::ManyCols, path)
    for (col_name, col) in pairs(col.cols)
        col_path = mkpath(joinpath(path, string(col_name)))
        save_data(col, col_path)
    end
end

# function Exp.load_data(::Type{ManyCols}, path)
#     datas = Dict{String, Any}()
#     for path_i in readdir(path, join=true)
#         datas[basename(path_i)] = load_data( path_i)
#     end

#     deserialize(joinpath(path, "data.bin"))
# end


# =
# Delayed Collector
# = 

@kwdef struct DelayedCfg <: ColCfg 
    delay_time::Float64
end

mutable struct DelayedState{S} <: ColState 
    last_save_time::Float64
    sys_states::CircularBuffer{S}
end

struct DelayedCol{S} <: Collector 
    cfg::DelayedCfg
    state::DelayedState{S}
end
function get_collector(cfg::DelayedCfg, exp_cfg::ExperimentCfg, system::System, state=nothing)
    if isnothing(state)
        item = (deepcopy(system.time_info), deepcopy(system.state), deepcopy(system.rng))
        past_states = CircularBuffer{typeof(item)}(2)
        push!(past_states, item)
        state = DelayedState(system.time_info.time, past_states)
    end

    DelayedCol(cfg, state)
end

function collect(col::DelayedCol, system::System)
    t = system.time_info.time
    col_state = col.state
    time_to_last_save = t - col_state.last_save_time
    if time_to_last_save > col.cfg.delay_time
        col_state.last_save_time = t
        push!(col_state.sys_states,
            (deepcopy(system.time_info), deepcopy(system.state), deepcopy(system.rng))
        ) 
    end
end

function save_data(col::DelayedCol, path)
    times = [time_info.time for (time_info, _, _) in col.state.sys_states]
    idx = argmin(times)
    save_component_json(col.state.sys_states[idx][1], path, "time_info")
    save_component_serial(col.state.sys_states[idx][2], path, "state")
    serialize(joinpath(path, "state/rng.bin"), col.state.sys_states[idx][3])
end

# =
# Checkpoint
# =

function check_checkpoint(cp::Nothing, experiment; force_save=false) end

function check_checkpoint(cfg::CheckpointCfg, experiment; force_save=false) 
    cp = experiment.checkpoint
    t = experiment.system.time_info.time
    if !force_save && t - cp.last_time < cfg.delta_time
        return
    end
    cp.last_time = t

    cp_name = cp.last_used == "1" ? "2" : "1"
    cp_dir = joinpath(experiment.cfg.root, CHECKPOINT_DIRNAME) 
    path = joinpath(cp_dir, cp_name)

    cp.is_valid[cp_name] = false
    save_component_serial(experiment.system.state, path, "sys_state")
    serialize(joinpath(path, "sys_state/rng.bin"), experiment.system.rng)
    save_component_serial(experiment.system.time_info, path, "time_info")
    save_component_serial(experiment.col.state, path, "col_state")
    
    if cfg.save_data
        exp_cfg = experiment.cfg
        save_data(experiment.col, joinpath(exp_cfg.root, COL_DIRNAME))
    end

    cp.is_valid[cp_name] = true
    cp.last_used = cp_name

    cp_path = joinpath(cp_dir, CHECKPOINT_INFO_NAME)
    cp_path_temp = cp_path * ".tmp"
    # serialize(joinpath(cp_dir, CHECKPOINT_INFO_NAME), cp)
    serialize(cp_path_temp, cp)
    mv(cp_path_temp, cp_path, force=true)
end

function load_experiment_configs(path)
    configs = convert(Dict{Symbol, Any}, JSON3.read(joinpath(path, EXP_COL_CONFIGS_NAME)))
    load_dic_configs(configs)
end

function get_checkpoint_info(root)
    cp_path = joinpath(root, CHECKPOINT_DIRNAME, CHECKPOINT_INFO_NAME)
    if !isfile(cp_path)
        error("Checkpoint info file does not exist at $cp_path")
    end
    return deserialize(cp_path)
end

get_checkpoint_path(root) = get_checkpoint_path(root, get_checkpoint_info(root))
function get_checkpoint_path(root, cp_info)
    cp_name = cp_info.last_used
    if !cp_info.is_valid[cp_name]
        cp_name = cp_name == "1" ? "2" : "1"
        if !cp_info.is_valid[cp_name]
            error("Every checkpoint is corrupted!")
        end
    end
        
    return joinpath(root, CHECKPOINT_DIRNAME, cp_name)
end

function load_experiment(root, custom_step=nothing)
    # cp_path = joinpath(root, CHECKPOINT_DIRNAME, CHECKPOINT_INFO_NAME)
    # if !isfile(cp_path)
    #     error("Checkpoint info file does not exist at $cp_path")
    # end
    # cp_info::Checkpoint = deserialize(cp_path)

    # cp_name = cp_info.last_used
    # if !cp_info.is_valid[cp_name]
    #     cp_name = cp_name == "1" ? "2" : "1"
    #     if !cp_info.is_valid[cp_name]
    #         error("Every checkpoint is corrupted!")
    #     end
    # end
        
    # path = joinpath(root, CHECKPOINT_DIRNAME, cp_name)
    cp_info = get_checkpoint_info(root)
    path = get_checkpoint_path(root, cp_info)

    configs_path = joinpath(root, EXP_COL_CONFIGS_NAME)
    configs = convert(Dict{Symbol, Any}, JSON3.read(configs_path))
    configs = load_dic_configs(configs, configs_path)
    exp_cfg = configs[:experiment] 
    col_cfg = configs[:collector] 
    
    exp_cfg = @set exp_cfg.root = root 

    system = load_system(joinpath(root, "configs.json"), joinpath(path, "sys_state"), joinpath(path, "time_info"))
    col_state = load_component_serial(joinpath(path, "col_state"))

    col = get_collector(col_cfg, exp_cfg, system, col_state)

    return Experiment(exp_cfg, col, system, custom_step, cp_info)
end

function load_experiment_batch(root, custom_step=nothing)
    configs = convert(Dict{Symbol, Any}, JSON3.read(joinpath(root, EXP_COL_CONFIGS_NAME)))
    configs = load_dic_configs(configs)
    exp_cfg = configs[:experiment] 
    col_cfg = configs[:collector] 
    values = deserialize(joinpath(root, "values.bin"))
    init_system = load_system(joinpath(root, "init_system"))

    if exp_cfg.root != root
        exp_cfg = @set exp_cfg.root = root
        for entry in readdir(joinpath(root, "data"), join=true)
            cfg_path = joinpath(entry, EXP_COL_CONFIGS_NAME)
            if isfile(cfg_path)
                configs = load_configs(cfg_path)
                exp_cfg_i = configs[:experiment]
                exp_cfg_i = @set exp_cfg_i.root = entry
                save_experiment_configs(configs[:collector], exp_cfg_i)
            end
        end
    end

    ExperimentBatch(
        exp_cfg=exp_cfg, col_cfg=col_cfg,
        init_system=init_system, values=values,
        custom_step=custom_step,
    )
end
    
function load_experiment_batch_values(root)
    return deserialize(joinpath(root, "values.bin"))
end

include("collectors/field_quantities.jl")
include("collectors/max_step.jl")

end # Collectors
