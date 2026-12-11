# Launched on several MPI ranks (panarctic.jl with [parallel] partition): which rank this process is, read from the
# launcher's environment before MPI starts, and a logger that keeps the log readable: information from rank 0 only,
# warnings and errors from every rank, marked with their rank. A single process (plotting, analysis) is unchanged.
using Logging

launched_ranks = parse(Int, get(ENV, "OMPI_COMM_WORLD_SIZE", get(ENV, "PMI_SIZE", get(ENV, "SLURM_NTASKS", "1"))))
launched_rank  = parse(Int, get(ENV, "OMPI_COMM_WORLD_RANK", get(ENV, "PMI_RANK", get(ENV, "SLURM_PROCID", "0"))))

struct RankLogger{L} <: AbstractLogger
    logger :: L
    rank   :: Int
end

Logging.min_enabled_level(l::RankLogger) = l.rank == 0 ? Logging.min_enabled_level(l.logger) : Logging.Warn
Logging.shouldlog(l::RankLogger, args...) = Logging.shouldlog(l.logger, args...)
Logging.catch_exceptions(l::RankLogger) = Logging.catch_exceptions(l.logger)
Logging.handle_message(l::RankLogger, level, message, args...; kwargs...) =
    Logging.handle_message(l.logger, level, level >= Logging.Warn ? "[rank $(l.rank)] $message" : message, args...; kwargs...)

launched_ranks > 1 && global_logger(RankLogger(global_logger(), launched_rank))
