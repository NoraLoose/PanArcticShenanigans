# A Julia session that stays up between tests, so that compiling (~30 min) is paid once; started and
# driven by session.sh. Each request is Julia code in session/<name>/request_<n>.jl; every rank runs it
# in Main, as if typed in the REPL, then writes session/<name>/done_<n>_<rank>. No MPI here: under
# mpiexec each rank waits for the same files, and the code it runs does its own communication.

session_name = ARGS[1]
session_dir  = joinpath(pwd(), "session", session_name)
session_rank = parse(Int, get(ENV, "OMPI_COMM_WORLD_RANK", get(ENV, "PMI_RANK", "0")))
session_size = parse(Int, get(ENV, "OMPI_COMM_WORLD_SIZE", get(ENV, "PMI_SIZE", "1")))
session_rank == 0 && write(joinpath(session_dir, "size"), string(session_size))

# The tests (halos_test.jl, ocean_only_test.jl) call this instead of exit() when it is defined
struct TestDone <: Exception end
end_of_test() = throw(TestDone())

function serve_requests()
    logger = Base.CoreLogging.global_logger()   # panarctic.jl wraps it for the ranks; unwrapped again before each request
    n = 0
    session_rank == 0 && @info "[session $session_name] ready ($session_size rank(s)): bash session.sh run $session_name <config.toml or code>"
    while true
        n += 1
        request = joinpath(session_dir, "request_$n.jl")
        while !isfile(request)
            sleep(1)
        end
        code = read(request, String)
        done = joinpath(session_dir, "done_$(n)_$(session_rank)")
        if strip(code) == "stop"
            write(done, "stopped\n")
            return nothing
        end
        Base.CoreLogging.global_logger(logger)
        GC.gc(true)
        start = time()
        status = "ok"
        try
            # relative includes in the request resolve from the folder the session started in
            Base.invokelatest(include_string, Main, code, joinpath(pwd(), "session_request_$n.jl"))
        catch error
            cause = error
            while cause isa LoadError
                cause = cause.error
            end
            if !(cause isa TestDone)
                status = "error: " * first(sprint(showerror, cause), 300)
                @error "[session $session_name] request $n failed on rank $session_rank" exception = (error, catch_backtrace())
            end
        end
        write(done, "request $n, rank $session_rank: $status, $(round((time() - start) / 60, digits = 1)) min\n")
    end
end

serve_requests()
