# Runs repository scripts one after the other in this Julia process, each in a module of its own with its own command
# line, so that what they share compiles once: e.g. a run and its restart (test/runtests.jl), which as two processes
# would each compile the model.
#
#   julia --project=. test/run_in_process.jl panarctic.jl test/configs/ci.toml -- panarctic.jl test/configs/ci_restart.toml

repo = dirname(@__DIR__)
arguments = copy(ARGS)
commands = [String[]]
for a in arguments
    a == "--" ? push!(commands, String[]) : push!(last(commands), a)
end

for (n, (script, args...)) in enumerate(filter(!isempty, commands))
    @info "In this process: $script $(join(args, " "))"
    empty!(ARGS); append!(ARGS, args)
    mod = Module(Symbol("script_$n"))
    Core.eval(mod, :(include(path) = Base.include($mod, path)))
    Base.include(mod, joinpath(repo, script))
end
