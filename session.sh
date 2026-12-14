#!/bin/bash
# Keep Julia (and MPI) running between tests, so that compiling is paid once (~30 min on pelee) and
# each later test takes minutes. From the PanArcticShenanigans folder, after ocean_setup:
#
#   bash session.sh start two --gpus 2 --gpu-ids 0,1          # start a 2-GPU session named "two"
#   bash session.sh start one --gpus 1 --gpu-ids 0            # or a 1-GPU session named "one"
#   bash session.sh run two config_smoke_2gpus_halos.toml     # panarctic.jl with this config
#   bash session.sh run two 'include("analysis/x.jl")'        # any Julia code, run on every rank in Main
#   bash session.sh stop two
#
# `run` waits, printing the session's log as it goes, and ends with each rank's status. The first
# request pays the compiling. Re-including panarctic.jl also redefines the patches (method overrides),
# so a changed fix needs no restart. If a request fails on one rank only, the others can hang in a
# collective call: kill the session (pid printed by start) and start it again.
set -eo pipefail
shopt -s nullglob
: "${OCEAN_HPC_ROOT:?run ocean_setup first}"
cmd="${1:?usage: bash session.sh start|run|stop <name> ...}"
name="${2:?usage: bash session.sh start|run|stop <name> ...}"
shift 2
dir="session/$name"

case "$cmd" in
start)
    [[ -d "$dir" ]] && { echo "$dir exists: stop that session first, or remove $dir if it is no longer running"; exit 1; }
    mkdir -p "$dir"
    bash "$OCEAN_HPC_ROOT/tools/run_local.sh" "$@" --job-name "session_$name" session.jl "$name"
    ;;
run|stop)
    [[ -d "$dir" ]] || { echo "no session $name (bash session.sh start $name ...)"; exit 1; }
    log=$(ls -t logs/session_"$name"_*.out 2>/dev/null | head -1 || true)
    [[ -n "$log" ]] || { echo "no log for session $name in logs/"; exit 1; }
    if [[ "$cmd" == stop ]]; then
        code=stop
    else
        code="${1:?give a config (.toml) or Julia code}"
        [[ "$code" == *.toml ]] && code="empty!(ARGS); push!(ARGS, \"$code\"); include(\"panarctic.jl\")"
    fi
    for ((i = 0; i < 600; i++)); do [[ -f "$dir/size" ]] && break; sleep 1; done
    size=$(cat "$dir/size" 2>/dev/null) || { echo "session $name has not started (see $log)"; exit 1; }
    requests=("$dir"/request_*.jl); k=$(( ${#requests[@]} + 1 ))
    from=$(( $(wc -l < "$log") + 1 ))
    printf '%s\n' "$code" > "$dir/next.tmp"
    mv "$dir/next.tmp" "$dir/request_$k.jl"
    echo "request $k sent to session $name ($size rank(s)); log $log"
    while true; do
        lines=$(wc -l < "$log")
        if (( lines >= from )); then sed -n "${from},${lines}p" "$log"; from=$((lines + 1)); fi
        done_files=("$dir"/done_"$k"_*)
        (( ${#done_files[@]} >= size )) && break
        if grep -q "finished, exit status" "$log"; then echo "session $name has ended"; rm -rf "$dir"; exit 1; fi
        sleep 2
    done
    lines=$(wc -l < "$log"); (( lines >= from )) && sed -n "${from},${lines}p" "$log"
    cat "$dir"/done_"$k"_*
    failed=0; grep -q "error" "$dir"/done_"$k"_* && failed=1
    [[ "$cmd" == stop ]] && rm -rf "$dir"
    exit $failed
    ;;
*)
    echo "usage: bash session.sh start|run|stop <name> ..."; exit 1 ;;
esac
