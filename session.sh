#!/bin/bash
# Keep Julia (and MPI) running between tests, so that compiling is paid once (~30 min on pelee) and
# each later test takes minutes. From the PanArcticShenanigans folder, after ocean_setup:
#
#   bash session.sh batch two --gpus 2 --gpu-ids 0,1 config_A.toml config_B.toml
#        fresh session "two", runs A then B, then stops by itself; returns at once (patch 343)
#   bash session.sh status two        # which request runs, its model time, what is queued
#   bash session.sh follow two        # the live log (Ctrl-C only stops watching)
#
# Interactive use, one request at a time:
#   bash session.sh start two --gpus 2 --gpu-ids 0,1          # start a 2-GPU session named "two"
#   bash session.sh start one --gpus 1 --gpu-ids 0            # or a 1-GPU session named "one"
#   bash session.sh run two config_smoke_2gpus_halos.toml     # panarctic.jl with this config
#   bash session.sh run two 'include("analysis/x.jl")'        # any Julia code, run on every rank in Main
#   bash session.sh stop two
#
# `run` waits, printing the session's log as it goes, and ends with each rank's status. The first
# request pays the compiling. Re-including panarctic.jl also redefines the patches (method overrides),
# so a changed fix needs no restart, but a method override loaded by one request (e.g. pressure = false,
# nested_pressure_off.jl) stays for the next ones: `batch` always starts a fresh session.
# If a request fails on one rank only, the others can hang in a collective call: `bash session.sh kill two`.
#
# `start` (and `batch`) clean up a session folder whose server has ended, set JULIA_LOAD_PATH for MPI
# (workflow.md) if it is not set, and keep the server's pid in session/<name>/pid.
set -eo pipefail
shopt -s nullglob
: "${OCEAN_HPC_ROOT:?run ocean_setup first}"
usage="usage: bash session.sh start|batch|run|stop|status|follow|kill <name> ..."
cmd="${1:?$usage}"
name="${2:?$usage}"
shift 2
dir="session/$name"

latest_log() {   # the log start recorded, else the newest for this name
    if [[ -f "$dir/log" ]]; then cat "$dir/log"; return; fi
    local logs=(logs/session_"$name"_*.out)   # nullglob: empty if none
    (( ${#logs[@]} > 0 )) && ls -t "${logs[@]}" | head -1 || true
}

# 0 if the session's server is running
session_alive() {
    if [[ -f "$dir/pid" ]]; then kill -0 "$(cat "$dir/pid")" 2>/dev/null; return; fi
    local log; log=$(latest_log)   # sessions started before patch 343 have no pid file
    [[ -n "$log" ]] && ! grep -q "finished, exit status" "$log" 2>/dev/null
}

start_session() {
    if [[ -d "$dir" ]]; then
        if session_alive; then
            echo "session $name is still running (bash session.sh status $name; bash session.sh stop $name)"; exit 1
        fi
        echo "session $name: its server has ended; removing the old $dir"; rm -rf "$dir"
    fi
    export JULIA_LOAD_PATH="${JULIA_LOAD_PATH:-@:$OCEAN_HPC_ROOT:@stdlib}"
    mkdir -p "$dir"
    local out; out=$(bash "$OCEAN_HPC_ROOT/tools/run_local.sh" "$@" --job-name "session_$name" session.jl "$name")
    echo "$out"
    local pid; pid=$(grep -o 'pid [0-9]*' <<< "$out" | head -1 | awk '{print $2}' || true)
    [[ -n "$pid" ]] && echo "$pid" > "$dir/pid"
    local log; log=$(grep -o 'logs/session_[^ ]*\.out' <<< "$out" | head -1 || true)
    [[ -n "$log" ]] && echo "$log" > "$dir/log"
    return 0
}

# Write the next request file; prints its number
queue_request() {
    local code="$1" requests k
    [[ "$code" == *.toml ]] && code="empty!(ARGS); push!(ARGS, \"$code\"); include(\"panarctic.jl\")"
    requests=("$dir"/request_*.jl); k=$(( ${#requests[@]} + 1 ))
    printf '%s\n' "$code" > "$dir/next.tmp"
    mv "$dir/next.tmp" "$dir/request_$k.jl"
    echo "$k"
}

case "$cmd" in
start)
    start_session "$@"
    ;;
batch)
    options=(); configs=()
    for a in "$@"; do [[ "$a" == *.toml ]] && configs+=("$a") || options+=("$a"); done
    (( ${#configs[@]} > 0 )) || { echo "batch: give one or more config files (.toml)"; exit 1; }
    for c in "${configs[@]}"; do [[ -f "$c" ]] || { echo "batch: no file $c"; exit 1; }; done
    start_session "${options[@]}"
    for c in "${configs[@]}"; do echo "request $(queue_request "$c"): $c"; done
    echo "request $(queue_request stop): stop (the session ends after the last run)"
    echo "watch: bash session.sh status $name   (or: bash session.sh follow $name)"
    ;;
status)
    log=$(latest_log)
    if [[ ! -d "$dir" ]]; then echo "no session $name"; [[ -n "$log" ]] && echo "last log: $log"; exit 0; fi
    session_alive && state="running" || state="ended"
    echo "session $name: server $state$([[ -f "$dir/pid" ]] && echo ", pid $(cat "$dir/pid")"); log $log"
    size=$(cat "$dir/size" 2>/dev/null || echo "?")
    for ((k = 1; ; k++)); do
        r="$dir/request_$k.jl"; [[ -f "$r" ]] || break
        done_files=("$dir"/done_"$k"_*)
        what=$(grep -o '"[^"]*\.toml"' "$r" | tr -d '"' || true); [[ -z "$what" ]] && what=$(head -c 60 "$r")
        if [[ "$size" != "?" ]] && (( ${#done_files[@]} >= size )); then echo "  request $k done: $(cat "${done_files[0]}" | tr -d '\n')  [$what]"
        elif (( ${#done_files[@]} > 0 )) || [[ -z "${running:-}" ]]; then running=$k; echo "  request $k RUNNING  [$what]"
        else echo "  request $k queued  [$what]"; fi
    done
    [[ -f "$log" ]] && { grep "time:" "$log" | tail -1 || true; }
    ;;
follow)
    log=$(latest_log); [[ -n "$log" ]] || { echo "no log for session $name"; exit 1; }
    echo "following $log (Ctrl-C stops watching, not the session)"; tail -n 20 -f "$log"
    ;;
kill)
    [[ -f "$dir/pid" ]] && kill "$(cat "$dir/pid")" 2>/dev/null && echo "killed session $name (pid $(cat "$dir/pid"))" ||
        { pkill -f "session.jl $name" && echo "killed session $name"; } || echo "nothing to kill for session $name"
    sleep 2; rm -rf "$dir"
    ;;
run|stop)
    [[ -d "$dir" ]] || { echo "no session $name (bash session.sh start $name ...)"; exit 1; }
    log=$(latest_log)
    [[ -n "$log" ]] || { echo "no log for session $name in logs/"; exit 1; }
    if [[ "$cmd" == stop ]]; then
        code=stop
    else
        code="${1:?give a config (.toml) or Julia code}"
    fi
    for ((i = 0; i < 600; i++)); do [[ -f "$dir/size" ]] && break; sleep 1; done
    size=$(cat "$dir/size" 2>/dev/null) || { echo "session $name has not started (see $log)"; exit 1; }
    from=$(( $(wc -l < "$log") + 1 ))
    k=$(queue_request "$code")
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
    echo "$usage"; exit 1 ;;
esac
