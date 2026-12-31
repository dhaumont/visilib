#!/bin/bash
# Visilib, an open source library for exact visibility computation.
# Copyright(C) 2021 by Denis Haumont
#
# This file is part of Visilib.
#
# Visilib is free software : you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# Visilib is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with Visilib. If not, see <http://www.gnu.org/licenses/>

# Profile a bake, or the images of a bake, with perf (Linux). See visilib.md 8.2.
#
#   scripts/profile.sh [options] bake CONFIG         a bake of the case file, or of the scene (its stem) with the default settings
#   scripts/profile.sh [options] render CONFIG BAKE  the split tree image of a bake of these settings (bake.vbake)
#
#   -b DIR   the build folder (release)                -o DIR   the results (benchmark/results/profile/<name>)
#   -s SEC   the time the bake may take (30)           -n N     the sides to bake: on one thread, always the same ones
#   -t N     the threads of the bake (0: all)          -c CPUS  pinned to these processors (taskset)
#   -m N     the times the image is rendered (3)       -d SEC   no sample before (the loading)
#   -S       perf stat too, in a run of its own        -x K=V   a setting of the case file, in JSON (several may be given)
#
# perf needs: sudo sysctl kernel.perf_event_paranoid=1. Build with -DCMAKE_CXX_FLAGS="-g1 -fno-omit-frame-pointer" to
# have the names and the callers of the code of the demo too.
set -e
ROOT=$(cd "$(dirname "$0")/.." && pwd)
BUILD=$ROOT/release; OUT=; SECONDS_MAX=30; SIDES=; THREADS=0; CPUS=; REPEAT=3; DELAY=0; STAT=; SETTINGS=()
while getopts "b:o:s:n:t:c:m:d:Sx:" o; do
    case $o in
        b) BUILD=$OPTARG;; o) OUT=$OPTARG;; s) SECONDS_MAX=$OPTARG;; n) SIDES=$OPTARG;; t) THREADS=$OPTARG;; c) CPUS=$OPTARG;;
        m) REPEAT=$OPTARG;; d) DELAY=$OPTARG;; S) STAT=1;; x) SETTINGS+=("$OPTARG");; *) exit 1;;
    esac
done
shift $((OPTIND - 1))
MODE=$1; CONFIG=$2; BAKE=$3
if [[ ( $MODE != bake && $MODE != render ) || -z $CONFIG || ( $MODE == render && -z $BAKE ) ]]; then
    sed -n '/^# Profile a bake/,/^set -e/{/^set -e/!p}' "$0"; exit 1
fi
if [ "$(cat /proc/sys/kernel/perf_event_paranoid)" -gt 1 ]; then
    echo "perf is locked: sudo sysctl kernel.perf_event_paranoid=1"; exit 1
fi
BENCH=$BUILD/bench/visilibBench
NAME=$(basename "$CONFIG" .json)
OUT=${OUT:-$ROOT/benchmark/results/profile/$NAME.$MODE}
mkdir -p "$OUT"

# the settings: a scene and the defaults, or a case file as the demo reads it, then those of the command line
if [ -f "$CONFIG" ]; then "$BENCH" defaults --case "$CONFIG"; else "$BENCH" defaults --scene "$CONFIG"; fi > "$OUT/config.tmp"
python3 - "$OUT" "$THREADS" "$REPEAT" "$ROOT" "${SETTINGS[@]}" <<'PYTHON'
import json, os, sys
out, threads, repeat, root = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
config = json.load(open(out + "/config.tmp"))
config["sceneRendering"]["threads"] = threads
for setting in sys.argv[5:]:
    key, value = setting.split("=", 1)
    place = config
    *path, last = key.split(".")
    for part in path:
        place = place[part]
    if last not in place:
        sys.exit("unknown setting " + key)
    place[last] = json.loads(value)
json.dump(config, open(out + "/config.json", "w"), indent=1)
os.remove(out + "/config.tmp")
cameras = root + "/demo/data/cameras/" + config["occluders"] + ".json"
open(out + "/cameras.path", "w").write(cameras if os.path.exists(cameras) else "")
if os.path.exists(cameras):
    first = json.load(open(cameras))["cameras"][0]["name"]
    json.dump({"repeat": repeat, "png": False, "images": [{"id": "profile", "camera": first, "width": 1024, "height": 768,
        "name": "profile", "method": "split_tree", "samples": 1}]}, open(out + "/images.json", "w"))
PYTHON
CAMERAS=$(cat "$OUT/cameras.path"); rm "$OUT/cameras.path"

COMMAND=()
[ -n "$CPUS" ] && COMMAND+=(taskset -c "$CPUS")
if [ $MODE == bake ]; then
    COMMAND+=("$BENCH" bake --config "$OUT/config.json" --out "$OUT" --max-seconds "$SECONDS_MAX")
    [ -n "$SIDES" ] && COMMAND+=(--max-sides "$SIDES")
    [ -n "$CAMERAS" ] && COMMAND+=(--cameras "$CAMERAS")
else
    [ -n "$CAMERAS" ] || { echo "no camera saved for this scene"; exit 1; }
    COMMAND+=("$BENCH" render --config "$OUT/config.json" --bake "$BAKE" --cameras "$CAMERAS" --images "$OUT/images.json" --references "$OUT" --out "$OUT")
fi

WAIT=()
[ "$DELAY" != 0 ] && WAIT=(-D $((DELAY * 1000)))
# the exit status 2 is a bake stopped by its time: a profile all the same
run() { "$@" || [ $? == 2 ]; }
if [ -n "$STAT" ]; then
    run perf stat -d "${WAIT[@]}" -o "$OUT/stat.txt" "${COMMAND[@]}"
fi
run perf record -q -F 199 --call-graph fp "${WAIT[@]}" -o "$OUT/perf.data" "${COMMAND[@]}"
perf script --no-inline -i "$OUT/perf.data" -F comm,tid,event,ip,sym,dso 2>/dev/null | python3 "$ROOT/scripts/profile_report.py" $([ $MODE == bake ] && echo --under bakeSide || echo --under traceTile) > "$OUT/report.txt"
echo "$OUT/report.txt"
head -60 "$OUT/report.txt"
