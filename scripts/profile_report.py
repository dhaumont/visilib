#!/usr/bin/env python3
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

# The own and the inclusive time of the functions, from "perf script" on the standard input (see scripts/profile.sh).
#   --under NAME   only the samples below a function of this name (the queries, without the loading of the scene)
#   --callers NAME the callers of a function, and their share
import argparse
import collections
import re
import sys

parser = argparse.ArgumentParser()
parser.add_argument("--under")
parser.add_argument("--callers", action="append", default=[])
parser.add_argument("--limit", type=float, default=0.8, help="the smallest share shown, in percent")
options = parser.parse_args()


def shorten(name):
    """Without the arguments, the template arguments and the namespaces."""
    name = re.sub(r"\+0x[0-9a-f]+$", "", name)
    name = name.replace("(anonymous namespace)::", "").replace("operator<", "operator_lt").replace("->", "")
    previous = None
    while previous != name:
        previous = name
        name = re.sub(r"<[^<>]*>", "", name)
    name = name.split("(")[0].replace(" [clone .isra.0]", "")
    name = name.replace("visilib::", "").replace("visilibDemo::", "")
    return name.split(" ")[-1] or "?"


own, inclusive, callers = collections.Counter(), collections.Counter(), collections.defaultdict(collections.Counter)
total = kept = 0


def add(frames):
    global total, kept
    if not frames:
        return
    total += 1
    if options.under and not any(options.under in f for f in frames):
        return
    kept += 1
    own[frames[0]] += 1
    for f in set(frames):
        inclusive[f] += 1
    for name in options.callers:
        for i, f in enumerate(frames):
            if name in f:
                above = next((g for g in frames[i + 1:] if name not in g and not g.startswith("std::") and not g.startswith("_")), "?")
                callers[name][above] += 1
                break


names = {}
frames = []
for line in sys.stdin:
    if not line.strip():
        add(frames)
        frames = []
    elif line[0] in " \t":
        parts = line.split(None, 1)
        if len(parts) == 2:
            text = parts[1].rsplit(" (", 1)[0]
            if text not in names:
                names[text] = shorten(text)
            frames.append(names[text])
add(frames)

print("%d samples, %d (%.1f%%) under %s" % (total, kept, 100.0 * kept / max(1, total), options.under or "everything"))
for title, counter in (("own time", own), ("inclusive time", inclusive)):
    print("\n" + title)
    for name, count in counter.most_common():
        share = 100.0 * count / max(1, kept)
        if share < options.limit:
            break
        print("%6.1f%%  %s" % (share, name))
for name, counter in callers.items():
    print("\ncallers of " + name)
    for caller, count in counter.most_common(12):
        print("%6.1f%%  %s" % (100.0 * count / max(1, kept), caller))
