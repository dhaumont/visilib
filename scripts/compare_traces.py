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

"""Compare two trace files of visilib (VisibilityExactQueryConfiguration::trace) and print a readable summary.

A trace holds, per library call, a "call" record (its inputs and configuration), a "result" record and "phase2"
records, all bearing the id of the call. The ids, the times, the threads and the order of the calls differ from one
run to the next (the bake runs its queries on several threads), so the calls of the two files are matched by their
inputs: the function and the vertices of the two polygons, which the trace writes to the bit. Calls of the same inputs
are paired in the order they appear.

The summary says:
  - what each file holds: calls per function, unfinished calls (a call without its result: a crash or a hang);
  - how the configurations differ (the trace file itself left out);
  - the calls found in one file only;
  - for the paired calls, what changed: the verdict, completeness, the arc count, the enlarged receiver, the Phase 2
    results;
  - the time: total, and the paired calls that slowed down or sped up the most.

Exit status: 0 when the paired calls give the same results and no call is unpaired, 1 when they differ, 2 on error.

Usage: compare_traces.py A.jsonl B.jsonl [--limit N] [--time-ratio R]
"""

import argparse
import json
import sys
from collections import Counter, OrderedDict, defaultdict

# what changes from one run to the next by itself, and is never a difference
VOLATILE_CONFIGURATION_FIELDS = {"traceFile"}
RESULT_FIELDS_IGNORED = {"record", "id", "time", "thread", "seconds", "function"}
PHASE2_FIELDS_IGNORED = {"record", "id", "time", "thread", "seconds"}


class Call:
    """One library call of a trace: its call record, its result and its Phase 2 records."""

    def __init__(self, call_record):
        self.record = call_record
        self.result = None
        self.phase2 = []

    @property
    def function(self):
        return self.record.get("function", "?")

    @property
    def key(self):
        """The inputs the calls of the two files are paired by."""
        return (self.function, json.dumps(self.record.get("vertices0")), json.dumps(self.record.get("vertices1")))

    @property
    def configuration(self):
        configuration = dict(self.record.get("configuration") or {})
        for field in VOLATILE_CONFIGURATION_FIELDS:
            configuration.pop(field, None)
        return configuration

    @property
    def seconds(self):
        return self.result.get("seconds") if self.result else None

    def outcome(self):
        """What the call gave, without what changes by itself: comparable from one run to the next."""
        result = None
        if self.result is not None:
            result = {k: v for k, v in self.result.items() if k not in RESULT_FIELDS_IGNORED}
        phase2 = [{k: v for k, v in p.items() if k not in PHASE2_FIELDS_IGNORED} for p in self.phase2]
        return result, phase2

    def describe(self):
        """A short name of the call: its function, the time it started and the center of each polygon."""
        def center(vertices):
            if not vertices:
                return "-"
            n = len(vertices) // 3
            c = [sum(vertices[3 * i + k] for i in range(n)) / n for k in range(3)]
            return "%d pts @ (%.3f, %.3f, %.3f)" % (n, c[0], c[1], c[2])
        return "%s [%s] light %s, receiver %s" % (self.function, self.record.get("time", "?"),
                                                  center(self.record.get("vertices0")), center(self.record.get("vertices1")))


def read_trace(path):
    """The calls of a trace, in the order they started, and the lines that could not be read."""
    calls = OrderedDict()
    orphans = []
    bad_lines = 0
    with open(path, "r", encoding="utf-8") as stream:
        for number, line in enumerate(stream, 1):
            line = line.strip()
            if not line:
                continue
            try:
                record = json.loads(line)
            except json.JSONDecodeError:
                bad_lines += 1
                continue
            kind = record.get("record")
            identifier = record.get("id")
            if kind == "call":
                calls[identifier] = Call(record)
            elif identifier in calls and kind == "result":
                calls[identifier].result = record
            elif identifier in calls and kind == "phase2":
                calls[identifier].phase2.append(record)
            else:
                orphans.append(record)
    return list(calls.values()), orphans, bad_lines


def pair_calls(calls_a, calls_b):
    """The calls of the same inputs, paired in order; then those of either file without a match."""
    by_key_b = defaultdict(list)
    for call in calls_b:
        by_key_b[call.key].append(call)
    pairs, only_a = [], []
    for call in calls_a:
        candidates = by_key_b.get(call.key)
        if candidates:
            pairs.append((call, candidates.pop(0)))
        else:
            only_a.append(call)
    only_b = [call for remaining in by_key_b.values() for call in remaining]
    only_b.sort(key=lambda c: c.record.get("time", ""))
    return pairs, only_a, only_b


def format_value(value):
    text = json.dumps(value)
    return text if len(text) <= 60 else text[:57] + "..."


def configuration_summary(calls):
    """The distinct configurations of the calls, with how many calls use each."""
    counter = Counter(json.dumps(call.configuration, sort_keys=True) for call in calls)
    return [(json.loads(text), count) for text, count in counter.most_common()]


def configuration_differences(a, b):
    fields = sorted(set(a) | set(b))
    return [(f, a.get(f, "(absent)"), b.get(f, "(absent)")) for f in fields if a.get(f, "(absent)") != b.get(f, "(absent)")]


def phase2_differences(phase_a, phase_b):
    """The Phase 2 calls of a paired call, compared in order: the fields that differ, or the calls of one side only."""
    lines = []
    for index in range(max(len(phase_a), len(phase_b))):
        record_a = phase_a[index] if index < len(phase_a) else None
        record_b = phase_b[index] if index < len(phase_b) else None
        name = ((record_a or record_b).get("function") or "phase2").replace("VisibilityQueryResult::", "")
        if record_a is None or record_b is None:
            lines.append("phase2 %s: only in %s" % (name, "A" if record_b is None else "B"))
            continue
        for field in sorted(set(record_a) | set(record_b)):
            if record_a.get(field) != record_b.get(field):
                lines.append("phase2 %s %s: A = %s, B = %s" % (name, field, format_value(record_a.get(field)), format_value(record_b.get(field))))
    return lines


def section(title):
    print()
    print(title)
    print("-" * len(title))


def main():
    parser = argparse.ArgumentParser(description="Compare two visilib trace files (JSON lines) and summarize the differences.")
    parser.add_argument("a", help="the first trace (the reference)")
    parser.add_argument("b", help="the second trace")
    parser.add_argument("--limit", type=int, default=10, help="the most calls listed per kind of difference (default 10)")
    parser.add_argument("--time-ratio", type=float, default=2.0,
                        help="a paired call is listed as slower or faster when its time changes by this factor (default 2)")
    arguments = parser.parse_args()
    limit = max(1, arguments.limit)

    try:
        calls_a, orphans_a, bad_a = read_trace(arguments.a)
        calls_b, orphans_b, bad_b = read_trace(arguments.b)
    except OSError as error:
        print("error: %s" % error, file=sys.stderr)
        return 2

    different = False
    print("Trace comparison")
    print("  A: %s" % arguments.a)
    print("  B: %s" % arguments.b)

    # what each file holds
    section("Contents")
    functions = sorted({c.function for c in calls_a} | {c.function for c in calls_b})
    width = max([len(f) for f in functions] + [8])
    print("  %-*s %8s %8s" % (width, "function", "A", "B"))
    for function in functions:
        print("  %-*s %8d %8d" % (width, function, sum(c.function == function for c in calls_a), sum(c.function == function for c in calls_b)))
    print("  %-*s %8d %8d" % (width, "total", len(calls_a), len(calls_b)))
    for name, calls, orphans, bad in (("A", calls_a, orphans_a, bad_a), ("B", calls_b, orphans_b, bad_b)):
        unfinished = [c for c in calls if c.result is None]
        if unfinished:
            print("  %s: %d call(s) never finished (no result record: a crash, a hang, or a run stopped):" % (name, len(unfinished)))
            for call in unfinished[:limit]:
                print("      %s" % call.describe())
            if len(unfinished) > limit:
                print("      ... and %d more" % (len(unfinished) - limit))
        if orphans:
            print("  %s: %d record(s) without their call" % (name, len(orphans)))
        if bad:
            print("  %s: %d line(s) not readable as JSON" % (name, bad))

    # the configurations
    section("Configuration")
    configurations_a = configuration_summary(calls_a)
    configurations_b = configuration_summary(calls_b)
    if len(configurations_a) == 1 and len(configurations_b) == 1:
        differences = configuration_differences(configurations_a[0][0], configurations_b[0][0])
        if not differences:
            print("  the same configuration in both traces")
        else:
            print("  one configuration per trace; %d field(s) differ:" % len(differences))
            for field, value_a, value_b in differences:
                print("    %-32s A = %-24s B = %s" % (field, format_value(value_a), format_value(value_b)))
    else:
        # the configurations vary from call to call: compared call by call, on the paired calls (see below)
        print("  A uses %d distinct configuration(s), B %d: compared call by call, on the paired calls" % (len(configurations_a), len(configurations_b)))
        pairs_for_configuration, _, _ = pair_calls(calls_a, calls_b)
        field_changes = OrderedDict()
        for call_a, call_b in pairs_for_configuration:
            for field, value_a, value_b in configuration_differences(call_a.configuration, call_b.configuration):
                changes = field_changes.setdefault(field, Counter())
                changes[(json.dumps(value_a), json.dumps(value_b))] += 1
        if not field_changes:
            print("  the paired calls have the same configuration")
        for field, changes in sorted(field_changes.items()):
            total = sum(changes.values())
            print("    %-32s differs in %d paired call(s)" % (field, total))
            for (value_a, value_b), count in changes.most_common(3):
                print("        A = %-24s B = %-24s (%d)" % (format_value(json.loads(value_a)), format_value(json.loads(value_b)), count))

    # the occluders
    occluders_a = Counter(json.dumps(c.record.get("occluders"), sort_keys=True) for c in calls_a)
    occluders_b = Counter(json.dumps(c.record.get("occluders"), sort_keys=True) for c in calls_b)
    if set(occluders_a) != set(occluders_b):
        different = True
        section("Occluders")
        print("  the occluder summaries differ:")
        for text in sorted(set(occluders_a) - set(occluders_b))[:limit]:
            print("    A only (%d calls): %s" % (occluders_a[text], text))
        for text in sorted(set(occluders_b) - set(occluders_a))[:limit]:
            print("    B only (%d calls): %s" % (occluders_b[text], text))

    # the pairing
    pairs, only_a, only_b = pair_calls(calls_a, calls_b)
    section("Pairing (by function and polygon vertices)")
    print("  %d call(s) paired, %d in A only, %d in B only" % (len(pairs), len(only_a), len(only_b)))
    for name, calls in (("A", only_a), ("B", only_b)):
        if calls:
            different = True
            print("  in %s only:" % name)
            for call in calls[:limit]:
                print("      %s" % call.describe())
            if len(calls) > limit:
                print("      ... and %d more" % (len(calls) - limit))

    # what the paired calls gave
    section("Results of the paired calls")
    transitions = Counter()
    changed = []
    for call_a, call_b in pairs:
        outcome_a, outcome_b = call_a.outcome(), call_b.outcome()
        verdict_a = (outcome_a[0] or {}).get("visibility", "-" if outcome_a[0] is None else "n/a")
        verdict_b = (outcome_b[0] or {}).get("visibility", "-" if outcome_b[0] is None else "n/a")
        transitions[(verdict_a, verdict_b)] += 1
        if outcome_a != outcome_b:
            changed.append((call_a, call_b, outcome_a, outcome_b))
    if not pairs:
        print("  no paired call")
    elif not changed:
        print("  all %d paired calls give the same results" % len(pairs))
    else:
        different = True
        print("  %d of %d paired calls give a different result" % (len(changed), len(pairs)))
    if pairs:
        print("  verdicts (A -> B):")
        for (verdict_a, verdict_b), count in sorted(transitions.items(), key=lambda item: -item[1]):
            mark = "" if verdict_a == verdict_b else "   <- changed"
            print("    %-8s -> %-8s %8d%s" % (verdict_a, verdict_b, count, mark))
    if changed:
        # the fields that changed, counted, then the first calls with their changes
        field_counts = Counter()
        details = []
        for call_a, call_b, (result_a, phase_a), (result_b, phase_b) in changed:
            lines = []
            if result_a is None or result_b is None:
                field_counts["finished"] += 1
                lines.append("finished: A %s, B %s" % ("yes" if result_a else "no", "yes" if result_b else "no"))
            else:
                for field in sorted(set(result_a) | set(result_b)):
                    if result_a.get(field) != result_b.get(field):
                        field_counts[field] += 1
                        lines.append("%s: A = %s, B = %s" % (field, format_value(result_a.get(field)), format_value(result_b.get(field))))
            if phase_a != phase_b:
                field_counts["phase2"] += 1
                lines.extend(phase2_differences(phase_a, phase_b))
            details.append((call_a, lines))
        print("  what changed, in how many calls:")
        for field, count in field_counts.most_common():
            print("    %-20s %8d" % (field, count))
        print("  the first calls that changed:")
        for call, lines in details[:limit]:
            print("    %s" % call.describe())
            for line in lines:
                print("        %s" % line)
        if len(details) > limit:
            print("    ... and %d more" % (len(details) - limit))

    # the time
    section("Time")
    total_a = sum(c.seconds or 0.0 for c in calls_a)
    total_b = sum(c.seconds or 0.0 for c in calls_b)
    print("  all calls:    A %10.3f s   B %10.3f s%s" % (total_a, total_b, ("   (B/A = %.2f)" % (total_b / total_a)) if total_a > 0 else ""))
    timed = [(a, b) for a, b in pairs if a.seconds is not None and b.seconds is not None]
    paired_a = sum(a.seconds for a, _ in timed)
    paired_b = sum(b.seconds for _, b in timed)
    print("  paired calls: A %10.3f s   B %10.3f s%s" % (paired_a, paired_b, ("   (B/A = %.2f)" % (paired_b / paired_a)) if paired_a > 0 else ""))
    # changes smaller than a millisecond are noise
    ratio = max(1.0, arguments.time_ratio)
    slower = sorted([(a, b) for a, b in timed if b.seconds > ratio * a.seconds and b.seconds - a.seconds > 1e-3],
                    key=lambda p: p[0].seconds - p[1].seconds)
    faster = sorted([(a, b) for a, b in timed if a.seconds > ratio * b.seconds and a.seconds - b.seconds > 1e-3],
                    key=lambda p: p[1].seconds - p[0].seconds)
    for title, calls in (("slower in B", slower), ("faster in B", faster)):
        if calls:
            print("  %d call(s) %s by more than x%g, the largest changes:" % (len(calls), title, ratio))
            for call_a, call_b in calls[:limit]:
                print("      %8.3f s -> %8.3f s  %s" % (call_a.seconds, call_b.seconds, call_a.describe()))

    section("Verdict")
    print("  %s" % ("the traces differ" if different else "the traces give the same results"))
    return 1 if different else 0


if __name__ == "__main__":
    sys.exit(main())
