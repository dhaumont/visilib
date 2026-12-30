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

"""Run a benchmark of visilib: the bakes and the images of an experiment file, their measures in two CSV files.

    benchmark.py EXPERIMENT [--size WxH ..] [--scenes ..] [--bakes ..] [--methods ..] [--cameras ..]
                 [--force] [--force-reference] [--extract-only] [--dry-run] [--program visilibBench]

For each scene and each bake configuration: the scene is baked, then an image is rendered from each camera of the scene
(demo/data/cameras/<stem>.json) by each method, and compared with a reference image. Everything goes to
benchmark/results/<experiment>/:
    bakes.csv, images.csv   a row per bake and per image, a column per metric (see benchmark_metrics.py), joined by bake_id
    images/                 the PNG files: <scene>/<camera>/<width>x<height>/<bake>__<method>.png, and __error.png
    raw/<bake_id>/          what visilibBench wrote
The reference images are kept in benchmark/references/, for every experiment.

What was measured with the same settings, the same scene and the same program is not measured again, unless --force. The
rows of the CSV files are those of the experiment, each the measure of the present settings and program, or when there
is none yet the last one made. The bakes that crashed, or were stopped by the time limit, have a row that says so, no
image, and are not tried again without --force.

The experiment file is a JSON object:
    settings       the settings of all its bakes, by the keys of the case files of the demo
    scenes         a list of { "stem", "name" (the stem), "case" (a case file), "settings" }
    bakes          a list of { "name", "settings" }
    images         width, height, supersampling, repeat, cameras ("all" or a list of names), methods, png, shading, intensity,
                   errorScale, referenceSamples (see bench/bench_main.cpp); a method is { "name", "method", "samples" }
    maxBakeSeconds the time limit of a whole bake (none); that of a query is the setting sceneRendering.maxSeconds
The settings of a bake are the defaults of the demo for its scene, then those of the experiment, of the case file, of the
scene and of the bake, the last one winning.

Exit status: 0 done, 1 nothing was run (the errors say why), 2 some measures failed, 130 interrupted.
"""

import argparse
import copy
import datetime
import hashlib
import json
import os
import platform
import re
import subprocess
import sys
import tempfile

try:
    import pandas
except ImportError:
    sys.exit("benchmark.py needs pandas: pip install -r " + os.path.join(os.path.dirname(os.path.abspath(__file__)), "requirements.txt"))

sys.dont_write_bytecode = True   # no __pycache__ beside the sources
import benchmark_metrics

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "demo", "data")
IMAGE_DEFAULTS = {"width": 1024, "height": 768, "supersampling": 1, "repeat": 3, "cameras": "all", "methods": [], "png": True,
                  "shading": "irradiance", "intensity": 1.0, "errorScale": 0.1, "referenceSamples": 2048}
# the options of the images that every image of a run shares, for visilibBench
IMAGE_OPTIONS = ["supersampling", "repeat", "png", "shading", "intensity", "errorScale", "referenceSamples"]
SAMPLED_METHODS = ("monte_carlo", "soft_shadow_volume")
# those of DemoSceneCameras; and in a case file, what is no setting of a bake: the answer a test expects, and the view it was saved with
CAMERA_KEYS = ("name", "type", "position", "direction", "up", "fov", "zoom")
CASE_IGNORED = [("expected",), ("view", "matrix")]
FINISHED = ("done", "crashed", "stopped")   # not measured again; an error is


def read_json(path):
    with open(path, encoding="utf-8") as file:
        return json.load(file)


def write_text(path, text):
    """Written beside, then renamed: a file that exists is whole."""
    temporary = path + ".tmp"
    with open(temporary, "w", encoding="utf-8") as file:
        file.write(text)
    os.replace(temporary, path)


def write_json(path, value):
    write_text(path, json.dumps(value, indent=2) + "\n")


def hash_of(*parts):
    digest = hashlib.sha256()
    for part in parts:
        data = part if isinstance(part, bytes) else json.dumps(part, sort_keys=True).encode()
        digest.update(str(len(data)).encode() + b":" + data)
    return digest.hexdigest()[:16]


def hash_of_file(path):
    digest = hashlib.sha256()
    with open(path, "rb") as file:
        for block in iter(lambda: file.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()[:16]


def file_name(name):
    """The rule of toFileName, in bench/bench_main.cpp."""
    return "".join(c if ord(c) > 127 or re.match(r"[A-Za-z0-9.+-]", c) else "_" for c in name)


def format_date(seconds):
    return datetime.datetime.fromtimestamp(seconds).isoformat(timespec="seconds")


class Check(Exception):
    """What is wrong with the experiment."""


class Errors:
    def __init__(self):
        self.list = []

    def add(self, message):
        if message not in self.list:
            self.list.append(message)

    def check_keys(self, where, value, known):
        if not isinstance(value, dict):
            self.add("%s is not an object" % where)
            return False
        for key in value:
            if key not in known:
                self.add("%s: unknown key '%s'" % (where, key))
        return True


def merge(target, settings, where, errors, path=""):
    """The settings over those of target, whose keys are all those there are."""
    if not isinstance(settings, dict):
        errors.add("%s: the settings%s are not an object" % (where, path and " of " + path))
        return
    for key, value in settings.items():
        name = path + key
        if key not in target:
            errors.add("%s: unknown setting '%s'" % (where, name))
        elif isinstance(target[key], dict):
            merge(target[key], value, where, errors, name + ".")
        else:
            target[key] = value


def merge_case(target, read, case, defaults):
    """The settings of a case file over those of target: read is the file as the demo reads it, in which the keys of the
    older files are translated. What the file does not say, and the demo leaves at its default, does not change target."""
    for key, value in read.items():
        said = isinstance(case, dict) and key in case
        if isinstance(value, dict) and isinstance(target.get(key), dict):
            merge_case(target[key], value, case.get(key, {}) if said else {}, defaults.get(key, {}))
        elif said or value != defaults.get(key):
            target[key] = value


class Method:
    def __init__(self, description):
        self.name = description["name"]
        self.method = description["method"]
        self.samples = description.get("samples", 64)

    def identity(self):
        return {"method": self.method, "samples": self.samples if self.method in SAMPLED_METHODS else None}


class Bake:
    """A bake configuration of a scene."""

    def __init__(self, scene, name, settings, limit):
        self.scene = scene
        self.name = name
        self.settings = settings
        self.limit = limit
        self.id = None


class Scene:
    def __init__(self, name, stem):
        self.name = name
        self.stem = stem
        self.cameras = {}        # by name, in the order of the file
        self.camera_path = os.path.join(DATA, "cameras", stem + ".json")
        self.bakes = []
        self.content = None      # the hash of its description and of its geometry


class Image:
    def __init__(self, bake, camera, method, width, height):
        self.bake = bake
        self.camera = camera
        self.method = method
        self.width = width
        self.height = height

    def key(self):
        return self.camera, self.method.name, self.width, self.height

    def identity(self, options):
        return hash_of(self.bake.id, self.bake.scene.cameras[self.camera], self.method.identity(), self.width, self.height, options)

    def label(self):
        return "%s, %s, %s, %s, %dx%d" % (self.bake.scene.name, self.bake.name, self.camera, self.method.name, self.width, self.height)


class Experiment:
    """The experiment file, checked: every error is found before anything is measured."""

    def __init__(self, path, program):
        self.path = path
        self.program = program
        self.name = os.path.splitext(os.path.basename(path))[0]
        self.errors = Errors()
        self.scenes = []
        self.methods = []
        self.options = {}
        try:
            root = read_json(path)
        except (OSError, ValueError) as error:
            raise Check("%s: %s" % (path, error))
        if not self.errors.check_keys(self.name, root, ("settings", "scenes", "bakes", "images", "maxBakeSeconds")):
            raise Check(self.errors.list[0])
        self.limit = root.get("maxBakeSeconds")
        if self.limit is not None and (not isinstance(self.limit, (int, float)) or isinstance(self.limit, bool) or self.limit <= 0):
            self.errors.add("maxBakeSeconds is not a time above 0")
        self.read_images(root.get("images", {}))
        bakes = self.read_named("bakes", root.get("bakes", []), "name", ("name", "settings"))
        scenes = self.read_named("scenes", root.get("scenes", []), "stem", ("stem", "name", "case", "settings"))
        self.check_names("bakes", [bake["name"] for bake in bakes])
        self.check_names("scenes", [scene.get("name", scene["stem"]) for scene in scenes])
        for description in scenes:
            self.read_scene(description, root.get("settings", {}), bakes)

    def read_named(self, what, values, key, known):
        """The objects of a list, those with their key."""
        if not isinstance(values, list) or not values:
            self.errors.add("%s: no list of %s" % (self.name, what))
            return []
        read = []
        for value in values:
            if self.errors.check_keys(what, value, known):
                if isinstance(value.get(key), str) and value[key]:
                    read.append(value)
                else:
                    self.errors.add("%s: one has no %s" % (what, key))
        return read

    def check_names(self, what, names):
        """Two names, or two that give the same file name, would write the same files."""
        seen = {}
        for name in names:
            other = seen.setdefault(file_name(name), name)
            if other is not name or names.count(name) > 1:
                self.errors.add("%s: '%s' and '%s' have the same file name" % (what, other, name))

    def read_images(self, images):
        self.errors.check_keys("images", images, IMAGE_DEFAULTS)
        images = {**IMAGE_DEFAULTS, **(images if isinstance(images, dict) else {})}
        self.size = (images["width"], images["height"])
        self.camera_names = images["cameras"]
        if self.camera_names != "all" and not (isinstance(self.camera_names, list) and self.camera_names):
            self.errors.add("images: cameras is \"all\", or a list of names")
            self.camera_names = "all"
        self.options = {key: images[key] for key in IMAGE_OPTIONS}
        for description in self.read_named("methods", images["methods"], "name", ("name", "method", "samples")):
            if isinstance(description.get("method"), str):
                self.methods.append(Method(description))
            else:
                self.errors.add("methods: '%s' has no method" % description["name"])
        self.check_names("methods", [method.name for method in self.methods])

    def read_scene(self, description, settings, bakes):
        stem = description["stem"]
        scene = Scene(description.get("name", stem), stem)
        where = "scene '%s'" % scene.name
        answer = subprocess.run([self.program, "defaults", "--scene", stem], capture_output=True, text=True)
        if answer.returncode != 0:
            self.errors.add("%s: %s" % (where, answer.stderr.strip() or "visilibBench failed"))
            return
        base = json.loads(answer.stdout)
        merge(base, settings, "settings", self.errors)
        if "case" in description:
            path = os.path.join(ROOT, description["case"])
            try:
                case = read_json(path)
                answer_case = subprocess.run([self.program, "defaults", "--scene", stem, "--case", path], capture_output=True, text=True)
                if answer_case.returncode != 0:
                    raise ValueError(answer_case.stderr.strip() or "visilibBench failed")
                for line in answer_case.stderr.splitlines():
                    print("note: %s: %s" % (description["case"], line))
                read = json.loads(answer_case.stdout)
                for keys in CASE_IGNORED:
                    holder = read
                    for key in keys[:-1]:
                        holder = holder.get(key, {})
                    holder.pop(keys[-1], None)
                if not read.get("occluders"):   # a file of before the scenes had names
                    read["occluders"] = stem
                merge_case(base, read, case, json.loads(answer.stdout))
            except (OSError, ValueError, AttributeError) as error:
                self.errors.add("%s: the case %s: %s" % (where, path, error))
        merge(base, description.get("settings", {}), where, self.errors)

        try:
            cameras = read_json(scene.camera_path)["cameras"]
            scene.cameras = {camera["name"]: camera for camera in cameras}
            for camera in cameras:
                self.errors.check_keys("%s: camera '%s'" % (scene.camera_path, camera["name"]), camera, CAMERA_KEYS)
        except FileNotFoundError:
            self.errors.add("%s: no camera file %s (save cameras in the demo: Camera section)" % (where, scene.camera_path))
        except (OSError, ValueError, KeyError, TypeError) as error:
            self.errors.add("%s: %s is not a camera file (%r)" % (where, scene.camera_path, error))
        else:
            if not scene.cameras:
                self.errors.add("%s: no camera in %s (save cameras in the demo: Camera section)" % (where, scene.camera_path))
            self.check_names("cameras of %s" % scene.stem, [camera["name"] for camera in cameras])
        if self.camera_names != "all" and scene.cameras:
            for name in self.camera_names:
                if name not in scene.cameras:
                    self.errors.add("%s: no camera named '%s' in %s" % (where, name, scene.camera_path))

        path = os.path.join(DATA, "occluders", stem + ".json")
        geometry = os.path.join(os.path.dirname(path), read_json(path).get("filename", ""))
        try:
            scene.content = hash_of(read_json(path), hash_of_file(geometry))
        except OSError as error:
            self.errors.add("%s: %s" % (where, error))
        for bake in bakes:
            merged = copy.deepcopy(base)
            merge(merged, bake.get("settings", {}), "bake '%s'" % bake["name"], self.errors)
            if merged["occluders"] != stem:
                self.errors.add("%s: its settings are of other occluders, '%s'" % (where, merged["occluders"]))
            same = [other.name for other in scene.bakes if other.settings == merged]
            if same:
                self.errors.add("%s: the bakes '%s' and '%s' have the same settings" % (where, same[0], bake["name"]))
            scene.bakes.append(Bake(scene, bake["name"], merged, self.limit))
        self.scenes.append(scene)

    def cameras_of(self, scene):
        return [name for name in scene.cameras if self.camera_names == "all" or name in self.camera_names]


def parse_size(text):
    match = re.fullmatch(r"(\d+)x(\d+)", text)
    if not match or not all(16 <= int(value) <= 16384 for value in match.groups()):
        raise argparse.ArgumentTypeError("'%s' is not a size: two integers from 16 to 16384, such as 1024x768" % text)
    return int(match.group(1)), int(match.group(2))


class Provenance:
    """What measured: the program, the commit of the sources beside it, the computer."""

    def __init__(self, program):
        self.program = hash_of_file(program) if program else None

        def git(*arguments):
            answer = subprocess.run(["git", "-C", ROOT] + list(arguments), capture_output=True, text=True)
            return answer.stdout.strip() if answer.returncode == 0 else None

        self.commit = git("rev-parse", "--short", "HEAD")
        changes = git("status", "--porcelain", "--untracked-files=no")
        self.modified = None if changes is None else bool(changes)
        self.cpu = platform.processor()
        try:
            with open("/proc/cpuinfo", encoding="utf-8") as file:
                self.cpu = next(line.split(":", 1)[1].strip() for line in file if line.startswith("model name"))
        except (OSError, StopIteration):
            pass

    def columns(self):
        return {"commit": self.commit, "modified": self.modified, "program": self.program, "cpu": self.cpu}


class Results:
    """The folder of the results of an experiment: what is measured, and the two CSV files made from it."""

    def __init__(self, experiment):
        self.experiment = experiment
        self.folder = os.path.join(ROOT, "benchmark", "results", experiment.name)
        self.warned = set()
        # of every bake of the folder: its row.json, by its identity
        self.bakes = {}
        # its images: by bake, then by identity, the last line measured
        self.images = {}
        raw = os.path.join(self.folder, "raw")
        for name in sorted(os.listdir(raw)) if os.path.isdir(raw) else []:
            self.reload(name)

    def raw(self, bake_id, *names):
        return os.path.join(self.folder, "raw", bake_id, *names)

    def reload(self, bake_id):
        self.bakes.pop(bake_id, None)
        self.images[bake_id] = {}
        if os.path.exists(self.raw(bake_id, "row.json")):
            self.bakes[bake_id] = read_json(self.raw(bake_id, "row.json"))
        if os.path.exists(self.raw(bake_id, "images.jsonl")):
            with open(self.raw(bake_id, "images.jsonl"), encoding="utf-8") as file:
                for line in file:
                    try:
                        image = json.loads(line)
                    except ValueError:
                        continue   # the last line of a program that was killed
                    self.images[bake_id][image["id"]["image_id"]] = image

    def has_bake(self, bake):
        return self.bakes.get(bake.id, {}).get("status") in FINISHED

    def picture(self, scene, path):
        return os.path.join("images", file_name(scene.name), path)

    def has_image(self, image):
        line = self.images.get(image.bake.id, {}).get(image.identity(self.experiment.options))
        if line is None or line.get("status", "done") not in FINISHED:
            return False
        return "png" not in line or os.path.exists(os.path.join(self.folder, self.picture(image.bake.scene, line["png"])))

    def find_bake(self, bake):
        """Its identity among the bakes measured: that of its settings, else the last one of its name."""
        if bake.id in self.bakes:
            return bake.id
        same = [(row["date"], bake_id) for bake_id, row in self.bakes.items() if row["scene"] == bake.scene.name and row["bake"] == bake.name]
        return max(same)[1] if same else None

    def compute(self, metrics, measure, where):
        cells = {}
        for metric in metrics:
            value = None
            if measure is not None:
                try:
                    value = metric.compute(measure)
                except Exception as error:   # whatever a metric does, the others keep their values
                    if metric.name not in self.warned:
                        self.warned.add(metric.name)
                        print("warning: no %s for %s, among others (%s: %s)" % (metric.name, where, type(error).__name__, error), file=sys.stderr)
            cells[metric.name] = None if value is None or pandas.isna(value) else value
        return cells

    def bake_row(self, bake, bake_id):
        row = self.bakes[bake_id]
        measure = None
        if row["status"] in ("done", "stopped") and os.path.exists(self.raw(bake_id, "bake.json")):
            class Measure:
                pass
            measure = Measure()
            measure.info = read_json(self.raw(bake_id, "bake.json"))
            measure.receivers = pandas.read_csv(self.raw(bake_id, "receivers.csv"))
            measure.queries = measure.receivers[measure.receivers["queries"] > 0]
        cells = {"scene": bake.scene.name, "bake": bake.name, "bake_id": bake_id, "status": row["status"], "commit": row["commit"], "modified": row["modified"],
                 "program": row["program"], "date": format_date(row["date"]), "cpu": row["cpu"], "threads": measure and measure.info["threads"]}
        cells.update(self.compute(benchmark_metrics.BAKE_METRICS, measure, "%s, %s" % (bake.scene.name, bake.name)))
        return cells

    def image_rows(self, bake, bake_id):
        """The images of a bake, by camera, method and size: of the present settings, else the last ones."""
        present = Bake(bake.scene, bake.name, bake.settings, bake.limit)
        present.id = bake_id
        methods = {method.name: method for method in self.experiment.methods}
        cameras = self.experiment.cameras_of(bake.scene)
        found = {}
        for image_id, line in self.images[bake_id].items():
            if line["camera"] not in cameras or line["id"]["method"] not in methods:
                continue
            method = methods[line["id"]["method"]]
            image = Image(present, line["camera"], method, line["width"], line["height"])
            rank = (image_id == image.identity(self.experiment.options), line["date"])
            if image.key() not in found or rank > found[image.key()][0]:
                found[image.key()] = (rank, image, line)
        order = {name: i for i, name in enumerate(methods)}
        for _, image, line in sorted(found.values(), key=lambda x: (x[1].width * x[1].height, x[1].width, cameras.index(x[1].camera), order[x[1].method.name])):
            status = line.get("status", "done")
            measure = None
            if status == "done":
                class Measure:
                    pass
                measure = Measure()
                measure.info = dict(line)
                for key in ("png", "error_png"):
                    if key in line:
                        measure.info[key] = self.picture(bake.scene, line[key])
                measure.runs = pandas.DataFrame(line["runs"])
            cells = {"scene": bake.scene.name, "bake": bake.name, "bake_id": bake_id, "camera": image.camera, "method": image.method.name,
                     "algorithm": line["method"], "samples": line["samples"] if line["method"] in SAMPLED_METHODS else None, "width": image.width, "height": image.height,
                     "status": status, "commit": line["id"]["commit"], "modified": line["id"]["modified"], "program": line["id"]["program"],
                     "date": format_date(line["date"]), "cpu": line["id"]["cpu"], "threads": line.get("threads")}
            cells.update(self.compute(benchmark_metrics.IMAGE_METRICS, measure, image.label()))
            yield cells

    def write_csv(self):
        bakes, images = [], []
        for scene in self.experiment.scenes:
            for bake in scene.bakes:
                bake_id = self.find_bake(bake)
                if bake_id is not None:
                    bakes.append(self.bake_row(bake, bake_id))
                    images.extend(self.image_rows(bake, bake_id))
        os.makedirs(self.folder, exist_ok=True)
        whole = {"threads", "samples", "width", "height"}
        for name, rows, metrics in (("bakes.csv", bakes, benchmark_metrics.BAKE_METRICS), ("images.csv", images, benchmark_metrics.IMAGE_METRICS)):
            table = pandas.DataFrame(rows)
            for column in table.columns:
                if column in whole or any(metric.whole and metric.name == column for metric in metrics):
                    table[column] = pandas.to_numeric(table[column]).round().astype("Int64")
            path = os.path.join(self.folder, name)
            table.to_csv(path + ".tmp", index=False)
            os.replace(path + ".tmp", path)
        return len(bakes), len(images)


class Runner:
    def __init__(self, experiment, results, provenance, arguments):
        self.experiment = experiment
        self.results = results
        self.provenance = provenance
        self.program = experiment.program
        self.references = os.path.join(ROOT, "benchmark", "references")
        self.arguments = arguments
        self.start = datetime.datetime.now().timestamp()
        self.failures = 0

    def call(self, command, options, log=None):
        """Run visilibBench, its messages in the log; its exit status."""
        arguments = [self.program, command]
        for name, value in options.items():
            arguments += ["--" + name, str(value)]
        with (open(log, "w", encoding="utf-8") if log else tempfile.TemporaryFile("w+", encoding="utf-8")) as output:
            process = subprocess.Popen(arguments, stdout=output, stderr=subprocess.STDOUT)
            try:
                status = process.wait()
            except KeyboardInterrupt:
                process.kill()
                process.wait()
                raise
        self.message = ""
        if log:
            with open(log, encoding="utf-8", errors="replace") as file:
                self.message = (file.read().strip().splitlines() or [""])[-1]
        return status

    def write_request(self, path, images):
        """The images, as visilibBench reads them (see bench/bench_main.cpp)."""
        write_json(path, {**self.experiment.options, "images": [
            {"id": {"image_id": image.identity(self.experiment.options), "method": image.method.name, **self.provenance.columns()},
             "camera": image.camera, "width": image.width, "height": image.height, "name": image.bake.name + "__" + image.method.name,
             "method": image.method.method, "samples": image.method.samples} for image in images]})

    def bake(self, bake):
        folder = self.results.raw(bake.id)
        os.makedirs(folder, exist_ok=True)
        if os.path.exists(os.path.join(folder, "row.json")):
            os.remove(os.path.join(folder, "row.json"))   # written last: without it, there is no bake
        write_json(os.path.join(folder, "config.json"), bake.settings)
        options = {"config": os.path.join(folder, "config.json"), "out": folder}
        if bake.limit:
            options["max-seconds"] = bake.limit
        code = self.call("bake", options, os.path.join(folder, "bake.log"))
        status = {0: "done", 2: "stopped"}.get(code, "crashed" if code < 0 else "error")
        write_json(os.path.join(folder, "row.json"), {"scene": bake.scene.name, "bake": bake.name, "status": status, "exit": code,
                                                      "date": datetime.datetime.now().timestamp(), **self.provenance.columns()})
        self.results.reload(bake.id)
        if status != "done":
            self.failures += 1
            print("  %s (exit status %d): %s" % (status, code, self.message or "see " + os.path.join(folder, "bake.log")))
        else:
            print("  baked in %.2f s" % read_json(os.path.join(folder, "bake.json"))["wall_seconds"])

    def reference(self, bake, images):
        """The reference images of these, those that are missing; false when it failed."""
        folder = self.results.raw(bake.id)
        os.makedirs(folder, exist_ok=True)
        write_json(os.path.join(folder, "config.json"), bake.settings)
        self.write_request(os.path.join(folder, "references.json"), images)
        options = {"config": os.path.join(folder, "config.json"), "cameras": bake.scene.camera_path, "images": os.path.join(folder, "references.json"),
                   "references": os.path.join(self.references, file_name(bake.scene.stem))}
        if self.arguments.force_reference:
            options["renew-before"] = repr(self.start)
        log = os.path.join(folder, "reference.log")
        code = self.call("reference", options, log)
        with open(log, encoding="utf-8", errors="replace") as file:
            for line in file:
                if line.startswith("reference "):
                    print("  " + line.strip())
        if code != 0:
            self.failures += 1
            print("  the reference images failed (exit status %d): %s" % (code, self.message))
        return code == 0

    def render(self, bake, images):
        folder = self.results.raw(bake.id)
        identities = {image.identity(self.experiment.options): image for image in images}
        while identities:
            started = datetime.datetime.now().timestamp()
            self.write_request(os.path.join(folder, "images.json"), identities.values())
            try:
                code = self.call("render", {
                    "config": os.path.join(folder, "config.json"), "bake": os.path.join(folder, "bake.vbake"), "cameras": bake.scene.camera_path,
                    "images": os.path.join(folder, "images.json"), "references": os.path.join(self.references, file_name(bake.scene.stem)), "out": folder,
                    "pictures": os.path.join(self.results.folder, "images", file_name(bake.scene.name))}, os.path.join(folder, "render.log"))
            finally:
                self.results.reload(bake.id)
            measured = [image_id for image_id in identities if self.results.images[bake.id].get(image_id, {}).get("date", 0) >= started]
            for image_id in measured:
                line, image = self.results.images[bake.id][image_id], identities.pop(image_id)
                print("  %s, %s, %dx%d: %.4f s" % (image.camera, image.method.name, image.width, image.height, min(run["seconds"] for run in line["runs"])))
            if code == 0:
                break
            # the image it was on crashed, and the others go on without it; an error is that of all of them
            lost = list(identities)[:1] if code < 0 else list(identities)
            status = "crashed" if code < 0 else "error"
            with open(os.path.join(folder, "images.jsonl"), "a", encoding="utf-8") as file:
                file.write("\n")   # after a line cut short
                for image_id in lost:
                    image = identities.pop(image_id)
                    file.write(json.dumps({"id": {"image_id": image_id, "method": image.method.name, **self.provenance.columns()}, "status": status,
                                           "date": datetime.datetime.now().timestamp(), "camera": image.camera, "name": image.bake.name + "__" + image.method.name,
                                           "method": image.method.method, "samples": image.method.samples, "width": image.width, "height": image.height}) + "\n")
                    print("  %s, %s, %dx%d: %s (exit status %d)%s" % (image.camera, image.method.name, image.width, image.height, status, code,
                                                                      ": " + self.message if status == "error" else ""))
            self.failures += len(lost)
            self.results.reload(bake.id)


def select(errors, option, given, known):
    if given:
        for name in given:
            if name not in known:
                errors.add("--%s: no '%s' (there are: %s)" % (option, name, ", ".join(known)))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("experiment", help="the experiment file, or its name in benchmark/")
    parser.add_argument("--size", nargs="+", type=parse_size, metavar="WxH", help="the sizes of the images, in the place of that of the experiment")
    parser.add_argument("--scenes", nargs="+", metavar="NAME", help="these scenes only")
    parser.add_argument("--bakes", nargs="+", metavar="NAME", help="these bakes only")
    parser.add_argument("--methods", nargs="+", metavar="NAME", help="these methods only")
    parser.add_argument("--cameras", nargs="+", metavar="NAME", help="these cameras only")
    parser.add_argument("--force", action="store_true", help="measure again what is measured already")
    parser.add_argument("--force-reference", action="store_true", help="compute the reference images again, and the images compared with them")
    parser.add_argument("--extract-only", action="store_true", help="only write the CSV files, from what is measured")
    parser.add_argument("--dry-run", action="store_true", help="say what would be measured")
    parser.add_argument("--program", default=os.path.join(ROOT, "release", "bench", "visilibBench"), help="visilibBench (release/bench/visilibBench)")
    arguments = parser.parse_args()
    sys.stdout.reconfigure(line_buffering=True)

    path = arguments.experiment
    if not os.path.exists(path) and os.path.exists(os.path.join(ROOT, "benchmark", path + ".json")):
        path = os.path.join(ROOT, "benchmark", path + ".json")
    program = os.path.abspath(arguments.program)
    if not os.access(program, os.X_OK):
        sys.exit("no program %s: build it (generateProject.sh), or give it with --program" % program)
    try:
        experiment = Experiment(path, program)
    except Check as error:
        sys.exit("error: %s" % error)
    errors = experiment.errors
    sizes = list(dict.fromkeys(arguments.size or [experiment.size]))
    if not arguments.size:
        try:
            parse_size("%sx%s" % experiment.size)
        except argparse.ArgumentTypeError as error:
            errors.add("images: %s" % error)
    cameras = [name for scene in experiment.scenes for name in experiment.cameras_of(scene)]
    select(errors, "scenes", arguments.scenes, [scene.name for scene in experiment.scenes])
    select(errors, "bakes", arguments.bakes, list(dict.fromkeys(bake.name for scene in experiment.scenes for bake in scene.bakes)))
    select(errors, "methods", arguments.methods, [method.name for method in experiment.methods])
    select(errors, "cameras", arguments.cameras, list(dict.fromkeys(cameras)))

    # what the command line selects
    provenance = Provenance(program)
    plan = []
    for scene in experiment.scenes:
        for bake in scene.bakes:
            bake.id = hash_of(bake.settings, bake.limit, scene.content, provenance.program)
            if (arguments.scenes and scene.name not in arguments.scenes) or (arguments.bakes and bake.name not in arguments.bakes):
                continue
            plan.append((bake, [Image(bake, camera, method, width, height) for width, height in sizes for camera in experiment.cameras_of(scene)
                                if not arguments.cameras or camera in arguments.cameras
                                for method in experiment.methods if not arguments.methods or method.name in arguments.methods]))
    results = Results(experiment)
    runner = Runner(experiment, results, provenance, arguments)
    if not errors.list:
        # the program reads each configuration, its cameras and its images as it will: what it refuses is an error too
        with tempfile.TemporaryDirectory() as folder:
            for bake, images in plan:
                write_json(os.path.join(folder, "config.json"), bake.settings)
                runner.write_request(os.path.join(folder, "images.json"), images)
                if runner.call("check", {"config": os.path.join(folder, "config.json"), "cameras": bake.scene.camera_path,
                                         "images": os.path.join(folder, "images.json")}, os.path.join(folder, "log")) != 0:
                    errors.add("%s, %s: %s" % (bake.scene.name, bake.name, runner.message))
    if errors.list:
        for message in errors.list:
            print("error: " + message, file=sys.stderr)
        return 1

    if arguments.extract_only:
        counts = results.write_csv()
        print("%d bakes, %d images: %s" % (counts[0], counts[1], results.folder))
        return 0

    again = arguments.force
    images_again = again or arguments.force_reference
    todo = []
    for bake, images in plan:
        needs_bake = again or not results.has_bake(bake)
        missing = [image for image in images if images_again or needs_bake or not results.has_image(image)]
        if not needs_bake and results.bakes[bake.id]["status"] != "done":
            missing = []   # crashed or stopped: no image
        todo.append((bake, needs_bake, missing))
    print("%d bakes to run (of %d), %d images to render (of %d)" % (sum(needed for _, needed, _ in todo), len(plan), sum(len(missing) for _, _, missing in todo),
                                                                    sum(len(images) for _, images in plan)))
    if arguments.dry_run:
        for bake, needs_bake, missing in todo:
            if needs_bake:
                print("bake   %s, %s" % (bake.scene.name, bake.name))
            for image in missing:
                print("image  %s" % image.label())
        return 0

    try:
        if hasattr(os, "getloadavg") and any(needed or missing for _, needed, missing in todo) and os.getloadavg()[0] > 1.5:
            print("warning: the computer is busy (load %.1f): the times will be too long" % os.getloadavg()[0])
        for scene in experiment.scenes:
            work = [entry for entry in todo if entry[0].scene is scene and (entry[1] or entry[2])]
            for bake, needs_bake, missing in work:
                if missing:
                    print("%s, references of %s" % (scene.name, bake.name))
                    if not runner.reference(bake, missing):
                        missing.clear()
            for bake, needs_bake, missing in work:
                print("%s, %s (%s)" % (scene.name, bake.name, bake.id))
                if needs_bake:
                    runner.bake(bake)
                if missing and results.bakes[bake.id]["status"] == "done":
                    runner.render(bake, missing)
                results.write_csv()
        counts = results.write_csv()
    except KeyboardInterrupt:
        results.write_csv()
        print("\ninterrupted: run it again to measure what is missing. %s" % results.folder)
        return 130
    print("%d bakes, %d images: %s%s" % (counts[0], counts[1], results.folder, "; %d measures failed" % runner.failures if runner.failures else ""))
    return 2 if runner.failures else 0


if __name__ == "__main__":
    sys.exit(main())
