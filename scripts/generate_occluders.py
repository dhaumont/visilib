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

"""Write a JSON description in demo/data/occluders for every .obj and .glb geometry file of demo/data that none has yet.

A geometry file is described when a JSON file of the occluder folder names it: its "filename", resolved against the
occluder folder, is that file. The files of the occluder folder itself are scanned too (the generated scenes), but
they all have a description already.

A new description is the one of an imported model: size 1, no rotation, fitToUnitBox on (a model written in any units
is brought to the unit box). Its stem is model_<name>, <name> the file name in snake case (camelCase split, every run
of other characters a single "_"); if a JSON file of that stem exists already (for another geometry file), the
extension is added (model_cactus_glb), then a number. The label of the Geometry combo is the stem in upper case.

Existing JSON files are never changed. Run from anywhere: scripts/generate_occluders.py [--dry-run]
"""

import json
import os
import re
import sys

DATA_FOLDER = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "demo", "data")
OCCLUDER_FOLDER = os.path.join(DATA_FOLDER, "occluders")
FORMATS = {".obj": "obj", ".glb": "glb"}


def findGeometryFiles():
    """The .obj and .glb files under the data folder, sorted."""
    found = []
    for root, _, files in os.walk(DATA_FOLDER):
        for name in files:
            if os.path.splitext(name)[1].lower() in FORMATS:
                found.append(os.path.normpath(os.path.join(root, name)))
    return sorted(found)


def findDescribedFiles():
    """The geometry files the JSON files of the occluder folder name, resolved to absolute paths."""
    described = set()
    for name in os.listdir(OCCLUDER_FOLDER):
        if not name.endswith(".json"):
            continue
        try:
            with open(os.path.join(OCCLUDER_FOLDER, name)) as file:
                filename = json.load(file).get("filename")
        except (OSError, ValueError) as error:
            print("warning: %s is not read: %s" % (name, error), file=sys.stderr)
            continue
        if filename:
            described.add(os.path.normpath(os.path.join(OCCLUDER_FOLDER, filename)))
    return described


def toSnakeCase(aName):
    """sphereWithHoles2 -> sphere_with_holes2, bench__park_-_4mb -> bench_park_4mb, BIRCH01 -> birch01."""
    name = re.sub(r"([a-z0-9])([A-Z])", r"\1_\2", aName)
    name = re.sub(r"[^A-Za-z0-9]+", "_", name)
    return name.strip("_").lower()


def chooseStem(aGeometryFile):
    """A stem no JSON file of the occluder folder has yet."""
    base, extension = os.path.splitext(os.path.basename(aGeometryFile))
    stem = "model_" + toSnakeCase(base)
    candidates = [stem, stem + "_" + extension[1:].lower()]
    index = 2
    while True:
        for candidate in candidates:
            if not os.path.exists(os.path.join(OCCLUDER_FOLDER, candidate + ".json")):
                return candidate
        candidates = ["%s_%d" % (stem, index)]
        index += 1


def makeDescription(aGeometryFile, aStem):
    extension = os.path.splitext(aGeometryFile)[1].lower()
    return {
        "name": aStem.upper(),
        "filename": os.path.relpath(aGeometryFile, OCCLUDER_FOLDER).replace(os.sep, "/"),
        "format": FORMATS[extension],
        "size": 1.0,
        "rotationX": 0.0,
        "rotationY": 0.0,
        "rotationZ": 0.0,
        "fitToUnitBox": True,
    }


def main():
    dryRun = "--dry-run" in sys.argv[1:]
    described = findDescribedFiles()
    created = 0
    for geometryFile in findGeometryFiles():
        if geometryFile in described:
            continue
        stem = chooseStem(geometryFile)
        path = os.path.join(OCCLUDER_FOLDER, stem + ".json")
        print("%s %s -> %s" % ("would write" if dryRun else "writing", os.path.relpath(path, DATA_FOLDER),
                               os.path.relpath(geometryFile, DATA_FOLDER)))
        if not dryRun:
            with open(path, "w") as file:
                json.dump(makeDescription(geometryFile, stem), file, indent=2)
                file.write("\n")
        created += 1
    print("%d new description(s)%s" % (created, " (dry run)" if dryRun else ""))


if __name__ == "__main__":
    main()
