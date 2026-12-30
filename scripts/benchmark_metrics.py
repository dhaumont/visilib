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

"""The metrics of the benchmark (see benchmark.py): one column of bakes.csv or of images.csv each, in the order of these
lists. A metric is a name, with its unit, and a function of what was measured; to add one, add a line, then run
benchmark.py EXPERIMENT --extract-only.

A metric of a bake reads b:
  b.info       bake.json, what the bake as a whole gave;
  b.receivers  the DataFrame of receivers.csv, a row per side of a receiver;
  b.queries    those of its rows that ran a query: an unlit side runs none.
The columns of the counters bear the names of HelperStatisticCollector::getCounterName, those of the timers the suffix
_seconds. A query that timed out has its time and its counters, but no tree: its tree_* and leaves_* are missing.

A metric of an image reads i:
  i.info       its line of images.jsonl;
  i.runs       a DataFrame of a row per repetition: seconds, setup_seconds, view_seconds.

A metric that raises, or gives nothing, leaves its cell empty. A whole one is written without decimals."""


class Metric:
    def __init__(self, name, compute, whole=False):
        self.name = name
        self.compute = compute
        self.whole = whole


def count(name, compute):
    return Metric(name, compute, whole=True)


def status_count(status):
    return lambda b: (b.receivers["status"] == status).sum()


def worst(column, result):
    """The value of a column for the query where another one is the largest."""
    return lambda b: b.queries.loc[b.queries[column].idxmax(), result]


BAKE_METRICS = [
    count("triangles", lambda b: b.info["triangles"]),
    count("patches", lambda b: b.info["patches"]),
    count("ground_patches", lambda b: b.info["ground_patches"]),
    Metric("wall_seconds", lambda b: b.info["wall_seconds"]),
    Metric("query_seconds_total", lambda b: b.queries["seconds"].sum()),
    Metric("setup_seconds", lambda b: b.info["setup_seconds"]),
    count("queries", lambda b: b.queries["queries"].sum()),
    count("sides_tree", status_count("tree")),
    count("sides_unlit", status_count("unlit")),
    count("sides_timed_out", status_count("timed_out")),
    count("sides_failed", status_count("failed")),
    Metric("query_seconds_mean", lambda b: b.queries["seconds"].mean()),
    Metric("query_seconds_median", lambda b: b.queries["seconds"].median()),
    Metric("query_seconds_p95", lambda b: b.queries["seconds"].quantile(0.95)),
    Metric("query_seconds_max", lambda b: b.queries["seconds"].max()),
    count("splits_total", lambda b: b.queries["polytope_split"].sum()),
    Metric("splits_mean", lambda b: b.queries["polytope_split"].mean()),
    Metric("splits_median", lambda b: b.queries["polytope_split"].median()),
    Metric("splits_p95", lambda b: b.queries["polytope_split"].quantile(0.95)),
    count("splits_max", lambda b: b.queries["polytope_split"].max()),
    Metric("tree_depth_mean", lambda b: b.queries["tree_depth"].mean()),
    count("tree_depth_max", lambda b: b.queries["tree_depth"].max()),
    count("tree_nodes_total", lambda b: b.queries["tree_nodes"].sum()),
    Metric("tree_nodes_mean", lambda b: b.queries["tree_nodes"].mean()),
    count("tree_nodes_max", lambda b: b.queries["tree_nodes"].max()),
    count("leaves_visible", lambda b: b.queries["leaves_visible"].sum()),
    count("leaves_hidden", lambda b: b.queries["leaves_hidden"].sum()),
    count("leaves_undecided", lambda b: b.queries["leaves_undecided"].sum()),
    count("worst_time_patch", worst("seconds", "patch")),
    Metric("worst_time_side", worst("seconds", "side")),
    Metric("worst_time_seconds", worst("seconds", "seconds")),
    count("worst_time_splits", worst("seconds", "polytope_split")),
    count("worst_time_tree_depth", worst("seconds", "tree_depth")),
    count("worst_splits_patch", worst("polytope_split", "patch")),
    Metric("worst_splits_side", worst("polytope_split", "side")),
    Metric("worst_splits_seconds", worst("polytope_split", "seconds")),
    count("worst_splits_splits", worst("polytope_split", "polytope_split")),
    count("worst_splits_tree_depth", worst("polytope_split", "tree_depth")),
    count("worst_depth_patch", worst("tree_depth", "patch")),
    Metric("worst_depth_side", worst("tree_depth", "side")),
    Metric("worst_depth_seconds", worst("tree_depth", "seconds")),
    count("worst_depth_splits", worst("tree_depth", "polytope_split")),
    count("worst_depth_tree_depth", worst("tree_depth", "tree_depth")),
    count("file_bytes", lambda b: b.info["file_bytes"]),
]


def per_pixel(cost, value):
    return lambda i: i.info[cost][value]


def per_tree(field):
    return lambda i: i.info[field] / i.info["lazy_trees"] if i.info["method"] == "lazy" and i.info["lazy_trees"] else None


def per_point(field):
    return lambda i: i.info[field] / i.info["volume_points"] if i.info["volume_points"] else None


IMAGE_METRICS = [
    Metric("seconds_median", lambda i: i.runs["seconds"].median()),
    Metric("seconds_min", lambda i: i.runs["seconds"].min()),
    Metric("seconds_max", lambda i: i.runs["seconds"].max()),
    Metric("setup_seconds_median", lambda i: i.runs["setup_seconds"].median()),
    Metric("rays_per_second", lambda i: (i.info["view_rays"] + i.info["shadow_rays"]) / i.runs["seconds"].median()),
    count("view_rays", lambda i: i.info["view_rays"]),
    count("shadow_rays", lambda i: i.info["shadow_rays"]),
    count("receiver_pixels", lambda i: i.info["receiver_pixels"]),
    count("undecided_pixels", lambda i: i.info["undecided_pixels"]),
    count("unresolved_pixels", lambda i: i.info["unresolved_pixels"]),
    Metric("nodes_pixel_mean", per_pixel("nodes_per_pixel", "mean")),
    count("nodes_pixel_median", per_pixel("nodes_per_pixel", "median")),
    count("nodes_pixel_p95", per_pixel("nodes_per_pixel", "p95")),
    count("nodes_pixel_max", per_pixel("nodes_per_pixel", "max")),
    count("nodes_pixel_worst_x", per_pixel("nodes_per_pixel", "worst_x")),
    count("nodes_pixel_worst_y", per_pixel("nodes_per_pixel", "worst_y")),
    Metric("shadow_rays_pixel_mean", per_pixel("shadow_rays_per_pixel", "mean")),
    count("shadow_rays_pixel_p95", per_pixel("shadow_rays_per_pixel", "p95")),
    count("shadow_rays_pixel_max", per_pixel("shadow_rays_per_pixel", "max")),
    count("shadow_rays_pixel_worst_x", per_pixel("shadow_rays_per_pixel", "worst_x")),
    count("shadow_rays_pixel_worst_y", per_pixel("shadow_rays_per_pixel", "worst_y")),
    count("lazy_trees", lambda i: i.info["lazy_trees"] if i.info["method"] == "lazy" else None),
    Metric("lazy_tree_occluders_mean", per_tree("lazy_occluders")),
    Metric("lazy_tree_nodes_mean", per_tree("lazy_nodes")),
    Metric("volume_edges_tested_per_point", per_point("volume_tested")),
    Metric("volume_edges_projected_per_point", per_point("volume_projected")),
    # the visible share of the light (0 to 1) against the reference image, over the pixels lit in both
    Metric("error_rmse", lambda i: i.info["error"]["rmse"]),
    Metric("error_max", lambda i: i.info["error"]["max"]),
    count("error_mismatched_pixels", lambda i: i.info["error"]["mismatched_pixels"]),
    Metric("reference", lambda i: i.info["reference"]),
    # relative to the results folder; none when the experiment writes no PNG files
    Metric("png", lambda i: i.info.get("png")),
    Metric("error_png", lambda i: i.info.get("error_png")),
]
