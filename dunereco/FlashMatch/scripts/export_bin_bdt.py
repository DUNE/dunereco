#!/usr/bin/env python3
"""Export an XGBoost model (JSON) to the compact binary format (.bin) read by FlashMatchBDT.

The file also stores the names of the model inputs, in model order (see the feature table in
FlashMatchBDTAlg.cxx), and the parameters that define them, so that a model always runs with the
inputs it was trained with.

Example (FD-HD):
  export_bin_bdt.py bdt_augmented.json bdt_augmented.bin \\
      --features log10_pe dy dz abs_dy abs_dz chi2 chi y_width z_width width_sum pe_rank log10_pe_ratio n_candidates \\
      --param PEThreshold=100 --param MinChannels=0 --param SpatialSigma=62.64

Binary format (little endian), version 2:
  Header (24 bytes):
    char     magic[4]   = "BDT1"
    uint32_t version    = 2
    uint32_t num_trees
    uint32_t num_features
    uint32_t total_nodes
    float    base_margin
  Feature names (num_features entries): uint16_t length, then the characters
  Parameters: uint32_t count, then for each: uint16_t length, the characters of the name, double value
  Tree table (num_trees entries, 6 bytes each):
    uint32_t node_offset
    uint16_t num_nodes
  Node table (total_nodes entries, 10 bytes each):
    int16_t  feat       (feature index, or -1 if leaf)
    float    threshold  (split value if internal, weight if leaf)
    int16_t  left       (left child relative index, or -1 if leaf)
    int16_t  right      (right child relative index, or -1 if leaf)

Author: Pierre Granger (pierre.granger@cern.ch)
Date: 2026
"""

import os
import json
import struct
import argparse
import numpy as np


def pack_string(s: str) -> bytes:
    b = s.encode("ascii")
    return struct.pack("<H", len(b)) + b


def convert_json_to_bin(json_path: str, bin_path: str, features: list, params: dict):
    print(f"Loading {json_path} ...")
    with open(json_path, "r") as f:
        data = json.load(f)

    learner = data["learner"]
    trees = learner["gradient_booster"]["model"]["trees"]
    num_features = int(learner["learner_model_param"]["num_feature"])
    if len(features) != num_features:
        raise SystemExit(f"{json_path} has {num_features} features, but {len(features)} names were given")
    used = max(int(s) for t in trees for s, l in zip(t["split_indices"], t["left_children"]) if l != -1)
    if used >= num_features:
        raise SystemExit(f"a tree splits on feature {used}, beyond the {num_features} features")
    base_score = float(learner["learner_model_param"]["base_score"])
    base_margin = float(np.log(base_score / (1.0 - base_score)))

    num_trees = len(trees)
    total_nodes = sum(len(t["split_indices"]) for t in trees)

    print(f"  Trees: {num_trees}, Total nodes: {total_nodes}")
    print(f"  Base score: {base_score:.8f}, Base margin: {base_margin:.8f}")
    print(f"  Features: {' '.join(features)}")
    print(f"  Parameters: {' '.join(f'{k}={v:g}' for k, v in params.items())}")

    os.makedirs(os.path.dirname(os.path.abspath(bin_path)), exist_ok=True)
    with open(bin_path, "wb") as f_out:
        # 1. Header (24 bytes)
        f_out.write(b"BDT1")
        f_out.write(struct.pack("<IIIIf", 2, num_trees, num_features, total_nodes, base_margin))

        # 2. Feature names and parameters
        for name in features:
            f_out.write(pack_string(name))
        f_out.write(struct.pack("<I", len(params)))
        for name, value in params.items():
            f_out.write(pack_string(name) + struct.pack("<d", value))

        # 3. Tree table
        curr_offset = 0
        for t in trees:
            n_nodes = len(t["split_indices"])
            f_out.write(struct.pack("<IH", curr_offset, n_nodes))
            curr_offset += n_nodes

        # 4. Node table
        for t in trees:
            for feat, thresh, left, right in zip(t["split_indices"], t["split_conditions"],
                                                 t["left_children"], t["right_children"]):
                f_out.write(struct.pack("<hfhh", int(feat), float(thresh), int(left), int(right)))

    file_size_kb = os.path.getsize(bin_path) / 1024.0
    print(f"Successfully generated {bin_path} ({file_size_kb:.1f} KB)\n")


def parse_param(text: str):
    name, sep, value = text.partition("=")
    if not sep or not name:
        raise argparse.ArgumentTypeError(f"expected NAME=VALUE, got {text!r}")
    return name, float(value)


def main():
    parser = argparse.ArgumentParser(description="Convert an XGBoost JSON model to the FlashMatchBDT binary (.bin) format.")
    parser.add_argument("input_json", help="XGBoost JSON model")
    parser.add_argument("output_bin", help="Output binary file")
    parser.add_argument("--features", nargs="+", required=True,
                        help="Names of the model inputs, in model order (see FlashMatchBDTAlg.cxx)")
    parser.add_argument("--param", type=parse_param, action="append", default=[], metavar="NAME=VALUE",
                        help="Parameter that defines the features, e.g. PEThreshold=100 (repeatable)")
    args = parser.parse_args()
    convert_json_to_bin(args.input_json, args.output_bin, args.features, dict(args.param))


if __name__ == "__main__":
    main()
