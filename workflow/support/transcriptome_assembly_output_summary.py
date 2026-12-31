#!/usr/bin/env python3
# coding: utf-8

import argparse
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy
import pandas

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

AMALGKIT_SAFELY_REMOVED_SUFFIX = ".safely_removed"
LEGACY_SAFELY_REMOVED_SUFFIX = "_safely_removed.txt"
SAFELY_REMOVED_SUMMARY_COLUMN = "safely_removed"
SAFELY_REMOVED_DISPLAY_GLOB = "amalgkit_getfastq/<species>/*.safely_removed"


def is_amalgkit_safely_removed_flag(filename):
    return filename.endswith(AMALGKIT_SAFELY_REMOVED_SUFFIX)


def is_legacy_safely_removed_flag(filename):
    return filename.endswith(LEGACY_SAFELY_REMOVED_SUFFIX)


def build_arg_parser():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--dir_transcriptome_assembly",
        metavar="PATH",
        type=str,
        required=True,
        help="Path used by --dir_transcriptome_assembly.",
    )
    parser.add_argument(
        "--gg_workspace_input_dir", metavar="PATH", type=str, default="", help="Path used by --gg_workspace_input_dir."
    )
    parser.add_argument(
        "--mode",
        metavar="MODE",
        type=str,
        choices=["auto", "sraid", "fastq", "metadata", "mintx"],
        required=True,
        help="Value used by this argument.",
    )
    parser.add_argument("--out", metavar="PATH", type=str, required=True, help="Path used by --out.")
    parser.add_argument("--ncpu", metavar="INT", default=1, type=int, help="Number of worker threads.")
    return parser


def sorted_entries(path):
    return sorted([entry for entry in os.listdir(path) if not entry.startswith(".")])


def infer_input_root_from_output_dir(transcriptome_output_dir):
    output_root = os.path.dirname(os.path.realpath(transcriptome_output_dir))
    workspace_root = os.path.dirname(output_root)
    return os.path.join(workspace_root, "input")


def collect_species_from_sra_list(input_root):
    input_dir = os.path.join(input_root, "query_sra_id")
    if not os.path.isdir(input_dir):
        raise FileNotFoundError(f"Directory not found: {input_dir}")
    return [filename.split(".")[0] for filename in sorted_entries(input_dir) if filename.endswith(".txt")]


def collect_species_from_fastq(input_root):
    input_dir = os.path.join(input_root, "species_rnaseq")
    if not os.path.isdir(input_dir):
        raise FileNotFoundError(f"Directory not found: {input_dir}")
    out = []
    for dirname in sorted_entries(input_dir):
        dir_path = os.path.join(input_dir, dirname)
        if os.path.isdir(dir_path):
            out.append(dirname)
    return out


def collect_species_from_metadata(input_root):
    input_dir = os.path.join(input_root, "amalgkit_metadata")
    if not os.path.isdir(input_dir):
        raise FileNotFoundError(f"Directory not found: {input_dir}")
    return [
        filename[: -len("_metadata.tsv")]
        for filename in sorted_entries(input_dir)
        if filename.endswith("_metadata.tsv")
    ]


def collect_input_species(input_root, mode):
    if mode == "sraid":
        return collect_species_from_sra_list(input_root)
    if mode == "fastq":
        return collect_species_from_fastq(input_root)
    if mode == "metadata":
        return collect_species_from_metadata(input_root)

    # auto mode: pick the first source with non-empty entries
    for collector in [collect_species_from_sra_list, collect_species_from_fastq, collect_species_from_metadata]:
        try:
            out = collector(input_root)
        except FileNotFoundError:
            continue
        if out:
            return out
    return []


def collect_species_ids_for_subdir(base_dir, subdir):
    from species_labeling import extract_species_label

    subdir_path = os.path.realpath(os.path.join(base_dir, subdir))
    files = sorted_entries(subdir_path)
    if subdir == "amalgkit_getfastq":
        species_ids_in_files = set()
        for f in files:
            if is_legacy_safely_removed_flag(f):
                species_id = extract_species_label(f, strip_extension=True)
                species_ids_in_files.add(species_id)
            else:
                path = os.path.join(subdir_path, f)
                if os.path.isdir(path) and sorted_entries(path):
                    species_ids_in_files.add(f)
        return species_ids_in_files
    return {
        species_id for species_id in (extract_species_label(f, strip_extension=True) for f in files) if species_id != ""
    }


def collect_safely_removed_species_ids(base_dir):
    from species_labeling import extract_species_label

    flagdir_path = os.path.realpath(os.path.join(base_dir, "amalgkit_getfastq"))
    if not os.path.isdir(flagdir_path):
        return set()

    safely_removed_species_ids = set()
    for entry in sorted_entries(flagdir_path):
        entry_path = os.path.join(flagdir_path, entry)
        if is_legacy_safely_removed_flag(entry):
            species_id = extract_species_label(entry, strip_extension=True)
            if species_id != "":
                safely_removed_species_ids.add(species_id)
            continue
        if not os.path.isdir(entry_path):
            continue
        nested_files = sorted_entries(entry_path)
        # Current amalgkit stores each library in <species>/<run>/.
        # Older runs wrote the markers directly under <species>/.
        if any(is_amalgkit_safely_removed_flag(name) for name in nested_files) or any(
            is_amalgkit_safely_removed_flag(name)
            for run in nested_files
            if os.path.isdir(os.path.join(entry_path, run))
            for name in sorted_entries(os.path.join(entry_path, run))
        ):
            safely_removed_species_ids.add(entry)
    return safely_removed_species_ids


def run(args):
    print("args:", vars(args))
    start = time.time()

    base_dir = args.dir_transcriptome_assembly
    input_root = (
        args.gg_workspace_input_dir if args.gg_workspace_input_dir else infer_input_root_from_output_dir(base_dir)
    )
    mintx_input = Path(input_root) / "mintx"
    mintx_output = Path(base_dir) / "mintx"
    input_species_list = [] if args.mode == "mintx" else collect_input_species(input_root, args.mode)
    if args.mode == "mintx" or (args.mode == "auto" and not input_species_list
                                 and mintx_input.is_dir() and mintx_output.is_dir()):
        from gg_mintx import complete, plan_files

        plans = plan_files(mintx_input)
        df = pandas.DataFrame(index=[p.stem for p in plans])
        df.index.name = "species"
        df["GG_ARRAY_TASK_ID"] = range(1, len(plans) + 1)
        df["mintx"] = [int(complete(mintx_output / p.stem, p)) for p in plans]
        incomplete = df.loc[df["mintx"] == 0, "GG_ARRAY_TASK_ID"]
        print("Incomplete MinTx job IDs:", ",".join(map(str, incomplete)))
        df.to_csv(args.out, index=True, sep="\t")
        return

    subdirs = sorted_entries(base_dir)
    subdirs = [sd for sd in subdirs if sd != "mintx" and os.path.isdir(os.path.join(base_dir, sd))]
    candidate_subdirs = [sd for sd in subdirs if sd not in ["annotation_summary", "tmp"]]

    species_ids_per_subdir = {}
    if args.ncpu > 1 and len(candidate_subdirs) > 1:
        max_workers = min(args.ncpu, len(candidate_subdirs))
        with ThreadPoolExecutor(max_workers=max_workers) as executor:
            future_map = {
                executor.submit(collect_species_ids_for_subdir, base_dir, subdir): subdir
                for subdir in candidate_subdirs
            }
            for future in as_completed(future_map):
                subdir = future_map[future]
                species_ids_per_subdir[subdir] = future.result()
    else:
        for subdir in candidate_subdirs:
            species_ids_per_subdir[subdir] = collect_species_ids_for_subdir(base_dir, subdir)

    if not input_species_list:
        input_species_list = sorted({sid for ids in species_ids_per_subdir.values() for sid in ids if sid})
        if input_species_list:
            print(
                "Input species could not be collected from input directories. Falling back to output-derived species list."
            )

    df = pandas.DataFrame(index=input_species_list)
    df.index.name = "species"
    df["GG_ARRAY_TASK_ID"] = numpy.arange(1, df.shape[0] + 1)

    df = pandas.concat([df, pandas.DataFrame(data=0, index=df.index, columns=subdirs, dtype=int)], axis=1)
    species_index_set = set(df.index)
    for subdir in subdirs:
        if subdir in ["annotation_summary", "tmp"]:
            continue
        species_ids_in_files = species_ids_per_subdir.get(subdir, set())
        species_ids_with_file = list(species_ids_in_files & species_index_set)
        df.loc[species_ids_with_file, subdir] = 1
        num_missing = (df.loc[:, subdir] == 0).sum()
        txt = "Subdirectory {}: {:,} / {:,} files are missing."
        print(txt.format(subdir, num_missing, df.shape[0]))

    df = pandas.concat(
        [df, pandas.DataFrame(data=0, index=df.index, columns=[SAFELY_REMOVED_SUMMARY_COLUMN], dtype=int)],
        axis=1,
    )
    safely_removed_species_ids = collect_safely_removed_species_ids(base_dir)
    safely_removed_species_ids_with_file = list(safely_removed_species_ids & set(df.index))
    df.loc[safely_removed_species_ids_with_file, SAFELY_REMOVED_SUMMARY_COLUMN] = 1
    num_missing = (df[SAFELY_REMOVED_SUMMARY_COLUMN] == 0).sum()
    print("{}: {:,} / {:,} files are missing.".format(SAFELY_REMOVED_DISPLAY_GLOB, num_missing, df.shape[0]))

    incomplete_ids = df.loc[df[SAFELY_REMOVED_SUMMARY_COLUMN] == 0, "GG_ARRAY_TASK_ID"].astype(int).tolist()
    print(
        "Incomplete job IDs (based on {}):".format(SAFELY_REMOVED_DISPLAY_GLOB),
        ",".join(str(x) for x in sorted(incomplete_ids)),
    )

    print("Writing output file:", args.out, flush=True)
    df.to_csv(args.out, index=True, sep="\t")
    print("Done. Elapsed time: {:,} sec".format(int(time.time() - start)))


def main():
    parser = build_arg_parser()
    args = parser.parse_args()
    args.ncpu = max(1, int(args.ncpu))
    run(args)


if __name__ == "__main__":
    main()
