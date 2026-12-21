"""Translate fitted IQ-TREE and GeneRax GTR/LG models for re-optimization."""

import argparse
import re
import sys
from pathlib import Path

try:
    from nwkit.radte_initial import parse_initial_model
except ImportError as exc:
    raise SystemExit(
        "Fitted model reuse requires nwkit.radte_initial.parse_initial_model. "
        f"Update the GeneGalleon container or its NWKIT installation. Import failed: {exc}"
    ) from exc


def iqtree_start(report):
    # Only the quoted AliSim model is data. Never execute the example command.
    with report.open(encoding="utf-8") as stream:
        for line in stream:
            match = re.search(r'--alisim\s+.*?\s-m\s+"([^"]+)"', line)
            if match:
                return match[1]
    raise ValueError(f"No fitted AliSim model in {report}")


def generax_start(directory):
    # GeneRax 2 stores one checkpoint per family at each optimization step.
    steps = [p for p in directory.glob("gene_optimization_*") if p.name.split("_")[-1].isdigit()]
    if not steps:
        raise ValueError(f"No GeneRax optimization steps in {directory}")
    latest = max(steps, key=lambda p: int(p.name.split("_")[-1]))
    path = latest / "checkpoints/family_1"
    with path.open(encoding="utf-8") as stream:
        stream.readline()  # Tree
        model = stream.readline().strip()
    match = re.fullmatch(
        r"(?:GTR\{([^}]+)\}\+FU\{[^}]+\}|LG)\+"
        r"(?:R(\d+)\{([^}]+)\}\{([^}]+)\}|G(\d+)m\{([^}]+)\})", model
    )
    if not match:
        raise ValueError(f"Expected a fitted GeneRax GTR or LG model in {path}")
    prefix = "LG"
    if match[1] is not None:
        exchanges = match[1].split("/")
        if len(exchanges) != 6:
            raise ValueError(f"Expected six GeneRax exchangeabilities in {path}")
        prefix = f"GTR{{{','.join(exchanges)}}}+F"
    if match[5]:
        # GeneRax's m denotes mean rates within discrete gamma categories.
        return f"{prefix}+G{match[5]}{{{match[6]}}}"
    rates, weights = match[3].split("/"), match[4].split("/")
    pairs = ",".join(v for pair in zip(weights, rates, strict=True) for v in pair)
    return f"{prefix}+R{match[2]}{{{pairs}}}"


def main():
    if sys.argv[1:] == ["--check-runtime"]:
        return
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", required=True)
    parser.add_argument("source", choices=["iqtree", "generax"])
    parser.add_argument("path", type=Path)
    args = parser.parse_args()
    requested = re.fullmatch(r"(GTR(?:\+F)?|LG)\+([RG])([1-9][0-9]*)", args.model)
    if not requested:
        parser.error(f"Unsupported starting model {args.model}")
    try:
        read_start = iqtree_start if args.source == "iqtree" else generax_start
        start = read_start(args.path)
        base, suffix, categories = requested.groups()
        parse_initial_model(
            start, int(categories), base=base.split("+")[0].lower(),
            mixture="free" if suffix == "R" else "gamma",
        )
        # Keep empirical frequencies. Passing +F{...} would specify a vector.
        print(re.sub(r"\+F\{[^}]+\}", "+F", start))
    except (OSError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
