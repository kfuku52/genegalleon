"""Publish matching FASTA/Newick names using CDSKIT maps and NWKIT parsing."""

import argparse
import shutil
from pathlib import Path
from tempfile import TemporaryDirectory

from cdskit.label_mapping import iter_fasta_headers, map_fasta_headers, shorten_labels, write_label_mapping
from cdskit.sequence_io import open_text
from nwkit.cli import parser
from nwkit.file_paths import validate_outputs_do_not_replace_inputs
from nwkit.output_transaction import output_transaction
from nwkit.rename import rename_main
from nwkit.util import read_tree


def shorten(input_fasta, output_fasta, input_newick, output_newick, max_length, *, paml=False):
    inputs = [Path(input_fasta), Path(input_newick)]
    outputs = [Path(output_fasta), Path(output_newick)]
    validate_outputs_do_not_replace_inputs(
        [("input", p) for p in inputs], [("output", p) for p in outputs])
    with open_text(inputs[0], newline="") as fasta:
        labels = list(iter_fasta_headers(fasta))
        mapping = shorten_labels(labels, int(max_length))
        tree = read_tree(str(inputs[1]), 1, True, quiet=True)
        tips = list(tree.leaf_names())
        # NWKIT marks singleton foreground branches on their terminal labels.
        # The #1 belongs to the branch, never to the shortened sequence ID.
        label_set = set(labels)
        tip_ids = [tip if tip in label_set else tip.removesuffix("#1") for tip in tips]
        if len(tips) != len(labels) or set(tip_ids) != label_set:
            raise ValueError("FASTA headers and tree tips must have matching unique labels")
        with output_transaction(outputs, create_parents=True) as staged:
            # CodeML always reads plain FASTA, even when no IDs need shortening.
            fasta.seek(0)
            with Path(staged[outputs[0]]).open("w", encoding="utf-8", newline="") as output:
                if mapping:
                    output.writelines(map_fasta_headers(fasta, mapping))
                else:
                    shutil.copyfileobj(fasta, output)
            tree_path = inputs[1]
            if mapping:
                tree_path = Path(staged[outputs[1]])
                with TemporaryDirectory(prefix="gg-label-map-") as temporary:
                    table = Path(temporary) / "mapping.tsv"
                    tree_mapping = {
                        tip: mapping[name] + tip[len(name):]
                        for tip, name in zip(tips, tip_ids, strict=True) if name in mapping
                    }
                    write_label_mapping(tree_mapping, table)
                    args = parser.parse_args([
                        "rename", "--infile", str(inputs[1]), "--outfile", str(tree_path),
                        "--format", "1", "--outformat", "1", "--name-tsv", str(table),
                        "--target", "leaf", "--require-all-old-names", "yes"])
                    rename_main(args)
                result = read_tree(str(tree_path), 1, True, quiet=True)
                expected = [tree_mapping.get(tip, tip) for tip in tips]
                if list(result.leaf_names()) != expected:
                    raise ValueError("Renamed FASTA and tree disagree")
            if paml:
                # Give CodeML an explicit tree count so it stops after this tree.
                newick = tree_path.read_bytes().rstrip()
                Path(staged[outputs[1]]).write_bytes(f"{len(labels)} 1\n".encode() + newick + b"\n")
            elif not mapping:
                shutil.copyfile(tree_path, staged[outputs[1]])


def main():
    arguments = argparse.ArgumentParser(description=__doc__)
    arguments.add_argument("input_fasta")
    arguments.add_argument("output_fasta")
    arguments.add_argument("input_newick")
    arguments.add_argument("output_newick")
    arguments.add_argument("max_length", type=int)
    arguments.add_argument("--paml", action="store_true", help="Include the PAML sequence and tree counts")
    args = arguments.parse_args()
    shorten(args.input_fasta, args.output_fasta, args.input_newick, args.output_newick, args.max_length, paml=args.paml)


if __name__ == "__main__":
    main()
