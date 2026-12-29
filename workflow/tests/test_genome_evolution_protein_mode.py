import gzip
import hashlib
import json
import os
import re
import shlex
import shutil
import stat
import subprocess
import sys
import zipfile
from pathlib import Path
from typing import Optional

import pandas
import pytest

from workflow.support.shared_namespace_lock import inspect_lock

REPO_ROOT = Path(__file__).resolve().parents[2]
WORKFLOW_DIR = REPO_ROOT / "workflow"
CORE_PATH = WORKFLOW_DIR / "core" / "gg_genome_evolution_core.sh"
ENTRYPOINT_PATH = WORKFLOW_DIR / "gg_genome_evolution_entrypoint.sh"
BASH_FOR_TESTS = shutil.which("bash") or "/bin/bash"
SYSTEM_BASH_MAJOR = int(
    subprocess.run(
        [BASH_FOR_TESTS, "-c", "printf '%s' \"${BASH_VERSINFO[0]}\""],
        capture_output=True,
        text=True,
        check=False,
    ).stdout
    or "0"
)


def _write_executable(path: Path, body: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(body, encoding="utf-8")
    path.chmod(path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)


def _prepare_stub_binaries(tmp_path: Path) -> Path:
    bin_dir = tmp_path / "bin"
    capture_dir = tmp_path / "capture"
    capture_dir.mkdir(parents=True, exist_ok=True)

    _write_executable(
        bin_dir / "parallel",
        r"""#!/usr/bin/env bash
set -euo pipefail
func=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    --jobs)
      shift 2
      ;;
    :::)
      shift
      break
      ;;
    *)
      if [[ -z "${func}" ]]; then
        func="$1"
      fi
      shift
      ;;
  esac
done
for item in "$@"; do
  bash -c "${func} \"\$1\"" _ "${item}"
done
""",
    )

    _write_executable(
        bin_dir / "conda",
        """#!/usr/bin/env bash
set -euo pipefail
if [[ "${1:-}" == "shell.bash" && "${2:-}" == "hook" ]]; then
  cat <<'EOF'
conda() {
  return 0
}
EOF
  exit 0
fi
exit 0
""",
    )

    _write_executable(
        bin_dir / "micromamba",
        """#!/usr/bin/env bash
set -euo pipefail
if [[ ${1:-} == shell && ${2:-} == hook && ${3:-} == --shell && ${4:-} == bash ]]; then
  cat <<'EOF'
conda() {
  return 0
}
EOF
  exit 0
fi
exit 0
""",
    )

    _write_executable(
        bin_dir / "seqkit",
        r"""#!/usr/bin/env python3
import gzip
import os
import re
import sys


STANDARD_CODE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


def parse_fasta(lines):
    records = []
    header = None
    seq_chunks = []
    for raw_line in lines:
        line = raw_line.rstrip("\n")
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(seq_chunks)))
            header = line[1:]
            seq_chunks = []
            continue
        seq_chunks.append(line.strip())
    if header is not None:
        records.append((header, "".join(seq_chunks)))
    return records


def load_records(path):
    if path:
        opener = gzip.open if path.endswith(".gz") else open
        with opener(path, "rt", encoding="utf-8") as handle:
            return parse_fasta(handle)
    return parse_fasta(sys.stdin)


def write_records(records, handle):
    for header, sequence in records:
        handle.write(f">{header}\n{sequence}\n")


def apply_translation(records, transl_table):
    code = dict(STANDARD_CODE)
    if transl_table == "6":
        code["TAA"] = "Q"
        code["TAG"] = "Q"
    translated = []
    for header, sequence in records:
        sequence = sequence.upper()
        residues = []
        for idx in range(0, len(sequence) - len(sequence) % 3, 3):
            codon = sequence[idx:idx + 3]
            residues.append(code.get(codon, "X"))
        translated.append((header, "".join(residues)))
    return translated


def main():
    if len(sys.argv) < 2:
        raise SystemExit("seqkit stub requires a subcommand")
    subcommand = sys.argv[1]
    args = sys.argv[2:]

    if subcommand == "seq":
        input_path = None
        out_path = None
        remove_gaps = False
        name_only = False
        idx = 0
        while idx < len(args):
            arg = args[idx]
            if arg == "--threads":
                idx += 2
            elif arg == "--out-file":
                out_path = args[idx + 1]
                idx += 2
            elif arg == "--remove-gaps":
                remove_gaps = True
                idx += 1
            elif arg == "--name":
                name_only = True
                idx += 1
            elif arg.startswith("-"):
                raise SystemExit(f"Unsupported seqkit seq option: {arg}")
            else:
                input_path = arg
                idx += 1
        records = load_records(input_path)
        if remove_gaps:
            records = [(header, sequence.replace("-", "")) for header, sequence in records]
        opener = gzip.open if out_path and out_path.endswith(".gz") else open
        output_handle = opener(out_path, "wt", encoding="utf-8") if out_path else sys.stdout
        try:
            if name_only:
                for header, _sequence in records:
                    output_handle.write(f"{header.split()[0]}\n")
            else:
                write_records(records, output_handle)
        finally:
            if out_path:
                output_handle.close()
        return

    if subcommand == "replace":
        input_path = None
        pattern = None
        replacement = ""
        by_seq = False
        ignore_case = False
        idx = 0
        while idx < len(args):
            arg = args[idx]
            if arg == "--threads":
                idx += 2
            elif arg == "--pattern":
                pattern = args[idx + 1]
                idx += 2
            elif arg == "--replacement":
                replacement = args[idx + 1]
                idx += 2
            elif arg == "--by-seq":
                by_seq = True
                idx += 1
            elif arg == "--ignore-case":
                ignore_case = True
                idx += 1
            elif arg.startswith("-"):
                raise SystemExit(f"Unsupported seqkit replace option: {arg}")
            else:
                input_path = arg
                idx += 1
        flags = re.IGNORECASE if ignore_case else 0
        records = load_records(input_path)
        updated = []
        for header, sequence in records:
            if by_seq:
                sequence = re.sub(pattern, replacement, sequence, flags=flags)
            else:
                header = re.sub(pattern, replacement, header, flags=flags)
            updated.append((header, sequence))
        write_records(updated, sys.stdout)
        return

    if subcommand == "translate":
        input_path = None
        transl_table = "1"
        idx = 0
        while idx < len(args):
            arg = args[idx]
            if arg == "--threads":
                idx += 2
            elif arg == "--transl-table":
                transl_table = args[idx + 1]
                idx += 2
            elif arg == "--allow-unknown-codon":
                idx += 1
            elif arg.startswith("-"):
                raise SystemExit(f"Unsupported seqkit translate option: {arg}")
            else:
                input_path = arg
                idx += 1
        write_records(apply_translation(load_records(input_path), transl_table), sys.stdout)
        return

    raise SystemExit(f"Unsupported seqkit subcommand: {subcommand}")


if __name__ == "__main__":
    main()
""",
    )

    _write_executable(
        bin_dir / "ulimit",
        """#!/usr/bin/env bash
exit 0
""",
    )

    _write_executable(
        bin_dir / "orthofinder",
        f"""#!/usr/bin/env bash
set -euo pipefail
if [[ "${{1:-}}" == "-v" ]]; then
  echo "OrthoFinder:v2.5.5"
  exit 0
fi
capture_dir={shlex.quote(str(capture_dir))}
printf '%s\n' "$*" >> "${{capture_dir}}/orthofinder_args.txt"
input_dir=""
output_dir=""
run_name=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    -f)
      input_dir="$2"
      shift 2
      ;;
    -o)
      output_dir="$2"
      shift 2
      ;;
    -n)
      run_name="$2"
      shift 2
      ;;
    --assign)
      input_dir="$2"
      shift 2
      ;;
    --core)
      test -s "$2/WorkingDirectory/clusters_OrthoFinder0_id_pairs.txt"
      test -s "$2/WorkingDirectory/Sequences_ids/OG0000001.fa"
      printf 'checked\n' > "${{capture_dir}}/assign_core_working_directory.txt"
      output_dir="$(dirname "$2")"
      shift 2
      ;;
    -s)
      cp "$2" "${{capture_dir}}/orthofinder_species_tree.$(wc -l < "${{capture_dir}}/orthofinder_args.txt").nwk"
      shift 2
      ;;
    *)
      shift
      ;;
  esac
done
if [[ -z "${{input_dir}}" || -z "${{output_dir}}" || -z "${{run_name}}" ]]; then
  echo "orthofinder stub requires input_dir, output_dir, and run_name" >&2
  exit 1
fi
results_dir="${{output_dir}}/Results_${{run_name}}"
mkdir -p \
  "${{results_dir}}/Orthogroups" \
  "${{results_dir}}/Phylogenetic_Hierarchical_Orthogroups" \
  "${{results_dir}}/WorkingDirectory/Sequences_ids" \
  "${{results_dir}}/WorkingDirectory/Alignments_ids" \
  "${{results_dir}}/WorkingDirectory/Trees_ids" \
  "${{results_dir}}/Orthogroup_Sequences" \
  "${{results_dir}}/MultipleSequenceAlignments" \
  "${{results_dir}}/Resolved_Gene_Trees" \
  "${{results_dir}}/Species_Tree"
printf '>0_0\nMPEP\n' > "${{results_dir}}/WorkingDirectory/Sequences_ids/OG0000001.fa"
printf '>0_0\nM-PEP\n' > "${{results_dir}}/WorkingDirectory/Alignments_ids/OG0000001.fa"
printf '(0_0:1,1_0:1);\n' > "${{results_dir}}/WorkingDirectory/Trees_ids/OG0000001.txt"
printf '>gene1\nMPEP\n' > "${{results_dir}}/Orthogroup_Sequences/OG0000001.fa"
printf '>gene1\nM-PEP\n' > "${{results_dir}}/MultipleSequenceAlignments/OG0000001.fa"
printf '(gene1:1,gene2:1);\n' > "${{results_dir}}/Resolved_Gene_Trees/OG0000001_tree.txt"
printf '(species1:1,species2:1);\n' > "${{results_dir}}/Species_Tree/SpeciesTree_rooted.txt"
if [[ "${{run_name}}" == "core" ]]; then
  printf '0_0 1_0\n' > "${{results_dir}}/WorkingDirectory/clusters_OrthoFinder0_id_pairs.txt"
fi
if [[ "${{GG_TEST_ORTHOFINDER_FAIL_RUN:-}}" == "${{run_name}}" ]]; then
  exit 9
fi
input_capture="${{capture_dir}}/input_files_${{run_name}}.txt"
proteins_capture="${{capture_dir}}/proteins_${{run_name}}.fasta"
find "${{input_dir}}" -maxdepth 1 -type f ! -name '.*' | sort > "${{input_capture}}"
cat "${{input_capture}}" > "${{capture_dir}}/input_files.txt"
>"${{proteins_capture}}"
>"${{capture_dir}}/proteins.fasta"
while IFS= read -r fasta; do
  cat "${{fasta}}" >> "${{proteins_capture}}"
  cat "${{fasta}}" >> "${{capture_dir}}/proteins.fasta"
done < "${{input_capture}}"
python - \
  "${{input_capture}}" \
  "${{results_dir}}/Phylogenetic_Hierarchical_Orthogroups/N0.tsv" \
  "${{results_dir}}/Orthogroups" <<'PY'
import pathlib
import sys

input_files = pathlib.Path(sys.argv[1]).read_text(encoding="utf-8").splitlines()
outfile = pathlib.Path(sys.argv[2])
orthogroups_dir = pathlib.Path(sys.argv[3])
species = []
for path in input_files:
    name = pathlib.Path(path).name
    if "_" in name:
        species.append(name.split("_", 2)[0] + "_" + name.split("_", 2)[1])
    else:
        species.append(pathlib.Path(name).stem)
with outfile.open("w", encoding="utf-8", newline="") as handle:
    cols = ["HOG", "OG", "Gene Tree Parent Clade", *species]
    handle.write("\\t".join(cols) + "\\n")
    genes = [f"{{sp}}_gene1" for sp in species]
    handle.write("\\t".join(["N0.HOG0000001", "OG0000001", "n0", *genes]) + "\\n")
orthogroups_dir.mkdir(parents=True, exist_ok=True)
with (orthogroups_dir / "Orthogroups.tsv").open("w", encoding="utf-8", newline="") as handle:
    handle.write("\\t".join(["Orthogroup", *species]) + "\\n")
    handle.write("\\t".join(["OG0000001", *genes]) + "\\n")
with (orthogroups_dir / "Orthogroups.GeneCount.tsv").open("w", encoding="utf-8", newline="") as handle:
    handle.write("\\t".join(["Orthogroup", *species, "Total"]) + "\\n")
    handle.write("\\t".join(["OG0000001", *(["1"] * len(species)), str(len(species))]) + "\\n")
PY
if [[ "${{GG_TEST_ORTHOFINDER_MISSING_HOG:-0}}" == "1" ]]; then
  rm -- "${{results_dir}}/Phylogenetic_Hierarchical_Orthogroups/N0.tsv"
fi
printf '2026-01-01 00:00:00 : Started OrthoFinder version 2.5.5\n' > "${{results_dir}}/Log.txt"
if [[ "${{GG_TEST_ORTHOFINDER_INCOMPLETE_RUN:-}}" != "${{run_name}}" ]]; then
  printf '2026-01-01 00:00:01 : OrthoFinder run completed\n' >> "${{results_dir}}/Log.txt"
fi
""",
    )

    _write_executable(
        bin_dir / "nwkit",
        f"""#!/usr/bin/env python3
import csv
from functools import cmp_to_key
from pathlib import Path
import sys

if len(sys.argv) > 1 and (sys.argv[1] in ("convert", "validate", "mcmctree-run") or (sys.argv[1] == "label" and "s" in sys.argv)):
    from nwkit.cli import main
    status = main(sys.argv[1:])
    sys.exit(status if sys.argv[1] == "mcmctree-run" else 0)

capture_dir = {str(capture_dir)!r}


def parse_specs(value):
    return [part for part in value.split(",") if part]


def as_float(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def row_passes(row, spec):
    column, op, value = spec.split(":", 2)
    left = row.get(column, "")
    left_num = as_float(left)
    right_num = as_float(value)
    if op in {{"ge", "gt", "le", "lt"}}:
        if left_num is None or right_num is None:
            return False
        if op == "ge":
            return left_num >= right_num
        if op == "gt":
            return left_num > right_num
        if op == "le":
            return left_num <= right_num
        if op == "lt":
            return left_num < right_num
    if op == "eq":
        return left == value
    if op == "ne":
        return left != value
    return False


def compare_rows(rank_specs):
    parsed = [spec.split(":", 1) for spec in rank_specs]

    def compare(left, right):
        for column, direction in parsed:
            left_value = left.get(column, "")
            right_value = right.get(column, "")
            left_num = as_float(left_value)
            right_num = as_float(right_value)
            if left_num is not None and right_num is not None:
                if left_num == right_num:
                    continue
                result = -1 if left_num < right_num else 1
            else:
                if left_value == right_value:
                    continue
                result = -1 if left_value < right_value else 1
            return result if direction == "asc" else -result
        return -1 if left.get("leaf_name", "") < right.get("leaf_name", "") else 1

    return compare


def sample(args):
    Path(capture_dir, "nwkit_args.txt").write_text(" ".join(sys.argv[1:]) + "\\n", encoding="utf-8")
    trait = ""
    report = ""
    outfile = ""
    infile = ""
    n = 0
    filters = []
    ranks = []
    idx = 0
    while idx < len(args):
        arg = args[idx]
        if arg == "--trait":
            trait = args[idx + 1]
            idx += 2
        elif arg == "--report":
            report = args[idx + 1]
            idx += 2
        elif arg == "--outfile":
            outfile = args[idx + 1]
            idx += 2
        elif arg == "--n":
            n = int(args[idx + 1])
            idx += 2
        elif arg == "--filter":
            filters.append(args[idx + 1])
            idx += 2
        elif arg == "--rank":
            ranks.append(args[idx + 1])
            idx += 2
        elif arg == "--infile":
            infile = args[idx + 1]
            idx += 2
        elif arg in {{"--method", "--allow-fewer"}}:
            idx += 2
        else:
            idx += 1
    with open(trait, encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\\t"))
    if infile:
        from Bio import Phylo
        leaves = {{leaf.name for leaf in Phylo.read(infile, "newick").get_terminals()}}
        assert {{row["leaf_name"] for row in rows}} == leaves
        Path(capture_dir, "core_selection_tree.nwk").write_text(Path(infile).read_text())
    selected = [row for row in rows if all(row_passes(row, spec) for spec in filters)]
    if ranks:
        selected = sorted(selected, key=cmp_to_key(compare_rows(ranks)))
    selected = selected[:n]
    selected = [{{"sample_order": index, **row}} for index, row in enumerate(selected, start=1)]
    with open(report, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["sample_order", *rows[0].keys()], delimiter="\\t", lineterminator="\\n")
        writer.writeheader()
        writer.writerows(selected)
    leaves = ",".join(row["leaf_name"] + ":0.1" for row in selected)
    Path(outfile).write_text("(" + leaves + ");\\n", encoding="utf-8")


def passthrough_tree(args):
    infile = ""
    outfile = ""
    idx = 0
    while idx < len(args):
        arg = args[idx]
        if arg == "--infile":
            infile = args[idx + 1]
            idx += 2
        elif arg == "--outfile":
            outfile = args[idx + 1]
            idx += 2
        elif arg in {{"--name", "--target", "--force"}}:
            idx += 2
        else:
            idx += 1
    text = Path(infile).read_text(encoding="utf-8") if infile else sys.stdin.read()
    if outfile:
        Path(outfile).write_text(text, encoding="utf-8")
    else:
        sys.stdout.write(text)


def main():
    if len(sys.argv) < 2:
        raise SystemExit("nwkit stub requires a subcommand")
    if sys.argv[1] == "sample":
        sample(sys.argv[2:])
        return
    if sys.argv[1] in {{"drop", "label"}}:
        passthrough_tree(sys.argv[2:])
        return
    raise SystemExit("Unsupported nwkit subcommand: " + sys.argv[1])


if __name__ == "__main__":
    main()
""",
    )

    _write_executable(
        bin_dir / "Rscript",
        """#!/usr/bin/env python3
from pathlib import Path
import sys

if len(sys.argv) > 1 and Path(sys.argv[1]).name == "mcmctree_diagnostics.R":
    jobs, count, destination, *chains = sys.argv[2:]
    assert jobs == "--jobs" and count == "1" and len(chains) == 4
    for chain in chains:
        rows = Path(chain).read_text().splitlines()
        assert rows[0].split() == ["Gen", "t_n4", "t_n5"]
        assert [int(row.split()[0]) for row in rows[1:]] == list(range(1, 11))
    Path(destination).write_text("parameter\\trhat\\tess_bulk\\tess_tail\\n"
                                 "t_n4\\t1.1\\t10\\t10\\nt_n5\\t1.1\\t10\\t10\\n")
""",
    )

    _write_executable(
        bin_dir / "mcmctree",
        """#!/usr/bin/env bash
set -euo pipefail
outfile=$(sed -n 's/^[[:space:]]*outfile[[:space:]]*=[[:space:]]*//p' "$1" | head -n 1)
if [[ ! -s mcmc.txt ]]; then
  printf 'Gen\\tt_n4\\tt_n5\\n' > mcmc.txt
  for i in {1..10}; do printf '%s\\t0.1%s\\t0.2%s\\n' "$i" "$i" "$i" >> mcmc.txt; done
fi
cat > "${outfile:-mcmctree.out}" <<'EOF'
MCMCtree test output
Species tree for FigTree
(a:0.1,(b:0.2,c:0.3):0.4);
EOF
""",
    )

    _write_executable(
        bin_dir / "omamer",
        f"""#!/usr/bin/env bash
set -euo pipefail
capture_dir={shlex.quote(str(capture_dir))}
subcommand="${{1:-}}"
if [[ "${{subcommand}}" != "search" ]]; then
  echo "Unsupported omamer subcommand: ${{subcommand}}" >&2
  exit 1
fi
shift
db=""
query=""
outfile=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    --db)
      db="$2"
      shift 2
      ;;
    --query)
      query="$2"
      shift 2
      ;;
    --out)
      outfile="$2"
      shift 2
      ;;
    *)
      shift
      ;;
  esac
done
if [[ -z "${{db}}" || -z "${{query}}" || -z "${{outfile}}" ]]; then
  echo "omamer search stub requires --db, --query, and --out" >&2
  exit 1
fi
if [[ ! -s "${{db}}" ]]; then
  echo "OMAmer DB not found: ${{db}}" >&2
  exit 1
fi
mkdir -p "$(dirname "${{outfile}}")"
printf '%s\\n' "${{db}}" >> "${{capture_dir}}/omamer_db_paths.txt"
printf '%s\\n' "${{query}}" >> "${{capture_dir}}/omamer_queries.txt"
if [[ ${{GG_TEST_OMAMER_EXIT:-0}} != 0 ]]; then exit "${{GG_TEST_OMAMER_EXIT}}"; fi
printf '# query\\thog\\tscore\\n%s\\tHOG:0000001\\t100\\n' "$(basename "${{query}}")" > "${{outfile}}"
""",
    )

    _write_executable(
        bin_dir / "omark",
        """#!/usr/bin/env python3
import os
import pathlib
import sys


def main():
    args = sys.argv[1:]
    omamer_file = ""
    db = ""
    outdir = ""
    idx = 0
    while idx < len(args):
        arg = args[idx]
        if arg == "-f":
            omamer_file = args[idx + 1]
            idx += 2
        elif arg == "-d":
            db = args[idx + 1]
            idx += 2
        elif arg == "-o":
            outdir = args[idx + 1]
            idx += 2
        else:
            idx += 1
    if not omamer_file or not db or not outdir:
        raise SystemExit("omark stub requires -f, -d, and -o")
    if not pathlib.Path(db).exists():
        raise SystemExit(f"OMArk DB not found: {db}")

    outdir_path = pathlib.Path(outdir)
    outdir_path.mkdir(parents=True, exist_ok=True)
    if os.environ.get("GG_TEST_OMARK_EXIT", "0") != "0":
        raise SystemExit(int(os.environ["GG_TEST_OMARK_EXIT"]))
    base = pathlib.Path(omamer_file).stem
    (outdir_path / f"{base}.sum").write_text(
        "#The selected clade was Viridiplantae\\n"
        "#Number of conserved HOGs is: 100\\n"
        "#Results on conserved HOGs is:\\n"
        "#S:Single:S, D:Duplicated[U:Unexpected,E:Expected],M:Missing\\n"
        "S:95,D:3[U:1,E:2],M:2\\n"
        "S:95.00%,D:3.00%[U:1.00%,E:2.00%],M:2.00%\\n"
        "#On the whole proteome, there are 1000 proteins\\n"
        "#Of which:\\n"
        "#A:Consistent (taxonomically)[P:Partial hits,F:Fragmented], I: Inconsistent (taxonomically)[P:Partial hits,F:Fragmented], C: Likely Contamination[P:Partial hits,F:Fragmented], U: Unknown \\n"
        "A:900[P:10,F:5],I:50[P:3,F:2],C:20[P:1,F:1],U:30\\n"
        "A:90.00%[P:1.00%,F:0.50%],I:5.00%[P:0.30%,F:0.20%],C:2.00%[P:0.10%,F:0.10%],U:3.00%\\n"
        "#From HOG placement, the detected species are:\\n"
        "#Clade\\tNCBI taxid\\tNumber of associated proteins\\tPercentage of proteome's total\\n"
        "Arabidopsis thaliana\\t3702\\t800\\t80.0%\\n",
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()
""",
    )

    return bin_dir


@pytest.mark.parametrize("family", ["single_copy", "busco"])
@pytest.mark.parametrize("kind,mode", [("dna", "cds"), ("pep", "protein"), ("pep", "cds")])
def test_iqtree_worker_uses_verified_alignment_or_required_translation(tmp_path, family, kind, mode):
    core = CORE_PATH.read_text()
    single = family == "single_copy"
    worker = ("run" if single else "busco") + "_iqtree_" + kind
    start = core.index(f"  {worker}() {{")
    body = core[core.index("remove_iqtree_scratch() {"):core.index("optimize_astral_tree_branch_lengths() {")]
    body += core[start:core.index("\n  }", start) + 4]
    inputs, attempt, out = (tmp_path / name for name in ("input alignments", "attempt", "out"))
    for directory in (inputs, attempt, out):
        directory.mkdir()
    name = "gene" if single else "gene.busco"
    source = inputs / (name + (".pep" if mode == "protein" else "") + ".trimal.fa.gz")
    translated = kind == "pep" and mode == "cds"
    sequence = "MQ" if mode == "protein" else "ATGTAA"
    payload = "".join(f">{name}\n{sequence}\n" for name in "ABC").encode()
    data = gzip.compress(payload)
    bin_dir = _prepare_stub_binaries(tmp_path)
    env = dict(os.environ, PATH=f"{bin_dir}:{os.environ['PATH']}", input_sequence_mode=mode,
               tree_attempt=str(attempt), dir_single_copy_trimal=inputs.name, dir_busco_trimal=inputs.name)
    script = r'''set -euo pipefail
source "$1/gg_util/07_execution_runtime.sh"
genetic_code=6
protein_model=LG
nucleotide_model=GTR
iqtree_parallel_mem_args=(-mem 1G)
iqtree() {
  printf '%s\n' "$@" > args
  cp "$2" observed
  while [[ $1 != --prefix ]]; do shift; done
  echo '(A,B,C);' > "$2.treefile"
  echo log > "$2.log"
  return "$IQ_STATUS"
}
mv_out() { mv "$1" "$2"; }
species_tree_checkpoint_result() { cp "$1" "out/$2.nwk"; }
''' + body + f"\n{worker} " + ('"$2" "$3" "$4"' if single else '"$2" "$dir_busco_trimal" out')

    def run(content, key, checksum=None, status=0):
        source.write_bytes(content)
        result = subprocess.run([BASH_FOR_TESTS, "-c", script, "worker", str(WORKFLOW_DIR / "support"),
                                 source.name, checksum or hashlib.sha256(content).hexdigest(), key],
                                env=dict(env, IQ_STATUS=str(status)), cwd=tmp_path, capture_output=True, text=True, timeout=30)
        assert source.read_bytes() == content and list(inputs.iterdir()) == [source]
        return result

    snapshot = attempt / "key.fa.gz"
    stale = tmp_path / ("tmp.gene.pep.fasta" if single and kind == "pep" else "tmp.gene.input.fasta")
    stale.write_text("unrelated")
    if single:
        changed = run(data, "changed", checksum="wrong")
        assert changed.returncode != 0 and "Changed alignment" in changed.stderr
        assert not (tmp_path / "args").exists()
    empty = run(b"", "empty")
    assert empty.returncode != 0 and "Empty alignment" in empty.stderr
    assert not (attempt / "empty.skipped").exists()
    assert run(data[:-4], "truncated").returncode != 0
    assert not (tmp_path / "args").exists() and not list(out.iterdir())
    skipped = run(gzip.compress(payload.split(b">C")[0]), "short")
    assert skipped.returncode == 0 and "Skipped" in skipped.stdout
    assert not (attempt / "short.fa.gz").exists() and not (tmp_path / "args").exists()
    if single:
        assert (attempt / "short.skipped").is_file()
    assert run(data, "failed", status=17).returncode == 17
    assert not list(out.iterdir())
    if translated and not single:
        assert list(tmp_path.glob("tmp.gene.input.*")) == [stale]
    result = run(data, "key")
    assert result.returncode == 0, result.stdout + result.stderr
    args = (tmp_path / "args").read_text().splitlines()
    alignment = tmp_path / args[args.index("-s") + 1]
    assert args[args.index("--prefix") + 1] == "tmp.gene"
    assert args[args.index("--seed") + 1] == "12345"
    assert args[args.index("-m") + 1] == ("LG" if kind == "pep" else "GTR")
    observed = (tmp_path / "observed").read_bytes()
    if translated:
        assert observed == payload.replace(b"ATGTAA", b"MQ")
        assert not alignment.exists()
    else:
        assert alignment == (snapshot if single else source)
        assert observed == data
    assert stale.read_text() == "unrelated"
    assert not snapshot.exists() and not (tmp_path / "tmp.gene.log").exists()
    assert (out / ("key.nwk" if single else "gene.busco.nwk")).read_text() == "(A,B,C);\n"


@pytest.mark.parametrize("kind,label", [("dna", "DNA"), ("pep", "protein")])
def test_busco_iqtree_retry_cannot_adopt_partial_trees(tmp_path, kind, label):
    core = CORE_PATH.read_text()
    start = core.index(f'task="IQ-TREE for duplicate-containing BUSCO {label} trees"')
    stage = core[start:core.index('task="', start + 1)]
    inputs = tmp_path / "trimmed"
    inputs.mkdir()
    suffix = ".busco.pep.trimal.fa.gz" if kind == "pep" else ".busco.trimal.fa.gz"
    good, broken = (inputs / (name + suffix) for name in ("a", "b"))
    data = gzip.compress(b">A\nACT\n>B\nAGT\n>C\nATT\n")
    good.write_bytes(data)
    broken.write_bytes(b"")
    output = tmp_path / f"busco_iqtree_{kind}"
    manifest = tmp_path / f"busco.iqtree_{kind}.json"
    calls = tmp_path / "calls"
    bin_dir = _prepare_stub_binaries(tmp_path)
    script = r'''set -euo pipefail
gg_support_dir=$1
source "$gg_support_dir/gg_util.sh"
dir_tmp=$PWD
gg_workspace_dir=$PWD
gg_workspace_output_dir=$PWD
genome_evolution_provenance_dir=$PWD
artifact_legacy_policy=adopt
dir_busco_trimal=$PWD/trimmed
dir_busco_iqtree_dna=$PWD/busco_iqtree_dna
dir_busco_iqtree_pep=$PWD/busco_iqtree_pep
run_busco_dupaware_iqtree_dna=1 run_busco_dupaware_iqtree_pep=1
genome_busco_trimal_glob='*.busco.pep.trimal.fa.gz'
GG_GENOME_PARALLEL_JOBS=2
protein_model=LG nucleotide_model=GTR genetic_code=1
iqtree_parallel_mem_args=(-mem 1G)
gg_step_start() { :; }
gg_step_skip() { echo skipped; }
genome_evolution_storage_require_native_paths() { :; }
if ! type mapfile >/dev/null 2>&1; then
  # macOS Bash 3 has no mapfile and cannot expand the wait helper's empty array under -u.
  mapfile() { local line; while IFS= read -r line; do input_alignment_files+=("$line"); done; }
  wait_for_background_jobs() {
    local pid status=0
    for pid in "${GG_BACKGROUND_PIDS[@]}"; do wait "$pid" || status=1; done
    return "$status"
  }
fi
iqtree() {
  echo "$2" >> calls
  while [[ $1 != --prefix ]]; do shift; done
  echo '(A,B,C);' > "$2.treefile"
}
'''
    script += core[core.index("remove_iqtree_scratch() {"):core.index("optimize_astral_tree_branch_lengths() {")]
    env = dict(os.environ, PATH=f"{bin_dir}:{os.environ['PATH']}", input_sequence_mode="protein" if kind == "pep" else "cds")

    def run():
        return subprocess.run([BASH_FOR_TESTS, "-c", script + stage, "busco", str(WORKFLOW_DIR / "support")],
                              cwd=tmp_path, env=env, capture_output=True, text=True, timeout=30)

    for attempt in (1, 2):
        result = run()
        assert result.returncode != 0 and f"Empty alignment: {broken.name}" in result.stderr, result.stdout + result.stderr
        assert calls.read_text().splitlines() == [str(good)] * attempt
        assert not output.exists() and not manifest.exists()
        assert good.read_bytes() == data and broken.read_bytes() == b""
    broken.write_bytes(data)
    result = run()
    assert result.returncode == 0, result.stdout + result.stderr
    assert sorted(path.name for path in output.iterdir()) == ["a.busco.nwk", "b.busco.nwk"]
    assert all(path.read_text() == "(A,B,C);\n" for path in output.iterdir())
    assert json.loads(manifest.read_text())["step"] == f"genome_evolution_busco_iqtree_{kind}"
    cached = run()
    assert cached.returncode == 0 and "skipped" in cached.stdout, cached.stdout + cached.stderr
    assert sorted(calls.read_text().splitlines()) == [str(good)] * 3 + [str(broken)]
    assert good.read_bytes() == broken.read_bytes() == data
    assert sorted(inputs.iterdir()) == [good, broken]


def _load_entrypoint_defaults() -> dict[str, str]:
    text = ENTRYPOINT_PATH.read_text(encoding="utf-8")
    in_block = False
    defaults: dict[str, str] = {}
    for raw_line in text.splitlines():
        line = raw_line.strip()
        if line.startswith("### Start: Modify this block"):
            in_block = True
            continue
        if line.startswith("### End: Modify this block"):
            break
        if not in_block or not line or line.startswith("#"):
            continue
        match = re.match(r"^([A-Za-z_][A-Za-z0-9_]*)=(.*?)(?:\s+#.*)?$", line)
        if not match:
            continue
        key = match.group(1)
        value = match.group(2).strip()
        if len(value) >= 2 and value[0] == value[-1] and value[0] in {"'", '"'}:
            value = value[1:-1]
        common = re.fullmatch(r"\$\{(GG_COMMON_[A-Z0-9_]+):-([^}]*)\}", value)
        if common:
            value = os.environ.get(common.group(1), common.group(2))
        defaults[key] = value
    return defaults


def _run_core(
    tmp_path: Path,
    extra_env: Optional[dict[str, str]] = None,
    *,
    missing_flags: tuple[str, ...] = (),
) -> subprocess.CompletedProcess[str]:
    workspace = tmp_path / "workspace"
    workspace.mkdir(parents=True, exist_ok=True)
    bin_dir = _prepare_stub_binaries(tmp_path)
    env = {
        key: value for key, value in os.environ.items() if not key.startswith("CONDA") and not key.startswith("_CE_")
    }
    env["PATH"] = f"{bin_dir}{os.pathsep}{env['PATH']}"
    env["gg_workspace_dir"] = str(workspace)
    env["GG_TASK_CPUS"] = "1"
    env["GG_MEM_PER_CPU_GB"] = "1"
    env["GG_MEM_TOTAL_GB"] = "1"
    env["GG_JOB_ID"] = "1"
    env["GG_ARRAY_TASK_ID"] = "1"
    # Direct-core tests do not run the external-scratch supervisor. Dedicated
    # task_tmp integration tests override this to exercise supervised scratch.
    env.setdefault("GG_COMMON_TMP_ROOT", "workspace")
    env.update(_load_entrypoint_defaults())
    env.update(
        {
            "input_sequence_mode": "protein",
            "species_tree_output_storage": "zip",
            "species_tree_zip_compression": "adaptive",
            "species_tree_zip_compression_level": "6",
            "run_species_busco": "0",
            "run_build_species_busco_summary": "0",
            "run_species_omark": "0",
            "run_build_species_omark_summary": "0",
            "run_extract_species_tree_fasta": "0",
            "run_individual_mafft": "0",
            "run_individual_trimal": "0",
            "run_concat_alignment": "0",
            "run_concat_iqtree_protein": "0",
            "run_concat_iqtree_dna": "0",
            "run_individual_iqtree_pep": "0",
            "run_astral_pep": "0",
            "run_individual_iqtree_dna": "0",
            "run_astral_dna": "0",
            "run_plot_species_trees": "0",
            "run_species_taxonomy": "0",
            "run_constrained_tree": "0",
            "run_plot_constrained_tree": "0",
            "run_mcmctree1": "0",
            "run_mcmctree2": "0",
            "run_convert_tree_format": "0",
            "run_plot_mcmctreer": "0",
            "run_orthofinder": "1",
            "run_og_selection": "0",
            "run_orthogroup_method_comparison": "0",
            "run_single_copy_ortholog_decay_plot": "0",
            "run_busco_dupaware_extract_fasta": "0",
            "run_busco_dupaware_mafft": "0",
            "run_busco_dupaware_trimal": "0",
            "run_busco_dupaware_iqtree_dna": "0",
            "run_busco_dupaware_iqtree_pep": "0",
            "run_busco_dupaware_reconciliation_root_dna": "0",
            "run_busco_dupaware_reconciliation_root_pep": "0",
            "run_busco_dupaware_root_dna": "0",
            "run_busco_dupaware_root_pep": "0",
            "run_busco_dupaware_grampa_dna": "0",
            "run_busco_dupaware_grampa_pep": "0",
            "run_orthogroup_grampa": "0",
            "run_cafe": "0",
            "run_go_enrichment": "0",
            "change_direction_go": "increase",
            "target_branch_go": "",
        }
    )
    for flag in missing_flags:
        env.pop(flag, None)
    if extra_env:
        env.update(extra_env)

    command = (
        "set -euo pipefail; "
        "mapfile() { "
        "  if [[ ${1:-} == '-t' ]]; then shift; fi; "
        "  local target_array=${1:?}; "
        "  local line=''; "
        '  eval "${target_array}=()"; '
        "  while IFS= read -r line; do "
        '    eval "${target_array}+=(\\"\\${line}\\")"; '
        "  done; "
        "}; "
        "enable -n ulimit; "
        f"source {shlex.quote(str(CORE_PATH))}"
    )
    return subprocess.run(
        [BASH_FOR_TESTS, "-c", command],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )


def _prepare_orthofinder_cleanup_inputs(tmp_path: Path) -> Path:
    workspace = tmp_path / "workspace"
    proteins = workspace / "input/species_protein"
    proteins.mkdir(parents=True)
    for species in ("Arabidopsis_thaliana", "Oryza_sativa"):
        (proteins / f"{species}_pep.fa").write_text(f">{species}_gene1\nMPEP\n")
    return workspace


def test_species_tree_mode_preserves_orthogroups_and_skips_later_requested_stages(tmp_path):
    workspace = tmp_path / "workspace"
    proteins = workspace / "input/species_protein"
    proteins.mkdir(parents=True)
    (proteins / "Arabidopsis_thaliana_pep.fa").write_text(
        ">Arabidopsis_thaliana_g1\nMPEPTIDE\n", encoding="utf-8")
    saved = {}
    for directory in ("orthofinder", "genome_evolution"):
        path = workspace / "output" / directory
        path.mkdir(parents=True)
        for name, content in (("user-output", b"preserve this"),
                              (".shared_protein_input_signature", b"legacy source stamp")):
            target = path / name
            target.write_bytes(content)
            saved[target] = content, target.stat().st_mtime_ns
    result = _run_core(tmp_path, {
        "genome_evolution_mode": "species_tree", "artifact_stale_policy": "rebuild",
        "undated_species_tree": "astral_pep", "species_tree_rooting": "outgroup,Arabidopsis_thaliana",
        "run_orthofinder": "1", "run_og_selection": "1", "run_pairwise_synteny": "1",
    })
    assert result.returncode == 0, result.stdout + result.stderr
    assert "Species-tree stages finished" in result.stdout
    assert not (tmp_path / "capture/orthofinder_args.txt").exists()
    assert {path: (path.read_bytes(), path.stat().st_mtime_ns) for path in saved} == saved
    for directory in ("orthofinder", "genome_evolution"):
        assert set((workspace / "output" / directory).iterdir()) == {
            path for path in saved if path.parent.name == directory}


def _prepare_audited_orthogroup_tree(tmp_path):
    workspace = _prepare_orthofinder_cleanup_inputs(tmp_path)
    # The fixture imports a summary tree and establishes its provenance through
    # the standard species-tree entry path. It does not invent partial cached
    # upstream producer directories with missing input/provenance contracts.
    summary = workspace / "output/species_tree/species_tree_summary"
    summary.mkdir(parents=True)
    (summary / "undated_species_tree.nwk").write_text(
        "(Arabidopsis_thaliana:0.1,Oryza_sativa:0.1);\n")
    config = {"genome_evolution_mode": "species_tree",
              "undated_species_tree": "astral_pep", "species_tree_output_storage": "files"}
    result = _run_core(tmp_path, config)
    assert result.returncode == 0, result.stdout + result.stderr
    return workspace, config


@pytest.mark.skipif(SYSTEM_BASH_MAJOR < 4, reason="requires bash 4+")
def test_orthogroups_mode_preserves_tree_contracts_and_later_outputs(tmp_path):
    workspace, config = _prepare_audited_orthogroup_tree(tmp_path)
    later = workspace / "output/genome_evolution/user-output"
    later.parent.mkdir(parents=True)
    later.write_bytes(b"preserve later scientific output")
    saved = {p: p.read_bytes() for directory in (workspace / "output/species_tree",
        workspace / "output/artifact_provenance/genome_evolution") for p in directory.rglob("*") if p.is_file()}
    result = _run_core(tmp_path, {**config, "genome_evolution_mode": "orthogroups",
        "artifact_stale_policy": "rebuild", "run_species_taxonomy": "1", "run_pairwise_synteny": "1",
        "run_cafe": "1", "run_astral_pep": "1", "run_orthofinder": "1", "run_og_selection": "0"})
    assert result.returncode == 0, result.stdout + result.stderr
    assert "Orthogroup inference and selection stages finished" in result.stdout
    assert (workspace / "output/orthofinder/hog2og/README.txt").is_file()
    assert (tmp_path / "capture/orthofinder_args.txt").is_file()
    assert later.read_bytes() == b"preserve later scientific output"
    assert all(path.read_bytes() == content for path, content in saved.items())


@pytest.mark.skipif(SYSTEM_BASH_MAJOR < 4, reason="requires bash 4+")
@pytest.mark.parametrize("mode", ["all", "orthogroups"])
@pytest.mark.parametrize("input_mode,provided_proteins", [
    ("cds", False), ("cds", True), ("protein", False), ("protein", True),
])
def test_orthogroup_producer_preserves_cds_translation_prerequisite(
    tmp_path, mode, input_mode, provided_proteins,
):
    workspace = tmp_path / "workspace"
    cds = workspace / "input/species_cds"
    cds.mkdir(parents=True)
    for species in ("Arabidopsis_thaliana", "Oryza_sativa"):
        (cds / f"{species}_cds.fa").write_text(f">{species}_gene1\nATGAAA\n")
        if provided_proteins:
            proteins = workspace / "input/species_protein"
            proteins.mkdir(exist_ok=True)
            (proteins / f"{species}_pep.fa").write_text(f">{species}_gene1\nMPEP\n")
    summary = workspace / "output/species_tree/species_tree_summary"
    summary.mkdir(parents=True)
    (summary / "undated_species_tree.nwk").write_text(
        "(Arabidopsis_thaliana:0.1,Oryza_sativa:0.1);\n")
    config = {"input_sequence_mode": input_mode, "undated_species_tree": "astral_pep",
              "species_tree_output_storage": "files", "run_cds_translation": "1"}
    baseline = _run_core(tmp_path, {**config, "genome_evolution_mode": "species_tree"})
    assert baseline.returncode == 0, baseline.stdout + baseline.stderr
    saved = {p: p.read_bytes() for directory in (workspace / "output/species_tree",
        workspace / "output/artifact_provenance/genome_evolution")
        for p in directory.rglob("*") if p.is_file()}
    later = workspace / "output/genome_evolution/user-output"
    later.parent.mkdir(parents=True)
    later.write_bytes(b"retain scientific output")
    settings = {**config, "genome_evolution_mode": mode, "artifact_stale_policy": "rebuild"}
    if mode == "orthogroups":
        settings.update(run_species_taxonomy="1", run_pairwise_synteny="1",
                        run_astral_pep="1", run_cafe="1")
    result = _run_core(tmp_path, settings)
    assert result.returncode == 0, result.stdout + result.stderr
    assert (tmp_path / "capture/orthofinder_args.txt").is_file()
    assert (workspace / "output/orthofinder/hog2og/README.txt").is_file()
    assert later.read_bytes() == b"retain scientific output"
    assert all(path.read_bytes() == content for path, content in saved.items())
    proteins = (tmp_path / "capture/proteins.fasta").read_text()
    assert ("MPEP" if input_mode == "protein" and provided_proteins else "MK") in proteins
    if mode == "orthogroups":
        assert "Orthogroup inference and selection stages finished" in result.stdout
        assert "run_species_taxonomy=0" in result.stdout
        assert "run_pairwise_synteny=0" in result.stdout
        assert "run_cafe=0" in result.stdout
        assert "run_cds_translation=1" in result.stdout


@pytest.mark.skipif(SYSTEM_BASH_MAJOR < 4, reason="requires bash 4+")
@pytest.mark.parametrize("mode", ["all", "orthogroups"])
def test_orthogroup_producer_does_not_override_explicit_translation_disable(tmp_path, mode):
    workspace = tmp_path / "workspace"
    cds = workspace / "input/species_cds"
    cds.mkdir(parents=True)
    (cds / "Arabidopsis_thaliana_cds.fa").write_text(
        ">Arabidopsis_thaliana_gene1\nATGAAA\n")
    summary = workspace / "output/species_tree/species_tree_summary"
    summary.mkdir(parents=True)
    (summary / "undated_species_tree.nwk").write_text("(Arabidopsis_thaliana:0.1);\n")
    config = {"input_sequence_mode": "cds", "undated_species_tree": "astral_pep",
              "species_tree_output_storage": "files"}
    baseline = _run_core(tmp_path, {**config, "genome_evolution_mode": "species_tree"})
    assert baseline.returncode == 0, baseline.stdout + baseline.stderr
    result = _run_core(tmp_path, {**config, "genome_evolution_mode": mode,
        "artifact_stale_policy": "rebuild", "run_cds_translation": "0"})
    assert result.returncode != 0
    assert "run_cds_translation must be 1" in result.stdout
    assert not (tmp_path / "capture/orthofinder_args.txt").exists()


@pytest.mark.skipif(SYSTEM_BASH_MAJOR < 4, reason="requires bash 4+")
@pytest.mark.parametrize("failure", ["missing_tree", "changed_tree", "changed_input", "missing_manifest", "reuse"])
def test_orthogroups_mode_refuses_missing_or_stale_frozen_inputs_before_inference(tmp_path, failure):
    workspace, config = _prepare_audited_orthogroup_tree(tmp_path)
    tree = workspace / "output/species_tree/species_tree_summary/undated_species_tree.nwk"
    if failure == "missing_tree":
        tree.unlink()
    elif failure == "changed_tree":
        tree.write_text("(Arabidopsis_thaliana:2,Oryza_sativa:2);\n")
    elif failure == "changed_input":
        protein = workspace / "input/species_protein/Arabidopsis_thaliana_pep.fa"
        protein.write_text(protein.read_text() + ">Arabidopsis_thaliana_gene2\nMPEP\n")
    elif failure == "missing_manifest":
        (workspace / "output/artifact_provenance/genome_evolution/species_tree.undated_summary.json").unlink()
    before = tree.read_bytes() if tree.exists() else None
    result = _run_core(tmp_path, {**config, "genome_evolution_mode": "orthogroups",
        "artifact_stale_policy": "reuse" if failure == "reuse" else "rebuild", "run_astral_pep": "1"})
    assert result.returncode != 0
    assert not (tmp_path / "capture/orthofinder_args.txt").exists()
    assert (tree.read_bytes() if tree.exists() else None) == before


@pytest.mark.skipif(SYSTEM_BASH_MAJOR < 4, reason="requires bash 4+")
def test_complete_native_executable_override_is_used_for_version_and_inference(tmp_path):
    _prepare_orthofinder_cleanup_inputs(tmp_path)
    custom = tmp_path / "complete native launcher"
    capture = tmp_path / "native_override_calls.txt"
    _write_executable(custom, f'#!/bin/bash\nprintf "%s\\n" "$*" >> {shlex.quote(str(capture))}\n'
        f'exec {shlex.quote(str(tmp_path / "bin/orthofinder"))} "$@"\n')
    result = _run_core(tmp_path, {"orthofinder_binary": str(custom)})
    assert result.returncode == 0, result.stdout + result.stderr
    calls = capture.read_text().splitlines()
    assert "-v" in calls
    assert any("-f" in shlex.split(call) for call in calls)
    assert (tmp_path / "workspace/output/orthofinder/hog2og/README.txt").is_file()


@pytest.mark.skipif(SYSTEM_BASH_MAJOR < 4, reason="requires bash 4+")
@pytest.mark.parametrize("change", ["executable", "source_manifest"])
def test_native_runtime_identity_invalidates_inference_without_changing_frozen_tree(tmp_path, change):
    workspace, config = _prepare_audited_orthogroup_tree(tmp_path)
    custom = tmp_path / "complete native launcher"
    _write_executable(custom, f'#!/bin/bash\nexec {shlex.quote(str(tmp_path / "bin/orthofinder"))} "$@"\n')
    manifest = tmp_path / "native source inventory.json"
    manifest.write_text('{"source_commit": "first"}\n')
    env = {**config, "genome_evolution_mode": "orthogroups", "run_og_selection": "0",
           "orthofinder_binary": str(custom), "orthofinder_source_manifest": str(manifest)}
    first = _run_core(tmp_path, {**env, "artifact_stale_policy": "rebuild"})
    assert first.returncode == 0, first.stdout + first.stderr
    tree = workspace / "output/species_tree/species_tree_summary/undated_species_tree.nwk"
    before = tree.read_bytes()
    provenance = workspace / "output/artifact_provenance/genome_evolution/orthofinder.json"
    record = json.loads(provenance.read_text())
    assert record["parameters"]["orthofinder_binary"] == str(custom)
    assert {entry["label"] for entry in record["inputs"]} >= {
        "orthofinder_executable", "orthofinder_source_manifest"}
    capture = tmp_path / "capture/orthofinder_args.txt"
    capture.unlink()
    if change == "executable":
        custom.write_text(custom.read_text() + "# new complete native launcher\n")
    else:
        manifest.write_text('{"source_commit": "second"}\n')
    stopped = _run_core(tmp_path, {**env, "artifact_stale_policy": "stop"})
    assert stopped.returncode != 0
    assert not capture.exists()
    assert tree.read_bytes() == before
    rebuilt = _run_core(tmp_path, {**env, "artifact_stale_policy": "rebuild"})
    assert rebuilt.returncode == 0, rebuilt.stdout + rebuilt.stderr
    assert capture.exists()
    assert tree.read_bytes() == before


@pytest.mark.skipif(SYSTEM_BASH_MAJOR < 4, reason="requires bash 4+")
def test_missing_native_source_inventory_stops_before_inference(tmp_path):
    _prepare_orthofinder_cleanup_inputs(tmp_path)
    result = _run_core(tmp_path, {"orthofinder_source_manifest": str(tmp_path / "missing.json")})
    assert result.returncode != 0
    assert "Missing OrthoFinder source manifest" in result.stderr
    assert not (tmp_path / "capture/orthofinder_args.txt").exists()


@pytest.mark.skipif(SYSTEM_BASH_MAJOR < 4, reason="requires bash 4+")
@pytest.mark.parametrize("core_limit", [1, 50])
def test_orthofinder_completion_removes_working_data_and_reuses_retained_results(tmp_path: Path, core_limit):
    workspace = _prepare_orthofinder_cleanup_inputs(tmp_path)
    foreign = workspace / "output/other_stage/WorkingDirectory/keep.fa"
    foreign.parent.mkdir(parents=True)
    foreign.write_bytes(b"keep unrelated data\n")
    env = {"max_orthofinder_core_species": str(core_limit)}

    first = _run_core(tmp_path, env)

    assert first.returncode == 0, first.stdout + first.stderr
    genome_fence = inspect_lock(workspace / "output/.gg_genome_evolution_directory_storage.lock")
    assert not genome_fence["gate_exists"] and not genome_fence["shared"]
    public = workspace / "output/orthofinder"
    result_dirs = [public, public / "core"] if core_limit == 1 else [public]
    for directory in result_dirs:
        assert not (directory / "WorkingDirectory").exists()
        assert (directory / "Orthogroups/Orthogroups.tsv").is_file()
        assert not (directory / "Orthogroup_Sequences").exists()
        assert not (directory / "MultipleSequenceAlignments").exists()
        with zipfile.ZipFile(directory / "Orthogroup_Sequences.zip") as archive:
            assert archive.read("Orthogroup_Sequences/OG0000001.fa") == b">gene1\nMPEP\n"
        with zipfile.ZipFile(directory / "MultipleSequenceAlignments.zip") as archive:
            assert archive.read("MultipleSequenceAlignments/OG0000001.fa") == b">gene1\nM-PEP\n"
        from workflow.support.orthofinder_output_store import open_binary
        relative = directory.relative_to(public) / "Resolved_Gene_Trees/OG0000001_tree.txt"
        with open_binary(public, relative.as_posix()) as handle:
            assert handle.read() == b"(gene1:1,gene2:1);\n"
        assert (directory / "Species_Tree/SpeciesTree_rooted.txt").read_bytes() == b"(species1:1,species2:1);\n"
    assert (public / "hog2og/README.txt").is_file()
    if core_limit == 1:
        assert (tmp_path / "capture/assign_core_working_directory.txt").read_text() == "checked\n"
    calls = (tmp_path / "capture/orthofinder_args.txt").read_bytes()
    # Simulate a process stopping after completion was recorded, leaving
    # internal files behind. The next audited reuse must finish cleanup.
    for directory in result_dirs:
        working = directory / "WorkingDirectory"
        working.mkdir()
        (working / "leftover.txt").write_bytes(b"leftover internal data\n")
    second = _run_core(tmp_path, env)

    assert second.returncode == 0, second.stdout + second.stderr
    assert (tmp_path / "capture/orthofinder_args.txt").read_bytes() == calls
    assert foreign.read_bytes() == b"keep unrelated data\n"
    assert sorted(workspace.rglob("WorkingDirectory")) == [foreign.parent]
    fence = inspect_lock(workspace / "output/.gg_orthofinder_storage.lock")
    assert not fence["gate_exists"] and not fence["shared"]
    genome_fence = inspect_lock(workspace / "output/.gg_genome_evolution_directory_storage.lock")
    assert not genome_fence["gate_exists"] and not genome_fence["shared"]


@pytest.mark.skipif(SYSTEM_BASH_MAJOR < 4, reason="requires bash 4+")
@pytest.mark.parametrize(
    ("core_limit", "fail_run", "missing_hog", "working_count"),
    [(50, "main", "0", 1), (1, "core", "0", 1), (1, "all", "0", 2),
     (50, "", "1", 1), (1, "", "1", 2)],
)
def test_orthofinder_failure_retains_working_data(tmp_path: Path, core_limit, fail_run, missing_hog, working_count):
    workspace = _prepare_orthofinder_cleanup_inputs(tmp_path)
    failed = _run_core(tmp_path, {
        "max_orthofinder_core_species": str(core_limit),
        "GG_TEST_ORTHOFINDER_FAIL_RUN": fail_run,
        "GG_TEST_ORTHOFINDER_MISSING_HOG": missing_hog,
    })

    assert failed.returncode != 0
    assert "Removing OrthoFinder WorkingDirectory" not in failed.stdout
    fence = inspect_lock(workspace / "output/.gg_orthofinder_storage.lock")
    assert not fence["gate_exists"] and not fence["shared"]
    assert not (workspace / "output/orthofinder/hog2og/README.txt").exists()
    assert not (workspace / "output/orthofinder/Orthogroups/Orthogroups.tsv").exists()
    working_dirs = list(workspace.rglob("WorkingDirectory"))
    assert len(working_dirs) == working_count
    for directory in working_dirs:
        assert (directory / "Sequences_ids/OG0000001.fa").read_bytes() == b">0_0\nMPEP\n"
        assert (directory / "Alignments_ids/OG0000001.fa").is_file()
        assert (directory / "Trees_ids/OG0000001.txt").is_file()


@pytest.mark.skipif(SYSTEM_BASH_MAJOR < 4, reason="requires bash 4+")
@pytest.mark.parametrize("core_limit,incomplete_run,working_count", [(50, "main", 1), (1, "core", 1), (1, "all", 2)])
def test_orthofinder_zero_exit_without_native_completion_is_not_published(tmp_path, core_limit, incomplete_run, working_count):
    workspace = _prepare_orthofinder_cleanup_inputs(tmp_path)
    failed = _run_core(tmp_path, {
        "max_orthofinder_core_species": str(core_limit),
        "GG_TEST_ORTHOFINDER_INCOMPLETE_RUN": incomplete_run,
    })

    assert failed.returncode != 0
    assert "OrthoFinder did not record native run completion" in failed.stderr
    assert "OrthoFinder finished successfully" not in failed.stdout
    assert not (workspace / "output/orthofinder/hog2og/README.txt").exists()
    assert not (workspace / "output/artifact_provenance/genome_evolution/orthofinder.json").exists()
    assert len(list(workspace.rglob("WorkingDirectory"))) == working_count
    if incomplete_run == "core":
        assert "--assign" not in (tmp_path / "capture/orthofinder_args.txt").read_text()


@pytest.mark.parametrize("record_exit", [0, 6])
def test_orthofinder_cleanup_waits_for_completion_record(tmp_path: Path, record_exit):
    public = tmp_path / "orthofinder"
    working_dirs = [public / "WorkingDirectory", public / "core/WorkingDirectory"]
    for directory in working_dirs:
        directory.mkdir(parents=True)
        (directory / "keep.txt").write_bytes(b"working data\n")
    text = CORE_PATH.read_text()
    function_start = text.index("orthofinder_output_directory_cleanup() {")
    function_end = text.index("\n}\n", function_start) + 3
    completion_start = text.index('  gg_artifact_record "${orthofinder_provenance_args[@]}"')
    completion_end = text.index("\nelse\n", completion_start)
    command = (
        "set -u; "
        f"{text[function_start:function_end]}\n"
        "remove_empty_subdirs() { :; }\n"
        f"gg_artifact_record() {{ return {record_exit}; }}\n"
        f"dir_orthofinder={shlex.quote(str(public))}; GG_TASK_CPUS=1; orthofinder_provenance_args=();\n"
        f"{text[completion_start:completion_end]}"
    )
    completed = subprocess.run([BASH_FOR_TESTS, "-c", command], capture_output=True, text=True)

    assert completed.returncode == record_exit, completed.stdout + completed.stderr
    for directory in working_dirs:
        if record_exit:
            assert (directory / "keep.txt").read_bytes() == b"working data\n"
        else:
            assert not directory.exists()


@pytest.mark.parametrize("log_text", [None, "", "Started OrthoFinder version 3.1.5\n", "OrthoFinder run completed incorrectly\n", "OrthoFinder run completed\n", "2026-01-01 00:00:01 : OrthoFinder run completed\n"])
def test_orthofinder_native_completion_contract(tmp_path, log_text):
    result_dir = tmp_path / "results"
    result_dir.mkdir()
    log = result_dir / "Log.txt"
    if log_text is not None:
        log.write_text(log_text)
    text = CORE_PATH.read_text()
    start = text.index("validate_orthofinder_run_completion() {")
    end = text.index("orthofinder_supports_root_hog_equivalent() {", start)
    command = text[start:end] + f"\nvalidate_orthofinder_run_completion {shlex.quote(str(result_dir))}"
    result = subprocess.run([BASH_FOR_TESTS, "-c", command], capture_output=True, text=True)
    complete = log_text in ("OrthoFinder run completed\n", "2026-01-01 00:00:01 : OrthoFinder run completed\n")
    assert (result.returncode == 0) is complete
    if log_text is not None:
        assert log.read_text() == log_text


@pytest.mark.parametrize("link_level", ["result_directory", "working_directory"])
def test_orthofinder_cleanup_rejects_symlinked_working_directory(tmp_path: Path, link_level):
    foreign = tmp_path / "foreign/WorkingDirectory"
    foreign.mkdir(parents=True)
    (foreign / "keep.txt").write_bytes(b"keep foreign data\n")
    public = tmp_path / "orthofinder"
    if link_level == "result_directory":
        public.symlink_to(foreign.parent, target_is_directory=True)
    else:
        public.mkdir()
        (public / "WorkingDirectory").symlink_to(foreign, target_is_directory=True)
    text = CORE_PATH.read_text()
    start = text.index("orthofinder_output_directory_cleanup() {")
    end = text.index("\n}\n", start) + 3
    command = f'{text[start:end]}\northofinder_output_directory_cleanup {shlex.quote(str(public))}'

    completed = subprocess.run([BASH_FOR_TESTS, "-c", command], capture_output=True, text=True)

    assert completed.returncode != 0
    assert "Refusing to remove a symlinked" in completed.stderr
    assert (public if link_level == "result_directory" else public / "WorkingDirectory").is_symlink()
    assert (foreign / "keep.txt").read_bytes() == b"keep foreign data\n"


@pytest.mark.skipif(
    SYSTEM_BASH_MAJOR < 4, reason="gg_genome_evolution_core.sh requires bash 4+ features such as local -n"
)
@pytest.mark.parametrize("protein_id", ["Tetrahymena_thermophila_gene1", "external_gene1"])
def test_genome_evolution_protein_mode_prefers_species_protein_inputs(tmp_path: Path, protein_id):
    workspace = tmp_path / "workspace"
    species_protein_dir = workspace / "input" / "species_protein"
    species_cds_dir = workspace / "input" / "species_cds"
    species_code_dir = workspace / "input" / "species_genetic_code"
    species_protein_dir.mkdir(parents=True)
    species_cds_dir.mkdir(parents=True)
    species_code_dir.mkdir(parents=True)

    (species_protein_dir / "Tetrahymena_thermophila_pep.fa").write_text(
        f">{protein_id}\nMPEP\n",
        encoding="utf-8",
    )
    (species_cds_dir / "Tetrahymena_thermophila_cds.fa").write_text(
        ">Tetrahymena_thermophila_gene1\nATGTAA\n",
        encoding="utf-8",
    )
    (species_code_dir / "species_genetic_code.tsv").write_text(
        "species\tgenetic_code\nTetrahymena_thermophila\t6\n",
        encoding="utf-8",
    )

    completed = _run_core(tmp_path)

    assert completed.returncode == 0, completed.stdout + completed.stderr
    assert "species_genetic_code.tsv is ignored because species_protein inputs are provided" in completed.stdout
    assert "Tetrahymena_thermophila.fa.gz" in completed.stdout
    proteins = (tmp_path / "capture" / "proteins.fasta").read_text(encoding="utf-8")
    assert f">{protein_id}\n" in proteins
    assert "MPEP" in proteins
    assert "MQ" not in proteins
    assert "M*" not in proteins


@pytest.mark.skipif(
    SYSTEM_BASH_MAJOR < 4, reason="gg_genome_evolution_core.sh requires bash 4+ features such as local -n"
)
def test_genome_evolution_protein_mode_translates_species_cds_with_species_specific_codes(tmp_path: Path):
    workspace = tmp_path / "workspace"
    species_cds_dir = workspace / "input" / "species_cds"
    species_code_dir = workspace / "input" / "species_genetic_code"
    species_cds_dir.mkdir(parents=True)
    species_code_dir.mkdir(parents=True)

    (species_cds_dir / "Tetrahymena_thermophila_cds.fa").write_text(
        ">Tetrahymena_thermophila_gene1\nATGTAA\n",
        encoding="utf-8",
    )
    (species_cds_dir / "Arabidopsis_thaliana_cds.fa").write_text(
        ">Arabidopsis_thaliana_gene1\nATGTAA\n",
        encoding="utf-8",
    )
    (species_code_dir / "species_genetic_code.tsv").write_text(
        "species\tgenetic_code\nTetrahymena_thermophila\t6\n",
        encoding="utf-8",
    )

    completed = _run_core(tmp_path)

    assert completed.returncode == 0, completed.stdout + completed.stderr
    assert "Tetrahymena_thermophila.fa.gz" in completed.stdout
    assert "Arabidopsis_thaliana.fa.gz" in completed.stdout
    proteins = (tmp_path / "capture" / "proteins.fasta").read_text(encoding="utf-8")
    assert ">Tetrahymena_thermophila_gene1" in proteins
    assert ">Arabidopsis_thaliana_gene1" in proteins
    assert "MQ" in proteins
    assert "M*" in proteins


@pytest.mark.skipif(
    SYSTEM_BASH_MAJOR < 4, reason="gg_genome_evolution_core.sh requires bash 4+ features such as local -n"
)
def test_genome_evolution_protein_mode_preserves_qualified_species_labels_in_genetic_code_lookup(tmp_path: Path):
    workspace = tmp_path / "workspace"
    species_cds_dir = workspace / "input" / "species_cds"
    species_code_dir = workspace / "input" / "species_genetic_code"
    species_cds_dir.mkdir(parents=True)
    species_code_dir.mkdir(parents=True)

    (species_cds_dir / "Tetrahymena_cf_thermophila_cds.fa").write_text(
        ">Tetrahymena_cf_thermophila_gene1\nATGTAA\n",
        encoding="utf-8",
    )
    (species_code_dir / "species_genetic_code.tsv").write_text(
        "species\tgenetic_code\nTetrahymena_cf_thermophila\t6\n",
        encoding="utf-8",
    )

    completed = _run_core(tmp_path)

    assert completed.returncode == 0, completed.stdout + completed.stderr
    assert "Tetrahymena_cf_thermophila.fa.gz" in completed.stdout
    proteins = (tmp_path / "capture" / "proteins.fasta").read_text(encoding="utf-8")
    assert ">Tetrahymena_cf_thermophila_gene1" in proteins
    assert "MQ" in proteins


@pytest.mark.skipif(
    SYSTEM_BASH_MAJOR < 4, reason="gg_genome_evolution_core.sh requires bash 4+ features such as local -n"
)
def test_genome_evolution_core_defaults_shared_protein_flags_for_legacy_launchers(tmp_path: Path):
    workspace = tmp_path / "workspace"
    species_cds_dir = workspace / "input" / "species_cds"
    species_cds_dir.mkdir(parents=True)

    (species_cds_dir / "Tetrahymena_thermophila_cds.fa").write_text(
        ">Tetrahymena_thermophila_gene1\nATGTAA\n",
        encoding="utf-8",
    )

    completed = _run_core(
        tmp_path,
        missing_flags=("run_cds_translation", "run_species_omark", "run_build_species_omark_summary"),
    )

    assert completed.returncode == 0, completed.stdout + completed.stderr
    assert "Tetrahymena_thermophila.fa.gz" in completed.stdout
    proteins = (tmp_path / "capture" / "proteins.fasta").read_text(encoding="utf-8")
    assert ">Tetrahymena_thermophila_gene1" in proteins
    assert "M*" in proteins
    assert "unbound variable" not in completed.stderr


def _prepare_busco_copy_inputs(tmp_path, mode, *, qualify_ids=True):
    workspace = tmp_path / "workspace"
    suffix = "cds" if mode == "cds" else "pep"
    source = workspace / f"input/species_{mode}"
    full = workspace / f"output/species_{mode}_busco_full"
    single, d1, d2 = ("ATGAAA", "ATGCCC", "ATGGGG") if mode == "cds" else ("MK", "MP", "MG")
    for directory in (source, full):
        directory.mkdir(parents=True)
    for species in ("Arabidopsis_thaliana", "Oryza_sativa"):
        prefix = species if qualify_ids else "external"
        (source / f"{species}_{suffix}.fa").write_text(
            f">{prefix}_single\n{single}\n>{prefix}_d1\n{d1}\n>{prefix}_d2\n{d2}\n")
        (full / f"{species}.busco.full.tsv").write_text(
            f"b1\tComplete\t{prefix}_single\t100\t2\t-\t-\n"
            f"b2\tDuplicated\t{prefix}_d1\t110\t2\t-\t-\n"
            f"b2\tDuplicated\t{prefix}_d2\t100\t2\t-\t-\n")
    return workspace, full, (single, d1, d2)


@pytest.mark.skipif(SYSTEM_BASH_MAJOR < 4, reason="requires bash 4+")
@pytest.mark.parametrize("mode,storage", [("cds", "files"), ("protein", "zip")])
def test_busco_copy_policy_changes_rebuild_extraction_and_refresh_persistent_audit(tmp_path, mode, storage):
    workspace, full, (_, d1, d2) = _prepare_busco_copy_inputs(tmp_path, mode)
    suffix = "cds" if mode == "cds" else "pep"
    config = {"genome_evolution_mode": "species_tree", "input_sequence_mode": mode,
              "run_build_species_busco_summary": "1", "run_extract_species_tree_fasta": "1",
              "run_orthofinder": "0", "species_tree_output_storage": storage,
              "artifact_stale_policy": "rebuild"}
    first = _run_core(tmp_path, config, missing_flags=("species_tree_busco_duplicate_policy",))
    assert first.returncode == 0, first.stdout + first.stderr
    tree = workspace / "output/species_tree"
    fasta = tree / "single_copy_cds_fasta"
    report = tree / "busco_summary_table/busco_copy_selection.tsv.gz"
    summary = tree / "busco_summary_table/busco_summary.tsv"

    def marker_text(marker):
        filename = f"{marker}.{suffix}.fa.gz"
        if storage == "zip":
            with zipfile.ZipFile(fasta.with_suffix(".zip")) as archive:
                member = f"{fasta.name}/{filename}"
                return gzip.decompress(archive.read(member)).decode() if member in archive.namelist() else None
        path = fasta / filename
        return gzip.decompress(path.read_bytes()).decode() if path.exists() else None

    assert marker_text("b1") is not None and marker_text("b2") is None
    assert not report.exists()
    shared = summary.read_bytes()

    best = {**config, "species_tree_busco_duplicate_policy": "best_score"}
    second = _run_core(tmp_path, best)
    assert second.returncode == 0, second.stdout + second.stderr
    audit = pandas.read_csv(report, sep="\t")
    assert set(audit.loc[audit["selected"] == 1, "gene_id"]) == {
        "Arabidopsis_thaliana_d1", "Oryza_sativa_d1"}
    assert set(audit.loc[audit["selected"] == 1, "reason"]) == {"highest_score"}
    assert marker_text("b2").count(f"\n{d1}\n") == 2
    assert summary.read_bytes() == shared
    report_mtime = report.stat().st_mtime_ns
    reused = _run_core(tmp_path, best)
    assert reused.returncode == 0, reused.stdout + reused.stderr
    assert report.stat().st_mtime_ns == report_mtime

    if storage == "files":
        receipt_path = workspace / "output/artifact_provenance/genome_evolution/species_tree.extract_fasta.json"
        receipt = json.loads(receipt_path.read_text())
        legacy_report = report.with_suffix("")
        legacy_bytes = gzip.decompress(report.read_bytes())
        legacy_report.write_bytes(legacy_bytes)
        report.unlink()
        audit_entry = next(row for row in receipt["outputs"] if row["label"] == "copy_selection")
        audit_entry.update(path=audit_entry["path"].removesuffix(".gz"), size_bytes=len(legacy_bytes),
                           sha256=hashlib.sha256(legacy_bytes).hexdigest())
        receipt_path.write_text(json.dumps(receipt))
        reused = _run_core(tmp_path, {**best, "artifact_stale_policy": "stop"})
        assert reused.returncode == 0, reused.stdout + reused.stderr
        assert legacy_report.read_bytes() == legacy_bytes and not report.exists()

    table = full / "Oryza_sativa.busco.full.tsv"
    table.write_text(table.read_text().replace("_d2\t100", "_d2\t120"))
    rescored = _run_core(tmp_path, best)
    assert rescored.returncode == 0, rescored.stdout + rescored.stderr
    audit = pandas.read_csv(report, sep="\t")
    assert set(audit.loc[audit["selected"] == 1, "gene_id"]) == {
        "Arabidopsis_thaliana_d1", "Oryza_sativa_d2"}
    assert marker_text("b2").count(f"\n{d1}\n") == marker_text("b2").count(f"\n{d2}\n") == 1
    assert summary.read_bytes() == shared
    restored = _run_core(tmp_path, config)
    assert restored.returncode == 0, restored.stdout + restored.stderr
    assert marker_text("b2") is None
    assert not report.exists()


@pytest.mark.skipif(SYSTEM_BASH_MAJOR < 4, reason="requires bash 4+")
def test_busco_copy_species_labels_use_input_species_even_for_shared_external_ids(tmp_path):
    workspace, _, _ = _prepare_busco_copy_inputs(tmp_path, "protein", qualify_ids=False)
    result = _run_core(tmp_path, {"genome_evolution_mode": "species_tree", "run_orthofinder": "0",
        "run_build_species_busco_summary": "1", "run_extract_species_tree_fasta": "1",
        "species_tree_busco_duplicate_policy": "best_score"})
    assert result.returncode == 0, result.stdout + result.stderr
    tree = workspace / "output/species_tree"
    with zipfile.ZipFile(tree / "single_copy_cds_fasta.zip") as archive:
        for marker in ("b1", "b2"):
            text = gzip.decompress(archive.read(f"single_copy_cds_fasta/{marker}.pep.fa.gz")).decode()
            assert {line for line in text.splitlines() if line.startswith(">")} == {
                ">Arabidopsis_thaliana", ">Oryza_sativa"}
    audit = pandas.read_csv(tree / "busco_summary_table/busco_copy_selection.tsv.gz", sep="\t")
    assert set(audit.loc[audit["selected"] == 1, "gene_id"]) == {"external_d1"}


@pytest.mark.skipif(SYSTEM_BASH_MAJOR < 4, reason="requires bash 4+")
@pytest.mark.parametrize("storage", ["files", "zip"])
@pytest.mark.parametrize("failure", ["score", "finalization"])
def test_busco_copy_failed_regeneration_preserves_previous_fastas_audit_and_receipt(tmp_path, storage, failure):
    workspace, full, _ = _prepare_busco_copy_inputs(tmp_path, "cds")
    config = {"genome_evolution_mode": "species_tree", "input_sequence_mode": "cds",
              "run_orthofinder": "0", "run_build_species_busco_summary": "1", "run_extract_species_tree_fasta": "1",
              "species_tree_busco_duplicate_policy": "best_score", "species_tree_output_storage": storage,
              "artifact_stale_policy": "rebuild"}
    first = _run_core(tmp_path, config)
    assert first.returncode == 0, first.stdout + first.stderr
    tree = workspace / "output/species_tree"
    fasta = tree / "single_copy_cds_fasta"
    paths = [fasta.with_suffix(".zip")] if storage == "zip" else list(fasta.iterdir())
    paths += [tree / "busco_summary_table/busco_copy_selection.tsv.gz",
              workspace / "output/artifact_provenance/genome_evolution/species_tree.extract_fasta.json"]
    saved = {path: path.read_bytes() for path in paths}
    table = full / "Oryza_sativa.busco.full.tsv"
    table.write_text(table.read_text().replace("_d1\t110", "_d1\t" + ("nan" if failure == "score" else "111")))
    if failure == "finalization":
        _write_executable(tmp_path / "bin/cdskit", r"""#!/usr/bin/env bash
if [[ "$1" == pad && "$*" == *".cds.fa.gz"* ]]; then
  echo "Injected marker padding failure" >&2
  exit 43
fi
exec python -m cdskit.cli "$@"
""")
    failed = _run_core(tmp_path, config)
    assert failed.returncode != 0, failed.stdout + failed.stderr
    if failure == "finalization":
        assert "Injected marker padding failure" in failed.stderr
    assert all(path.exists() and path.read_bytes() == content for path, content in saved.items())


@pytest.mark.skipif(SYSTEM_BASH_MAJOR < 4, reason="requires bash 4+")
@pytest.mark.parametrize("policy,strict,copy_policy,error", [
    ("longest", "0", "single-copy", "Invalid species_tree_busco_duplicate_policy"),
    ("best_score", "1", "single-copy", "conflicts with strictly_single_copy_only=1"),
    ("best_score", "0", "best-score", "conflicts with species_tree_busco_copy_policy=best-score"),
])
def test_busco_copy_policy_invalid_settings_preserve_outputs(tmp_path, policy, strict, copy_policy, error):
    saved = tmp_path / "workspace/output/species_tree/single_copy_cds_fasta/user-data"
    saved.parent.mkdir(parents=True)
    saved.write_text("preserve")
    result = _run_core(tmp_path, {"species_tree_busco_duplicate_policy": policy,
                                 "species_tree_busco_copy_policy": copy_policy,
                                 "strictly_single_copy_only": strict})
    assert result.returncode != 0 and error in result.stderr
    assert saved.read_text() == "preserve"


@pytest.mark.skipif(
    SYSTEM_BASH_MAJOR < 4, reason="gg_genome_evolution_core.sh requires bash 4+ features such as local -n"
)
def test_genome_evolution_archives_and_reuses_high_count_species_tree_stages(tmp_path: Path):
    workspace = tmp_path / "workspace"
    species_protein_dir = workspace / "input" / "species_protein"
    species_protein_dir.mkdir(parents=True)
    (species_protein_dir / "Arabidopsis_thaliana_pep.fa").write_text(
        ">Arabidopsis_thaliana_gene1\nMPEPTIDE\n",
        encoding="utf-8",
    )
    species_tree_dir = workspace / "output" / "species_tree"
    managed = (
        "single_copy_cds_fasta",
        "single_copy_mafft",
        "single_copy_trimal",
        "single_copy_iqtree_pep",
        "single_copy_iqtree_dna",
    )
    for name in managed:
        directory = species_tree_dir / name
        directory.mkdir(parents=True)
        (directory / "preserved.txt").write_text(name, encoding="utf-8")
    summary_dir = species_tree_dir / "species_tree_summary"
    summary_dir.mkdir()
    (summary_dir / "preserved.txt").write_text("visible", encoding="utf-8")

    first = _run_core(tmp_path, {"run_orthofinder": "0"})

    assert first.returncode == 0, first.stdout + first.stderr
    for name in managed:
        assert not (species_tree_dir / name).exists()
        assert (species_tree_dir / f"{name}.zip").is_file()
    assert (summary_dir / "preserved.txt").read_text(encoding="utf-8") == "visible"
    assert not (species_tree_dir / "species_tree_summary.zip").exists()
    first_archive_stats = {name: (species_tree_dir / f"{name}.zip").stat() for name in managed}

    second = _run_core(tmp_path, {"run_orthofinder": "0"})

    assert second.returncode == 0, second.stdout + second.stderr
    for name in managed:
        assert not (species_tree_dir / name).exists()
        archive_path = species_tree_dir / f"{name}.zip"
        assert archive_path.is_file()
        assert archive_path.stat().st_ino == first_archive_stats[name].st_ino
        assert archive_path.stat().st_mtime_ns == first_archive_stats[name].st_mtime_ns
        with zipfile.ZipFile(archive_path) as archive:
            assert archive.read(f"{name}/preserved.txt").decode("utf-8") == name
    assert (summary_dir / "preserved.txt").read_text(encoding="utf-8") == "visible"


@pytest.mark.skipif(
    SYSTEM_BASH_MAJOR < 4, reason="gg_genome_evolution_core.sh requires bash 4+ features such as local -n"
)
def test_species_tree_best_score_selection_is_provenance_bound(tmp_path):
    workspace = tmp_path / "workspace"
    proteins = workspace / "input/species_protein"
    proteins.mkdir(parents=True)
    (proteins / "Arabidopsis_thaliana.pep.fa").write_text(
        ">Arabidopsis_thaliana_low\nMPEPTIDE\n>Arabidopsis_thaliana_high\nMPEPTIDE\n")
    output = workspace / "output"
    full = output / "species_protein_busco_full"
    full.mkdir(parents=True)
    (full / "Arabidopsis_thaliana.busco.full.tsv").write_text(
        "BUSCO1\tDuplicated\tArabidopsis_thaliana_low\t10\t8\n"
        "BUSCO1\tDuplicated\tArabidopsis_thaliana_high\t20\t8\n")
    summary = output / "species_tree/busco_summary_table"
    summary.mkdir(parents=True)
    (summary / "busco_summary.tsv").write_text(
        "busco_id\torthodb_url\tdescription\tArabidopsis_thaliana\n"
        "BUSCO1\tu\td\tArabidopsis_thaliana_low,Arabidopsis_thaliana_high\n")
    completed = _run_core(tmp_path, {"run_orthofinder": "0", "run_extract_species_tree_fasta": "1",
                                     "species_tree_busco_copy_policy": "best-score"})
    assert completed.returncode == 0, completed.stdout + completed.stderr
    audit = output / "species_tree/busco_representative_selection.tsv.gz"
    assert b"Arabidopsis_thaliana_high\t20.0\t8\tDuplicated\t1" in gzip.decompress(audit.read_bytes())
    receipt = json.loads((output / "artifact_provenance/genome_evolution/species_tree.extract_fasta.json").read_text())
    assert receipt["parameters"]["copy_policy"] == "best-score"
    assert any(row["label"] == "busco_full_tables" for row in receipt["inputs"])
    assert any(row["label"] == "representative_selection" and row["sha256"] == hashlib.sha256(audit.read_bytes()).hexdigest()
               for row in receipt["outputs"])


@pytest.mark.skipif(
    SYSTEM_BASH_MAJOR < 4, reason="gg_genome_evolution_core.sh requires bash 4+ features such as local -n"
)
def test_genome_evolution_files_mode_materializes_existing_species_tree_zips(tmp_path: Path):
    workspace = tmp_path / "workspace"
    species_protein_dir = workspace / "input" / "species_protein"
    species_protein_dir.mkdir(parents=True)
    (species_protein_dir / "Arabidopsis_thaliana_pep.fa").write_text(
        ">Arabidopsis_thaliana_gene1\nMPEPTIDE\n",
        encoding="utf-8",
    )
    species_tree_dir = workspace / "output" / "species_tree"
    raw = species_tree_dir / "single_copy_iqtree_dna"
    raw.mkdir(parents=True)
    (raw / "preserved.txt").write_text("preserved", encoding="utf-8")
    subprocess.run(
        [
            sys.executable,
            str(WORKFLOW_DIR / "support" / "species_tree_output_store.py"),
            "pack",
            "--root",
            str(species_tree_dir),
            "--directory",
            "single_copy_iqtree_dna",
        ],
        check=True,
        capture_output=True,
        text=True,
    )

    completed = _run_core(
        tmp_path,
        {
            "run_orthofinder": "0",
            "species_tree_output_storage": "files",
        },
    )

    assert completed.returncode == 0, completed.stdout + completed.stderr
    assert (raw / "preserved.txt").read_text(encoding="utf-8") == "preserved"
    assert not (species_tree_dir / "single_copy_iqtree_dna.zip").exists()


@pytest.mark.skipif(
    SYSTEM_BASH_MAJOR < 4, reason="gg_genome_evolution_core.sh requires bash 4+ features such as local -n"
)
def test_genome_evolution_zip_mode_recovers_mixed_species_tree_state(tmp_path: Path):
    workspace = tmp_path / "workspace"
    species_protein_dir = workspace / "input" / "species_protein"
    species_protein_dir.mkdir(parents=True)
    (species_protein_dir / "Arabidopsis_thaliana_pep.fa").write_text(
        ">Arabidopsis_thaliana_gene1\nMPEPTIDE\n",
        encoding="utf-8",
    )
    species_tree_dir = workspace / "output" / "species_tree"
    raw = species_tree_dir / "single_copy_iqtree_dna"
    raw.mkdir(parents=True)
    same_name = raw / "BUSCO1.dna.nwk"
    same_name.write_text("archived\n", encoding="utf-8")
    subprocess.run(
        [
            sys.executable,
            str(WORKFLOW_DIR / "support" / "species_tree_output_store.py"),
            "pack",
            "--root",
            str(species_tree_dir),
            "--directory",
            "single_copy_iqtree_dna",
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    raw.mkdir()
    same_name.write_text("newer live\n", encoding="utf-8")
    (raw / "BUSCO2.dna.nwk").write_text("new live\n", encoding="utf-8")

    completed = _run_core(tmp_path, {"run_orthofinder": "0"})

    assert completed.returncode == 0, completed.stdout + completed.stderr
    assert "Recovering mixed raw/ZIP species-tree state" in completed.stdout
    assert not raw.exists()
    with zipfile.ZipFile(species_tree_dir / "single_copy_iqtree_dna.zip") as archive:
        assert archive.read("single_copy_iqtree_dna/BUSCO1.dna.nwk") == b"newer live\n"
        assert archive.read("single_copy_iqtree_dna/BUSCO2.dna.nwk") == b"new live\n"


@pytest.mark.skipif(
    SYSTEM_BASH_MAJOR < 4, reason="gg_genome_evolution_core.sh requires bash 4+ features such as local -n"
)
def test_genome_evolution_files_mode_materializes_all_before_later_failure(tmp_path: Path):
    workspace = tmp_path / "workspace"
    species_protein_dir = workspace / "input" / "species_protein"
    species_protein_dir.mkdir(parents=True)
    (species_protein_dir / "Arabidopsis_thaliana_pep.fa").write_text(
        ">Arabidopsis_thaliana_gene1\nMPEPTIDE\n",
        encoding="utf-8",
    )
    species_tree_dir = workspace / "output" / "species_tree"
    names = ("single_copy_cds_fasta", "single_copy_iqtree_dna")
    for name in names:
        raw = species_tree_dir / name
        raw.mkdir(parents=True)
        (raw / "preserved.txt").write_text(name, encoding="utf-8")
    subprocess.run(
        [
            sys.executable,
            str(WORKFLOW_DIR / "support" / "species_tree_output_store.py"),
            "pack",
            "--root",
            str(species_tree_dir),
        ],
        check=True,
        capture_output=True,
        text=True,
    )

    completed = _run_core(
        tmp_path,
        {
            "run_orthofinder": "0",
            "species_tree_output_storage": "files",
            "orthogroup_annotation_method": "invalid",
        },
    )

    assert completed.returncode != 0
    assert "Invalid orthogroup_annotation_method" in completed.stdout
    for name in names:
        raw = species_tree_dir / name
        assert (raw / "preserved.txt").read_text(encoding="utf-8") == name
        assert not (species_tree_dir / f"{name}.zip").exists()


@pytest.mark.parametrize("live_stage", [False, True])
def test_genome_evolution_no_input_archives_only_existing_species_tree(tmp_path: Path, live_stage: bool):
    root = tmp_path / "workspace" / "output" / "species_tree"
    raw = root / "single_copy_iqtree_dna"
    if live_stage:
        raw.mkdir(parents=True)
        (raw / "preserved.txt").write_bytes(b"preserved")

    completed = _run_core(tmp_path, {"run_orthofinder": "0"})

    assert completed.returncode == 1
    assert "protein mode requires either species_protein inputs or species_cds inputs" in completed.stdout
    assert "--root" not in completed.stderr
    if live_stage:
        assert not raw.exists()
        with zipfile.ZipFile(root / "single_copy_iqtree_dna.zip") as archive:
            assert archive.read("single_copy_iqtree_dna/preserved.txt") == b"preserved"
    else:
        assert not root.exists()


@pytest.mark.skipif(
    SYSTEM_BASH_MAJOR < 4, reason="gg_genome_evolution_core.sh requires bash 4+ features such as local -n"
)
def test_genome_evolution_failure_archives_live_species_tree_stages(tmp_path: Path):
    workspace = tmp_path / "workspace"
    species_protein_dir = workspace / "input" / "species_protein"
    species_protein_dir.mkdir(parents=True)
    (species_protein_dir / "Arabidopsis_thaliana_pep.fa").write_text(
        ">Arabidopsis_thaliana_gene1\nMPEPTIDE\n",
        encoding="utf-8",
    )
    species_tree_dir = workspace / "output" / "species_tree"
    raw = species_tree_dir / "single_copy_iqtree_dna"
    raw.mkdir(parents=True)
    (raw / "preserved.txt").write_text("preserved", encoding="utf-8")

    completed = _run_core(
        tmp_path,
        {
            "run_orthofinder": "0",
            "orthogroup_annotation_method": "invalid",
        },
    )

    assert completed.returncode != 0
    assert "Invalid orthogroup_annotation_method" in completed.stdout
    assert not raw.exists()
    archive_path = species_tree_dir / "single_copy_iqtree_dna.zip"
    assert archive_path.is_file()
    with zipfile.ZipFile(archive_path) as archive:
        assert archive.read("single_copy_iqtree_dna/preserved.txt") == b"preserved"


@pytest.mark.parametrize(
    ("extra_env", "expected_error"),
    [
        ({"species_tree_output_storage": "tar"}, "Invalid species_tree_output_storage"),
        ({"species_tree_zip_compression": "bzip2"}, "Invalid species_tree_zip_compression"),
        ({"species_tree_zip_compression_level": "-1"}, "Invalid species_tree_zip_compression_level"),
        ({"species_tree_zip_compression_level": "10"}, "Invalid species_tree_zip_compression_level"),
    ],
)
@pytest.mark.skipif(
    SYSTEM_BASH_MAJOR < 4, reason="gg_genome_evolution_core.sh requires bash 4+ features such as local -n"
)
def test_genome_evolution_rejects_invalid_species_tree_storage_settings_without_modifying_outputs(
    tmp_path: Path,
    extra_env: dict[str, str],
    expected_error: str,
):
    species_tree_dir = tmp_path / "workspace" / "output" / "species_tree"
    raw = species_tree_dir / "single_copy_iqtree_dna"
    raw.mkdir(parents=True)
    marker = raw / "preserved.txt"
    marker.write_text("preserved", encoding="utf-8")

    completed = _run_core(tmp_path, extra_env)

    assert completed.returncode != 0
    assert expected_error in completed.stderr
    assert marker.read_text(encoding="utf-8") == "preserved"
    assert not (species_tree_dir / "single_copy_iqtree_dna.zip").exists()


@pytest.mark.skipif(
    SYSTEM_BASH_MAJOR < 4, reason="gg_genome_evolution_core.sh requires bash 4+ features such as local -n"
)
def test_genome_evolution_accepts_legacy_species_tree_rooting_outgroup_lists(tmp_path: Path):
    workspace = tmp_path / "workspace"
    species_protein_dir = workspace / "input" / "species_protein"
    species_protein_dir.mkdir(parents=True)

    (species_protein_dir / "Arabidopsis_thaliana_pep.fa").write_text(
        ">Arabidopsis_thaliana_gene1\nMPEP\n",
        encoding="utf-8",
    )
    (species_protein_dir / "Oryza_sativa_pep.fa").write_text(
        ">Oryza_sativa_gene1\nMPEP\n",
        encoding="utf-8",
    )

    completed = _run_core(
        tmp_path,
        {"species_tree_rooting": "Arabidopsis_thaliana,Oryza_sativa"},
    )

    assert completed.returncode == 0, completed.stdout + completed.stderr
    assert (
        "species_tree_rooting=Arabidopsis_thaliana,Oryza_sativa uses legacy outgroup-label syntax; "
        "interpreting it as outgroup,Arabidopsis_thaliana,Oryza_sativa."
    ) in completed.stdout
    assert "Resolved species_tree_rooting method: outgroup" in completed.stdout
    assert "Resolved species_tree_rooting value: Arabidopsis_thaliana,Oryza_sativa" in completed.stdout


@pytest.mark.skipif(
    SYSTEM_BASH_MAJOR < 4, reason="gg_genome_evolution_core.sh requires bash 4+ features such as local -n"
)
def test_genome_evolution_refuses_orthofinder_when_requested_species_tree_is_missing(tmp_path: Path):
    workspace = tmp_path / "workspace"
    species_protein_dir = workspace / "input" / "species_protein"
    species_protein_dir.mkdir(parents=True)
    (species_protein_dir / "Arabidopsis_thaliana_pep.fa").write_text(
        ">Arabidopsis_thaliana_gene1\nMPEP\n",
        encoding="utf-8",
    )

    completed = _run_core(tmp_path, {"run_astral_pep": "1"})

    assert completed.returncode != 0
    assert "Refusing to run OrthoFinder without a species tree." in completed.stdout
    assert "Species-tree generation was requested, but no summary tree is available." in completed.stdout


@pytest.mark.skipif(
    SYSTEM_BASH_MAJOR < 4, reason="gg_genome_evolution_core.sh requires bash 4+ features such as local -n"
)
def test_genome_evolution_rebuilds_missing_summary_from_cached_astral_tree(tmp_path: Path):
    workspace = tmp_path / "workspace"
    species_protein_dir = workspace / "input" / "species_protein"
    astral_dir = workspace / "output" / "species_tree" / "single_copy_astral_pep"
    species_protein_dir.mkdir(parents=True)
    astral_dir.mkdir(parents=True)
    (species_protein_dir / "Arabidopsis_thaliana_pep.fa").write_text(
        ">Arabidopsis_thaliana_gene1\nMPEP\n",
        encoding="utf-8",
    )
    (species_protein_dir / "Oryza_sativa_pep.fa").write_text(
        ">Oryza_sativa_gene1\nMPEP\n",
        encoding="utf-8",
    )
    cached_tree = "(Arabidopsis_thaliana:0.1,Oryza_sativa:0.1);\n"
    (astral_dir / "single_copy.astral.pep.optimized.nwk").write_text(cached_tree, encoding="utf-8")
    (astral_dir / "single_copy.astral.pep.log").write_text("cached\n", encoding="utf-8")

    completed = _run_core(tmp_path, {"run_astral_pep": "1", "undated_species_tree": "astral_pep"})

    assert completed.returncode == 0, completed.stdout + completed.stderr
    summary_tree = workspace / "output" / "species_tree" / "species_tree_summary" / "undated_species_tree.nwk"
    assert summary_tree.read_text(encoding="utf-8") == cached_tree
    assert "Rebuilding missing undated species tree summary from cached source:" in completed.stdout
    assert "OrthoFinder will use the species tree:" in completed.stdout


@pytest.mark.skipif(
    SYSTEM_BASH_MAJOR < 4, reason="gg_genome_evolution_core.sh requires bash 4+ features such as local -n"
)
@pytest.mark.parametrize("stale_policy", ["stop", "reuse"])
def test_genome_evolution_rejects_invalid_cached_mcmctree_without_modifying_outputs(
    tmp_path: Path,
    stale_policy: str,
):
    workspace = tmp_path / "workspace"
    species_cds = workspace / "input" / "species_cds"
    mcmctree_dir = workspace / "output" / "species_tree" / "mcmctree_main"
    species_cds.mkdir(parents=True)
    mcmctree_dir.mkdir(parents=True)
    (species_cds / "Arabidopsis_thaliana_cds.fa").write_text(
        ">Arabidopsis_thaliana_gene1\nATGAAA\n", encoding="utf-8"
    )
    header_only = "Species tree for FigTree\n"
    figtree = mcmctree_dir / "FigTree.tre"
    public_summary = mcmctree_dir / "iq2mc.mcmctree.out"
    figtree.write_text(header_only, encoding="utf-8")
    public_summary.write_text(header_only, encoding="utf-8")

    completed = _run_core(
        tmp_path,
        {
            "artifact_stale_policy": stale_policy,
            "input_sequence_mode": "cds",
            "run_orthofinder": "0",
            "species_tree_output_storage": "files",
        },
    )

    assert completed.returncode == 3
    assert "Invalid cached MCMCtree output cannot be reused" in completed.stderr
    assert figtree.read_text(encoding="utf-8") == header_only
    assert public_summary.read_text(encoding="utf-8") == header_only


@pytest.mark.skipif(
    SYSTEM_BASH_MAJOR < 4, reason="gg_genome_evolution_core.sh requires bash 4+ features such as local -n"
)
def test_genome_evolution_rebuilds_only_invalid_cached_mcmctree_stage(tmp_path: Path):
    workspace = tmp_path / "workspace"
    species_cds = workspace / "input" / "species_cds"
    species_tree = workspace / "output" / "species_tree"
    iq2mc_dir = species_tree / "mcmctree_parameter_estimation"
    mcmctree_dir = species_tree / "mcmctree_main"
    species_cds.mkdir(parents=True)
    iq2mc_dir.mkdir(parents=True)
    mcmctree_dir.mkdir(parents=True)
    (species_cds / "Arabidopsis_thaliana_cds.fa").write_text(
        ">Arabidopsis_thaliana_gene1\nATGAAA\n", encoding="utf-8"
    )
    inputs = {
        "iq2mc.mcmctree.ctl": (
            "outfile = iq2mc.mcmctree.out\nRootAge = <1\nBDparas = 1 1 0.5\n"
            "seqfile = iq2mc.dummy.phy\ntreefile = iq2mc.rooted.nwk\n"
            "usedata = 2 iq2mc.mcmctree.hessian\nburnin = 0\nnsample = 10\nsampfreq = 1\n"
        ),
        "iq2mc.mcmctree.hessian": "verified hessian\n",
        "iq2mc.rooted.nwk": "((a,b)'B(0.1,0.2,0.025,0.025)',c);\n",
        "iq2mc.dummy.phy": "3 4\na ACGT\nb ACGT\nc ACGT\n",
    }
    for name, content in inputs.items():
        (iq2mc_dir / name).write_text(content, encoding="utf-8")
    (mcmctree_dir / "FigTree.tre").write_text(
        "Species tree for FigTree\n", encoding="utf-8"
    )
    (mcmctree_dir / "iq2mc.mcmctree.out").write_text(
        "Species tree for FigTree\n", encoding="utf-8"
    )

    completed = _run_core(
        tmp_path,
        {
            "artifact_stale_policy": "rebuild",
            "input_sequence_mode": "cds",
            "run_orthofinder": "0",
            "species_tree_output_storage": "files",
            "mcmc_max_generations": "10",
        },
    )

    assert completed.returncode == 0, completed.stdout + completed.stderr
    assert "Regenerating only the invalid MCMCtree stage" in completed.stdout
    # Ordinary scratch cleanup must not remove retained samples or controls.
    assert len(list((mcmctree_dir / "runs").glob("*/round-001/chain-*/attempt-*/mcmc.txt"))) == 4
    assert len(list((mcmctree_dir / "runs").glob("*/round-001/chain-*/attempt-*/run.ctl"))) == 4
    assert (mcmctree_dir / "convergence.json").is_file()
    assert "WARNING" in completed.stderr
    assert "(a:0.1,(b:0.2,c:0.3):0.4);" in (
        mcmctree_dir / "FigTree.tre"
    ).read_text(encoding="utf-8")
    assert (iq2mc_dir / "iq2mc.mcmctree.hessian").read_text(encoding="utf-8") == inputs[
        "iq2mc.mcmctree.hessian"
    ]

    published = {name: (mcmctree_dir / name).read_bytes()
                 for name in ("FigTree.tre", "iq2mc.mcmctree.out")}
    # The stub still returns ten draws; changing the requested count makes all
    # chains incomplete and must not delete an earlier validated public result.
    ctl = iq2mc_dir / "iq2mc.mcmctree.ctl"
    ctl.write_text(ctl.read_text().replace("nsample = 10", "nsample = 20"))
    failed = _run_core(tmp_path, {"artifact_stale_policy": "rebuild", "input_sequence_mode": "cds",
                                  "run_orthofinder": "0", "species_tree_output_storage": "files",
                                  "mcmc_max_generations": "20"})
    assert failed.returncode != 0
    assert "Error: IQ2MC step 3 failed." in failed.stdout
    assert all((mcmctree_dir / name).read_bytes() == content for name, content in published.items())


@pytest.mark.skipif(
    SYSTEM_BASH_MAJOR < 4, reason="gg_genome_evolution_core.sh requires bash 4+ features such as local -n"
)
def test_genome_evolution_refuses_orthofinder_when_species_tree_lacks_input_species(tmp_path: Path):
    workspace = tmp_path / "workspace"
    species_protein_dir = workspace / "input" / "species_protein"
    species_tree_summary_dir = workspace / "output" / "species_tree" / "species_tree_summary"
    species_protein_dir.mkdir(parents=True)
    species_tree_summary_dir.mkdir(parents=True)
    (species_protein_dir / "Arabidopsis_thaliana_pep.fa").write_text(
        ">Arabidopsis_thaliana_gene1\nMPEP\n",
        encoding="utf-8",
    )
    (species_protein_dir / "Oryza_sativa_pep.fa").write_text(
        ">Oryza_sativa_gene1\nMPEP\n",
        encoding="utf-8",
    )
    (species_tree_summary_dir / "undated_species_tree.nwk").write_text(
        "(Arabidopsis_thaliana:0.1);\n",
        encoding="utf-8",
    )

    completed = _run_core(tmp_path)

    assert completed.returncode != 0
    assert "tree is missing parsed protein taxa: Oryza sativa" in completed.stderr
    assert "Refusing to run OrthoFinder without species tree constraints" in completed.stdout


@pytest.mark.skipif(
    SYSTEM_BASH_MAJOR < 4, reason="gg_genome_evolution_core.sh requires bash 4+ features such as local -n"
)
def test_genome_evolution_matches_genus_only_placeholder_by_shared_taxonomy_query(tmp_path: Path):
    workspace = tmp_path / "workspace"
    species_protein_dir = workspace / "input" / "species_protein"
    species_tree_summary_dir = workspace / "output" / "species_tree" / "species_tree_summary"
    species_protein_dir.mkdir(parents=True)
    species_tree_summary_dir.mkdir(parents=True)
    (species_protein_dir / "Ficus_sp_unknown_pep.fa").write_text(
        ">Ficus_sp_unknown_gene1\nMPEP\n",
        encoding="utf-8",
    )
    (species_tree_summary_dir / "undated_species_tree.nwk").write_text(
        "(Ficus_sp:0.1);\n",
        encoding="utf-8",
    )

    completed = _run_core(tmp_path, {"species_label_parser": "taxonomic"})

    assert completed.returncode == 0, completed.stdout + completed.stderr
    assert "Validated one-to-one OrthoFinder species-tree mapping for 1 species." in completed.stdout
    assert "-s " in (tmp_path / "capture" / "orthofinder_args.txt").read_text(encoding="utf-8")
    assert "Ficus_sp_unknown:" in (tmp_path / "capture" / "orthofinder_species_tree.1.nwk").read_text()
    assert (species_tree_summary_dir / "undated_species_tree.nwk").read_text() == "(Ficus_sp:0.1);\n"


@pytest.mark.skipif(
    SYSTEM_BASH_MAJOR < 4, reason="gg_genome_evolution_core.sh requires bash 4+ features such as local -n"
)
def test_genome_evolution_rejects_ambiguous_genus_only_taxonomy_fallback(tmp_path: Path):
    workspace = tmp_path / "workspace"
    species_protein_dir = workspace / "input" / "species_protein"
    species_tree_summary_dir = workspace / "output" / "species_tree" / "species_tree_summary"
    species_protein_dir.mkdir(parents=True)
    species_tree_summary_dir.mkdir(parents=True)
    for species in ("Ficus_sp_unknown", "Ficus_sp_sample"):
        (species_protein_dir / f"{species}_pep.fa").write_text(
            f">{species}_gene1\nMPEP\n",
            encoding="utf-8",
        )
    (species_tree_summary_dir / "undated_species_tree.nwk").write_text(
        "(Ficus_sp:0.1,Ficus_carica:0.1);\n",
        encoding="utf-8",
    )

    completed = _run_core(tmp_path, {"species_label_parser": "taxonomic"})

    assert completed.returncode != 0
    assert "protein inputs has ambiguous unmatched taxonomy queries: Ficus" in completed.stderr
    assert not (tmp_path / "capture" / "orthofinder_args.txt").exists()


@pytest.mark.skipif(SYSTEM_BASH_MAJOR < 4, reason="requires bash 4+")
@pytest.mark.parametrize("core_limit", [1, 50])
def test_genome_evolution_adapts_tree_labels_for_selection_and_all_runs(tmp_path: Path, core_limit):
    workspace = tmp_path / "workspace"
    proteins = workspace / "input/species_protein"
    trees = workspace / "output/species_tree/species_tree_summary"
    buscos = workspace / "output/species_protein_busco_short"
    for directory in (proteins, trees, buscos):
        directory.mkdir(parents=True)
    for species in ("Ficus_sp_unknown", "Oryza_sativa", "Arabidopsis_thaliana"):
        (proteins / f"{species}_pep.fa").write_text(f">{species}_gene1\nMPEP\n")
        (buscos / f"{species}.busco.short.txt").write_text("C:95.0%[S:95.0%,D:0.0%],F:0.0%,M:5.0%,n:100\n")
    original = "( ('Ficus_sp'[source=Ficus_sp]:0.1234567890123456789,Oryza_sativa)98.7654321:1e-8,Arabidopsis_thaliana:0)Ficus_sp;\n"
    source = trees / "undated_species_tree.nwk"
    source.write_text(original)
    labels = tmp_path / "species_labels.tsv"
    labels.write_text("leaf_name\tspecies_label\nFicus_sp\tFicus_sp_unknown\n", encoding="utf-8")
    completed = _run_core(tmp_path, {
        "max_orthofinder_core_species": str(core_limit),
        "species_label_map_tsv": str(labels),
    })
    assert completed.returncode == 0, completed.stdout + completed.stderr
    expected = original.replace("'Ficus_sp'", "Ficus_sp_unknown")
    assert source.read_text() == original
    call_count = 2 if core_limit == 1 else 1
    assert (tmp_path / "capture" / f"orthofinder_species_tree.{call_count}.nwk").read_text() == expected
    if core_limit == 1:
        assert (tmp_path / "capture/core_selection_tree.nwk").read_text() == expected
    records = list(workspace.glob("output/**/species_tree_inputs.mapping.json"))
    assert len(records) == 1
    mapping = json.loads(records[0].read_text())
    assert mapping["tree_to_protein_labels"] == {"Ficus_sp": "Ficus_sp_unknown", "Oryza_sativa": "Oryza_sativa", "Arabidopsis_thaliana": "Arabidopsis_thaliana"}
    assert mapping["source_sha256"] == hashlib.sha256(original.encode()).hexdigest()
    assert mapping["output_sha256"] == hashlib.sha256(expected.encode()).hexdigest()


@pytest.mark.skipif(
    SYSTEM_BASH_MAJOR < 4, reason="gg_genome_evolution_core.sh requires bash 4+ features such as local -n"
)
def test_genome_evolution_keeps_species_tree_outputs_when_generation_disabled_and_signature_changes(tmp_path: Path):
    workspace = tmp_path / "workspace"
    species_protein_dir = workspace / "input" / "species_protein"
    species_tree_dir = workspace / "output" / "species_tree"
    species_tree_summary_dir = species_tree_dir / "species_tree_summary"
    species_protein_dir.mkdir(parents=True)
    species_tree_summary_dir.mkdir(parents=True)
    (species_protein_dir / "Arabidopsis_thaliana_pep.fa").write_text(
        ">Arabidopsis_thaliana_gene1\nMPEP\n",
        encoding="utf-8",
    )
    existing_tree = species_tree_summary_dir / "undated_species_tree.nwk"
    existing_tree.write_text("(Arabidopsis_thaliana:0.1);\n", encoding="utf-8")
    stamp = species_tree_dir / ".shared_protein_input_signature"
    stamp.write_text("v3:old-signature\n", encoding="utf-8")

    completed = _run_core(tmp_path, {"artifact_stale_policy": "rebuild"})

    assert completed.returncode == 0, completed.stdout + completed.stderr
    assert existing_tree.read_text(encoding="utf-8") == "(Arabidopsis_thaliana:0.1);\n"
    assert stamp.read_text(encoding="utf-8") == "v3:old-signature\n"
    assert "Keeping existing species_tree outputs until a species-tree stage is requested" in completed.stdout


@pytest.mark.skipif(
    SYSTEM_BASH_MAJOR < 4, reason="gg_genome_evolution_core.sh requires bash 4+ features such as local -n"
)
@pytest.mark.parametrize("legacy_signature", ["123456789", "v1:123456789", "v2:123456789"])
def test_genome_evolution_upgrades_legacy_signatures_without_clearing_outputs(tmp_path: Path, legacy_signature: str):
    workspace = tmp_path / "workspace"
    species_protein_dir = workspace / "input" / "species_protein"
    species_protein_dir.mkdir(parents=True)
    (species_protein_dir / "Arabidopsis_thaliana_pep.fa").write_text(
        ">Arabidopsis_thaliana_gene1\nMPEP\n",
        encoding="utf-8",
    )

    managed_outputs = {
        "species_tree": "dated_species_tree.nwk",
        "orthofinder": "Orthogroups.tsv",
        "genome_evolution": "result.tsv",
    }
    for directory_name, marker_name in managed_outputs.items():
        output_dir = workspace / "output" / directory_name
        output_dir.mkdir(parents=True)
        (output_dir / marker_name).write_text("preserve me\n", encoding="utf-8")
        (output_dir / ".shared_protein_input_signature").write_text(f"{legacy_signature}\n", encoding="utf-8")

    completed = _run_core(tmp_path, {"run_orthofinder": "0"})

    assert completed.returncode == 0, completed.stdout + completed.stderr
    for directory_name, marker_name in managed_outputs.items():
        output_dir = workspace / "output" / directory_name
        assert (output_dir / marker_name).read_text(encoding="utf-8") == "preserve me\n"
        signature = (output_dir / ".shared_protein_input_signature").read_text(encoding="utf-8")
        assert signature.startswith("v3:")
    assert completed.stdout.count("Legacy shared protein input signature found") == 3
    assert "Clearing derived outputs" not in completed.stdout


@pytest.mark.skipif(
    SYSTEM_BASH_MAJOR < 4, reason="gg_genome_evolution_core.sh requires bash 4+ features such as local -n"
)
def test_genome_evolution_input_signature_is_independent_of_workspace_location(tmp_path: Path):
    signatures = []
    fixed_mtime = 1_700_000_000

    for workspace_name in ("first_location", "second_location"):
        run_root = tmp_path / workspace_name
        species_protein_dir = run_root / "workspace" / "input" / "species_protein"
        species_protein_dir.mkdir(parents=True)
        protein_path = species_protein_dir / "Arabidopsis_thaliana_pep.fa"
        protein_path.write_text(
            ">Arabidopsis_thaliana_gene1\nMPEP\n",
            encoding="utf-8",
        )
        os.utime(protein_path, (fixed_mtime, fixed_mtime))

        completed = _run_core(run_root, {"run_orthofinder": "0"})

        assert completed.returncode == 0, completed.stdout + completed.stderr
        stamp = (
            (run_root / "workspace" / "output" / "species_tree" / ".shared_protein_input_signature")
            .read_text(encoding="utf-8")
            .strip()
        )
        assert stamp.startswith("v3:")
        signatures.append(stamp)

    assert signatures[0] == signatures[1]


@pytest.mark.skipif(
    SYSTEM_BASH_MAJOR < 4, reason="gg_genome_evolution_core.sh requires bash 4+ features such as local -n"
)
def test_genome_evolution_invalidates_zip_backed_species_tree_outputs_when_generation_enabled(
    tmp_path: Path,
):
    workspace = tmp_path / "workspace"
    species_protein_dir = workspace / "input" / "species_protein"
    species_tree_dir = workspace / "output" / "species_tree"
    managed = species_tree_dir / "single_copy_iqtree_dna"
    species_protein_dir.mkdir(parents=True)
    managed.mkdir(parents=True)
    (species_protein_dir / "Arabidopsis_thaliana_pep.fa").write_text(
        ">Arabidopsis_thaliana_gene1\nMPEP\n",
        encoding="utf-8",
    )
    (managed / "stale.nwk").write_text("(stale);\n", encoding="utf-8")
    subprocess.run(
        [
            sys.executable,
            str(WORKFLOW_DIR / "support" / "species_tree_output_store.py"),
            "pack",
            "--root",
            str(species_tree_dir),
            "--directory",
            "single_copy_iqtree_dna",
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    (species_tree_dir / ".shared_protein_input_signature").write_text("v3:old-signature\n", encoding="utf-8")

    completed = _run_core(
        tmp_path,
        {
            "run_orthofinder": "0",
            "run_concat_iqtree_protein": "1",
            "artifact_stale_policy": "rebuild",
        },
    )

    # The requested downstream step has no concatenated alignment in this
    # fixture, but invalidation must occur before that later input failure.
    assert completed.returncode != 0
    assert "Clearing derived outputs" in completed.stdout
    archive_path = species_tree_dir / "single_copy_iqtree_dna.zip"
    if archive_path.is_file():
        with zipfile.ZipFile(archive_path) as archive:
            assert "single_copy_iqtree_dna/stale.nwk" not in archive.namelist()
    assert not (species_tree_dir / "single_copy_iqtree_dna" / "stale.nwk").exists()


@pytest.mark.skipif(
    SYSTEM_BASH_MAJOR < 4, reason="gg_genome_evolution_core.sh requires bash 4+ features such as local -n"
)
def test_genome_evolution_two_round_orthofinder_can_run_without_species_tree_when_generation_disabled(tmp_path: Path):
    workspace = tmp_path / "workspace"
    species_protein_dir = workspace / "input" / "species_protein"
    species_protein_dir.mkdir(parents=True)
    (species_protein_dir / "Arabidopsis_thaliana_pep.fa").write_text(
        ">Arabidopsis_thaliana_gene1\nMPEP\n",
        encoding="utf-8",
    )
    (species_protein_dir / "Oryza_sativa_pep.fa").write_text(
        ">Oryza_sativa_gene1\nMPEP\n",
        encoding="utf-8",
    )

    completed = _run_core(tmp_path, {"max_orthofinder_core_species": "1"})

    assert completed.returncode == 0, completed.stdout + completed.stderr
    args = (tmp_path / "capture" / "orthofinder_args.txt").read_text(encoding="utf-8")
    assert "species_tree_core.nwk" not in args
    assert "No species tree summary was found. Species-tree generation flags are disabled" in completed.stdout


@pytest.mark.skipif(
    SYSTEM_BASH_MAJOR < 4, reason="gg_genome_evolution_core.sh requires bash 4+ features such as local -n"
)
def test_genome_evolution_two_round_orthofinder_uses_nwkit_sample_default_filters(tmp_path: Path):
    workspace = tmp_path / "workspace"
    species_protein_dir = workspace / "input" / "species_protein"
    species_tree_summary_dir = workspace / "output" / "species_tree" / "species_tree_summary"
    busco_short_dir = workspace / "output" / "species_protein_busco_short"
    species_protein_dir.mkdir(parents=True)
    species_tree_summary_dir.mkdir(parents=True)
    busco_short_dir.mkdir(parents=True)

    def write_protein(species: str, count: int) -> None:
        records = [f">{species}_gene{i}\nMPEP\n" for i in range(1, count + 1)]
        (species_protein_dir / f"{species}_pep.fa").write_text("".join(records), encoding="utf-8")

    def write_busco(species: str, complete_pct: float) -> None:
        (busco_short_dir / f"{species}.busco.short.txt").write_text(
            f"C:{complete_pct}%[S:{complete_pct}%,D:0.0%],F:0.0%,M:0.0%,n:100\n",
            encoding="utf-8",
        )

    write_protein("Arabidopsis_thaliana", 2)
    write_protein("Oryza_sativa", 1)
    write_protein("Nepenthes_gracilis", 1)
    write_protein("Dionaea_muscipula", 3)
    write_busco("Arabidopsis_thaliana", 95.0)
    write_busco("Oryza_sativa", 90.0)
    write_busco("Nepenthes_gracilis", 70.0)
    write_busco("Dionaea_muscipula", 99.0)
    (species_tree_summary_dir / "undated_species_tree.nwk").write_text(
        "((Arabidopsis_thaliana:0.1,Oryza_sativa:0.1):0.1,(Nepenthes_gracilis:0.1,Dionaea_muscipula:0.1):0.1);\n",
        encoding="utf-8",
    )

    completed = _run_core(tmp_path, {"max_orthofinder_core_species": "2"})

    assert completed.returncode == 0, completed.stdout + completed.stderr
    nwkit_args = (tmp_path / "capture" / "nwkit_args.txt").read_text(encoding="utf-8")
    assert "sample" in nwkit_args
    assert "--filter busco_complete_pct:ge:80" in nwkit_args
    assert "--filter num_seq:le:100000" in nwkit_args
    assert "--method max-pd" in nwkit_args
    core_inputs = (tmp_path / "capture" / "input_files_core.txt").read_text(encoding="utf-8")
    assert "Arabidopsis_thaliana.fa" in core_inputs
    assert "Oryza_sativa.fa" in core_inputs
    assert "Nepenthes_gracilis.fa" not in core_inputs
    assert "Dionaea_muscipula.fa" not in core_inputs
    all_inputs = (tmp_path / "capture" / "input_files_all.txt").read_text(encoding="utf-8")
    assert "Nepenthes_gracilis.fa" in all_inputs
    assert "Dionaea_muscipula.fa" in all_inputs
    args = (tmp_path / "capture" / "orthofinder_args.txt").read_text(encoding="utf-8")
    assert "species_tree_core.nwk" in args


@pytest.mark.skipif(
    SYSTEM_BASH_MAJOR < 4, reason="gg_genome_evolution_core.sh requires bash 4+ features such as local -n"
)
def test_genome_evolution_reuses_existing_busco_outputs_without_retranslation(tmp_path: Path):
    workspace = tmp_path / "workspace"
    species_cds_dir = workspace / "input" / "species_cds"
    busco_full_dir = workspace / "output" / "species_protein_busco_full"
    busco_short_dir = workspace / "output" / "species_protein_busco_short"
    species_cds_dir.mkdir(parents=True)
    busco_full_dir.mkdir(parents=True)
    busco_short_dir.mkdir(parents=True)

    (species_cds_dir / "Arabidopsis_thaliana_cds.fa").write_text(
        ">Arabidopsis_thaliana_gene1\nATGTAA\n",
        encoding="utf-8",
    )
    (species_cds_dir / "Oryza_sativa_cds.fa").write_text(
        ">Oryza_sativa_gene1\nATGTAA\n",
        encoding="utf-8",
    )
    (busco_full_dir / "Arabidopsis_thaliana.busco.full.tsv").write_text(
        "# BUSCO version is: test\nbusco1\tComplete\tArabidopsis_thaliana_gene1\t1\t1\t100\n",
        encoding="utf-8",
    )
    (busco_full_dir / "Oryza_sativa.busco.full.tsv").write_text(
        "# BUSCO version is: test\nbusco1\tComplete\tOryza_sativa_gene1\t1\t1\t100\n",
        encoding="utf-8",
    )
    (busco_short_dir / "Arabidopsis_thaliana.busco.short.txt").write_text(
        "C:100.0%[S:100.0%,D:0.0%],F:0.0%,M:0.0%,n:1\n",
        encoding="utf-8",
    )
    (busco_short_dir / "Oryza_sativa.busco.short.txt").write_text(
        "C:100.0%[S:100.0%,D:0.0%],F:0.0%,M:0.0%,n:1\n",
        encoding="utf-8",
    )

    completed = _run_core(
        tmp_path,
        {
            "run_species_busco": "1",
            "run_build_species_busco_summary": "0",
            "run_build_species_omark_summary": "0",
            "run_orthofinder": "0",
        },
    )

    assert completed.returncode == 0, completed.stdout + completed.stderr
    assert "Number of protein files for BUSCO: 2" in completed.stdout
    assert "Skipped BUSCO: Arabidopsis_thaliana_cds.fa" in completed.stdout
    assert "Skipped BUSCO: Oryza_sativa_cds.fa" in completed.stdout
    assert "Resolved BUSCO lineage for species set" not in completed.stdout
    assert "Translation started:" not in completed.stdout


@pytest.mark.skipif(
    SYSTEM_BASH_MAJOR < 4, reason="gg_genome_evolution_core.sh requires bash 4+ features such as local -n"
)
def test_genome_evolution_reuses_existing_omark_outputs_without_retranslation(tmp_path: Path):
    workspace = tmp_path / "workspace"
    species_cds_dir = workspace / "input" / "species_cds"
    omamer_dir = workspace / "output" / "genome_evolution" / "omamer_search"
    omark_species_dir = workspace / "output" / "genome_evolution" / "omark" / "Arabidopsis_thaliana"
    species_cds_dir.mkdir(parents=True)
    omamer_dir.mkdir(parents=True)
    omark_species_dir.mkdir(parents=True)

    (species_cds_dir / "Arabidopsis_thaliana_cds.fa").write_text(
        ">Arabidopsis_thaliana_gene1\nATGTAA\n",
        encoding="utf-8",
    )
    (omamer_dir / "Arabidopsis_thaliana.omamer").write_text(
        "# query\thog\tscore\nArabidopsis_thaliana.query.fa\tHOG:0000001\t100\n",
        encoding="utf-8",
    )
    (omark_species_dir / "Arabidopsis_thaliana.sum").write_text(
        "#The selected clade was Viridiplantae\n",
        encoding="utf-8",
    )

    completed = _run_core(
        tmp_path,
        {
            "run_species_busco": "0",
            "run_species_omark": "1",
            "run_build_species_omark_summary": "0",
            "run_orthofinder": "0",
        },
    )

    assert completed.returncode == 0, completed.stdout + completed.stderr
    assert "Number of protein files for OMArk: 1" in completed.stdout
    assert "Skipped OMArk: Arabidopsis_thaliana_cds.fa" in completed.stdout
    assert "Translation started:" not in completed.stdout


@pytest.mark.skipif(SYSTEM_BASH_MAJOR < 4, reason="gg_genome_evolution_core.sh requires bash 4+")
@pytest.mark.parametrize("clade,hogs,compatible", [
    ("Plants", 10, True), ("Other", 10, False), ("Plants", 11, False),
])
def test_legacy_omark_reuse_checks_shared_reference(tmp_path, clade, hogs, compatible):
    workspace = _prepare_orthofinder_cleanup_inputs(tmp_path)
    output = workspace / "output/genome_evolution"
    (output / "omamer_search").mkdir(parents=True)
    for species, reference, count in [("Arabidopsis_thaliana", "Plants", 10), ("Oryza_sativa", clade, hogs)]:
        (output / "omamer_search" / f"{species}.omamer").write_text("hits\n")
        directory = output / "omark" / species
        directory.mkdir(parents=True)
        (directory / f"{species}.sum").write_text(
            f"#The selected clade was {reference}\n#Number of conserved HOGs is: {count}\n"
        )
    result = _run_core(tmp_path, {"run_species_omark": "1", "run_orthofinder": "0"})
    if compatible:
        assert result.returncode == 0, result.stdout + result.stderr
        assert result.stdout.count("Skipped OMArk:") == 2
    else:
        assert result.returncode != 0
        assert "lack a shared clade and conserved HOG count" in result.stderr
    assert not (tmp_path / "capture/omamer_queries.txt").exists()
    assert len(list((output / "omark").glob("*/*.sum"))) == 2


@pytest.mark.skipif(
    SYSTEM_BASH_MAJOR < 4, reason="gg_genome_evolution_core.sh requires bash 4+ features such as local -n"
)
def test_genome_evolution_omark_auto_downloads_database_and_summarizes_results(tmp_path: Path):
    workspace = tmp_path / "workspace"
    species_protein_dir = workspace / "input" / "species_protein"
    species_protein_dir.mkdir(parents=True)
    (species_protein_dir / "Arabidopsis_thaliana_pep.fa").write_text(
        ">Arabidopsis_thaliana_gene1\nMPEPTIDE\n",
        encoding="utf-8",
    )

    fake_db_source = tmp_path / "LUCA.h5"
    fake_db_source.write_text("fake omamer database\n", encoding="utf-8")

    completed = _run_core(
        tmp_path,
        extra_env={
            "run_species_omark": "1",
            "run_build_species_omark_summary": "1",
            "run_orthofinder": "0",
            "GG_OMARK_DB_URL": fake_db_source.resolve().as_uri(),
        },
    )

    assert completed.returncode == 0, completed.stdout + completed.stderr
    runtime_db = workspace / "downloads" / "omark" / "LUCA.h5"
    assert runtime_db.exists()
    assert runtime_db.read_text(encoding="utf-8") == "fake omamer database\n"

    omark_summary = workspace / "output" / "genome_evolution" / "omark_summary_table" / "omark_summary.tsv"
    assert omark_summary.exists()
    summary_df = pandas.read_csv(omark_summary, sep="\t")
    assert summary_df.shape[0] == 1
    assert summary_df.loc[0, "species"] == "Arabidopsis_thaliana"
    assert summary_df.loc[0, "top_detected_taxid"] == 3702

    omamer_db_paths = (tmp_path / "capture" / "omamer_db_paths.txt").read_text(encoding="utf-8").splitlines()
    assert omamer_db_paths == [str(runtime_db)]


@pytest.mark.parametrize("mode", ["protein", "cds"])
@pytest.mark.parametrize("delete_tmp", ["0", "1"])
def test_omark_query_scratch_cleanup_and_result_reuse(tmp_path, mode, delete_tmp):
    workspace = tmp_path / "workspace"
    source = workspace / "input" / f"species_{mode}" / f"Arabidopsis_thaliana_{mode}.fa"
    source.parent.mkdir(parents=True)
    source.write_text(">Arabidopsis_thaliana_gene1\n" + ("ATGTAA\n" if mode == "cds" else "MPEPTIDE\n"))
    db = tmp_path / "LUCA.h5"
    db.write_text("fake database\n")
    env = {"input_sequence_mode": mode, "run_species_omark": "1",
           "run_build_species_omark_summary": "1", "run_orthofinder": "0",
           "delete_tmp_dir": delete_tmp, "GG_OMARK_DB_URL": db.as_uri()}
    first = _run_core(tmp_path, env)
    assert first.returncode == 0, first.stdout + first.stderr
    query = Path((tmp_path / "capture/omamer_queries.txt").read_text().strip())
    assert query.parent == workspace / "output/species_tree/tmp/omamer_queries"
    assert query.exists() == (delete_tmp == "0")
    assert not list((workspace / "output/genome_evolution/omark").rglob("*.query.fa"))
    assert not (workspace / "downloads/tmp/species_genetic_code.resolved.tsv").exists()
    if mode == "cds":
        resolved = workspace / "output/species_tree/tmp/species_genetic_code.resolved.tsv"
        assert resolved.exists() == (delete_tmp == "0")
    results = {p: p.read_bytes() for p in (workspace / "output/genome_evolution").rglob("*")
               if p.is_file()}
    second = _run_core(tmp_path, env)
    assert second.returncode == 0, second.stdout + second.stderr
    assert "Skipped OMArk:" in second.stdout
    assert "Translation started:" not in second.stdout
    assert (tmp_path / "capture/omamer_queries.txt").read_text().splitlines() == [str(query)]
    assert all(p.read_bytes() == data for p, data in results.items())
    assert source.read_text().startswith(">Arabidopsis_thaliana_gene1\n")


@pytest.mark.parametrize("failed_tool", ["OMAMER", "OMARK"])
def test_omark_failure_retains_query_scratch(tmp_path, failed_tool):
    source = tmp_path / "workspace/input/species_protein/Arabidopsis_thaliana_pep.fa"
    source.parent.mkdir(parents=True)
    source.write_text(">Arabidopsis_thaliana_gene1\nMPEPTIDE\n")
    db = tmp_path / "LUCA.h5"
    db.write_text("fake database\n")
    result = _run_core(tmp_path, {"run_species_omark": "1", "run_orthofinder": "0",
                                 "GG_OMARK_DB_URL": db.as_uri(), f"GG_TEST_{failed_tool}_EXIT": "17"})
    assert result.returncode != 0
    query = Path((tmp_path / "capture/omamer_queries.txt").read_text().strip())
    assert query.read_text().startswith(">Arabidopsis_thaliana_gene1\n")
    assert not (tmp_path / "workspace/output/artifact_provenance/genome_evolution/omark.species.json").exists()
    output = tmp_path / "workspace/output/genome_evolution"
    assert not (output / ".omark-inputs.json").exists()
    retry = _run_core(tmp_path, {"run_species_omark": "1", "run_orthofinder": "0", "GG_OMARK_DB_URL": db.as_uri()})
    assert retry.returncode == 0, retry.stdout + retry.stderr
    assert (output / "omark/Arabidopsis_thaliana/Arabidopsis_thaliana.sum").stat().st_size > 0



@pytest.mark.parametrize("link_target", ["directory", "file"])
def test_omark_rejects_symlinked_query_scratch(tmp_path, link_target):
    source = tmp_path / "workspace/input/species_protein/Arabidopsis_thaliana_pep.fa"
    source.parent.mkdir(parents=True)
    source.write_text(">Arabidopsis_thaliana_gene1\nMPEPTIDE\n")
    db = tmp_path / "LUCA.h5"
    db.write_text("fake database\n")
    foreign = tmp_path / "foreign/keep.fa"
    foreign.parent.mkdir()
    foreign.write_bytes(b"keep user data\n")
    query_root = tmp_path / "workspace/output/species_tree/tmp/omamer_queries"
    query_root.parent.mkdir(parents=True)
    if link_target == "directory":
        query_root.symlink_to(foreign.parent, target_is_directory=True)
    else:
        query_root.mkdir()
        (query_root / "Arabidopsis_thaliana.query.fa").symlink_to(foreign)
    result = _run_core(tmp_path, {"run_species_omark": "1", "run_orthofinder": "0",
                                 "delete_tmp_dir": "0", "GG_OMARK_DB_URL": db.as_uri()})
    assert result.returncode != 0
    assert "Refusing symlinked OMAmer query" in result.stderr
    assert foreign.read_bytes() == b"keep user data\n"


@pytest.mark.skipif(SYSTEM_BASH_MAJOR < 4, reason="requires bash 4+")
@pytest.mark.parametrize("surviving_file", ["iq2mc.mcmctree.out", "FigTree.tre"])
def test_genome_evolution_recovers_legacy_mcmctree_before_required_output_check(tmp_path, surviving_file):
    workspace = tmp_path / "workspace"
    species_cds = workspace / "input" / "species_cds"
    directory = workspace / "output" / "species_tree" / "mcmctree_main"
    species_cds.mkdir(parents=True)
    directory.mkdir(parents=True)
    (species_cds / "Arabidopsis_thaliana_cds.fa").write_text(
        ">Arabidopsis_thaliana_gene1\nATGAAA\n", encoding="utf-8"
    )
    original = "Species tree for FigTree\n(a:0.1,(b:0.2,c:0.3):0.4);\n"
    (directory / surviving_file).write_text(original)
    settings = {"artifact_stale_policy": "stop", "input_sequence_mode": "cds",
                "run_orthofinder": "0", "species_tree_output_storage": "files"}
    result = _run_core(tmp_path, settings)
    assert result.returncode == 0, result.stdout + result.stderr
    assert "Restoring derived output" in result.stdout + result.stderr
    assert (directory / surviving_file).read_text() == original
    assert (directory / "FigTree.tre").is_file()
    assert (directory / "iq2mc.mcmctree.out").is_file()
    before = {p.name: p.read_bytes() for p in directory.iterdir() if p.is_file()}
    result = _run_core(tmp_path, settings)
    assert result.returncode == 0, result.stdout + result.stderr
    assert "Restoring derived output" not in result.stdout + result.stderr
    assert before == {p.name: p.read_bytes() for p in directory.iterdir() if p.is_file()}


def _tree_semantic_contract(text):
    from nwkit.rooting_state import ROOTING_PROPERTIES, get_rooting_info
    from nwkit.util import read_tree

    tree = read_tree(text, "auto", True, quiet=True)
    # Declaration provenance differs between ON/OFF. Compare its interpreted
    # state explicitly, and retain every other node attribute and root split.
    return {
        "rooting": get_rooting_info(tree).state,
        "root_clades": sorted(tuple(sorted(child.leaf_names())) for child in tree.children),
        "nodes": sorted(
            (tuple(sorted(node.leaf_names())),
             tuple(sorted((key, str(value)) for key, value in node.props.items()
                          if key not in ROOTING_PROPERTIES)))
            for node in tree.traverse()
        ),
    }


@pytest.mark.parametrize("changed", [
    "(a:0.1,(b:0.2,c:0.31):0.4);",
    "(b:0.2,(a:0.1,c:0.3):0.4);",
    "[&U](a:0.1,(b:0.2,c:0.3):0.4);",
    "(a:0.1,(b:0.2,d:0.3):0.4);",
    "(a:0.1,(b:0.2,c:0.3)[&&NHX:support=80]:0.4);",
])
def test_conversion_semantic_contract_rejects_branch_root_species_or_support_changes(changed):
    assert _tree_semantic_contract(changed) != _tree_semantic_contract("(a:0.1,(b:0.2,c:0.3):0.4);")


@pytest.mark.skipif(SYSTEM_BASH_MAJOR < 4, reason="requires bash 4+")
@pytest.mark.parametrize("native", [False, True])
def test_genome_evolution_recovers_conversion_sidecars_without_rerunning_dating(tmp_path, native):
    from nwkit.convert import convert_tree_text

    workspace = tmp_path / "workspace"
    species_cds = workspace / "input" / "species_cds"
    directory = workspace / "output" / "species_tree" / "mcmctree_main"
    species_cds.mkdir(parents=True)
    directory.mkdir(parents=True)
    (species_cds / "Arabidopsis_thaliana_cds.fa").write_text(
        ">Arabidopsis_thaliana_gene1\nATGAAA\n", encoding="utf-8"
    )
    figtree = "Species tree for FigTree\n(a:0.1,(b:0.2,c:0.3):0.4);\n"
    if native:
        figtree = "#NEXUS\nBEGIN TREES;\nUTREE tree_1 = [&R] (a:0.1,(b:0.2,c:0.3):0.4);\nEND;\n"
    (directory / "FigTree.tre").write_text(figtree)
    dated = "(a:0.1,(b:0.2,c:0.3)s2:0.4)s1;\n"
    (directory / "dated_species_tree.nwk").write_text(dated)
    result = _run_core(tmp_path, {
        "artifact_stale_policy": "stop", "input_sequence_mode": "cds",
        "run_orthofinder": "0", "species_tree_output_storage": "files",
    })
    assert result.returncode == 0, result.stdout + result.stderr
    assert (directory / "dated_species_tree.nwk").read_text() == dated
    actual = (directory / "mcmctree_95CI.nhx").read_text()
    # Standalone NHX uses the approved default OFF. Native NEXUS input keeps
    # its original declaration; explicit ON remains an available output API.
    assert actual == "(a:0.1,(b:0.2,c:0.3):0.4);\n"
    assert (directory / "FigTree.tre").read_text() == figtree
    for enabled in (False, True):
        converted = convert_tree_text(figtree, target="nhx", rooting_token=enabled)
        assert converted == ("[&R]" if enabled else "") + actual
        assert _tree_semantic_contract(converted) == _tree_semantic_contract(actual)
    assert (directory / "mcmctree_no95CI.nwk").is_file()
    summary = directory.parent / "species_tree_summary" / "dated_species_tree.nwk"
    assert summary.read_text() == dated


@pytest.mark.skipif(SYSTEM_BASH_MAJOR < 4, reason="requires bash 4+")
def test_genome_evolution_completes_interrupted_figtree_contract_migration(tmp_path):
    import json

    workspace = tmp_path / "workspace"
    species_cds = workspace / "input" / "species_cds"
    directory = workspace / "output" / "species_tree" / "mcmctree_main"
    parameters = directory.parent / "mcmctree_parameter_estimation"
    species_cds.mkdir(parents=True)
    directory.mkdir(parents=True)
    parameters.mkdir()
    (species_cds / "Arabidopsis_thaliana_cds.fa").write_text(
        ">Arabidopsis_thaliana_gene1\nATGAAA\n"
    )
    for name in ("iq2mc.mcmctree.ctl", "iq2mc.mcmctree.hessian", "iq2mc.rooted.nwk", "iq2mc.dummy.phy"):
        (parameters / name).write_text("historical input\n")
    from nwkit.convert import convert_tree_text

    figtree = convert_tree_text("(a:0.1,(b:0.2,c:0.3):0.4);", target="figtree")
    (directory / "FigTree.tre").write_text(figtree)
    (directory / "iq2mc.mcmctree.out").write_text(figtree)
    settings = {"artifact_stale_policy": "stop", "input_sequence_mode": "cds",
                "run_orthofinder": "0", "species_tree_output_storage": "files"}
    first = _run_core(tmp_path, settings)
    assert first.returncode == 0, first.stdout + first.stderr
    manifest = workspace / "output" / "artifact_provenance" / "genome_evolution" / "species_tree.mcmctree.json"
    payload = json.loads(manifest.read_text())
    payload["outputs"] = [entry for entry in payload["outputs"] if entry["label"] != "figtree"]
    manifest.write_text(json.dumps(payload))
    second = _run_core(tmp_path, settings)
    assert second.returncode == 0, second.stdout + second.stderr
    assert "figtree" in {entry["label"] for entry in json.loads(manifest.read_text())["outputs"]}
    assert (directory / "FigTree.tre").read_text() == figtree


@pytest.mark.skipif(SYSTEM_BASH_MAJOR < 4, reason="requires bash 4+")
@pytest.mark.parametrize("failure", ["", "source_changed", "prefix_changed", "source_symlink"])
def test_frozen_selection_prefix_is_retained_and_revalidated(tmp_path, failure):
    filtered = tmp_path / "filtered"
    filtered.mkdir()
    previous = filtered / "Orthogroups.GeneCount.selected.tsv"
    previous.write_text("Orthogroup\tA\tB\tTotal\nOG2\t2\t2\t4\n")
    digest = hashlib.sha256(previous.read_bytes()).hexdigest()
    provenance = tmp_path / "provenance"
    prefix = provenance / "orthogroup_selection_prefix" / (digest + ".tsv")
    if failure == "source_changed":
        previous.write_text("changed\n")
    if failure == "source_symlink":
        target = tmp_path / "target"
        previous.rename(target)
        previous.symlink_to(target)
    if failure == "prefix_changed":
        prefix.parent.mkdir(parents=True)
        prefix.write_text("corrupted\n")
    core = CORE_PATH.read_text()
    block = "og_selection_prefix_args=()" + core.split("og_selection_prefix_args=()", 1)[1].split(
        "og_selection_needs_update=0", 1)[0]
    program = 'set -euo pipefail\nensure_dir() { mkdir -p -- "$1"; }\ncp_out() { cp -- "$1" "$2"; }\n' + block
    env = {**os.environ, "genome_evolution_provenance_dir": str(provenance),
           "dir_orthofinder_filtered": str(filtered), "orthogroup_selection_prefix_sha256": digest}
    result = subprocess.run([BASH_FOR_TESTS, "-c", program], env=env, capture_output=True, text=True)
    if failure:
        assert result.returncode != 0
    else:
        assert result.returncode == 0, result.stdout + result.stderr
        assert prefix.read_bytes() == previous.read_bytes()
        previous.write_text("a later expanded selection\n")
        repeated = subprocess.run([BASH_FOR_TESTS, "-c", program], env=env, capture_output=True, text=True)
        assert repeated.returncode == 0, repeated.stdout + repeated.stderr
        assert hashlib.sha256(prefix.read_bytes()).hexdigest() == digest


@pytest.mark.skipif(SYSTEM_BASH_MAJOR < 4, reason="requires bash 4+")
@pytest.mark.parametrize("stale", [False, True])
@pytest.mark.parametrize("translation", ["0", "1"])
def test_selection_mode_never_reenables_frozen_inference_under_rebuild_policy(
    tmp_path, stale, translation,
):
    workspace, config = _prepare_audited_orthogroup_tree(tmp_path)
    settings = {**config, "genome_evolution_mode": "orthogroups", "artifact_stale_policy": "rebuild",
                "run_orthofinder": "1", "run_og_selection": "0"}
    first = _run_core(tmp_path, settings)
    assert first.returncode == 0, first.stdout + first.stderr
    calls = tmp_path / "capture/orthofinder_args.txt"
    assert calls.exists()
    calls.unlink()
    if stale:
        (workspace / "output/orthofinder/hog2og/Orthogroups.GeneCount.tsv").write_text("changed\n")
    tree = workspace / "output/species_tree/species_tree_summary/undated_species_tree.nwk"
    original_tree = tree.read_bytes()
    result = _run_core(tmp_path, {**settings, "genome_evolution_mode": "orthogroup_selection",
                                   "run_cds_translation": translation})
    assert not calls.exists()
    assert tree.read_bytes() == original_tree
    if stale:
        assert result.returncode != 0
    else:
        assert result.returncode == 0, result.stdout + result.stderr
        assert "run_orthofinder=0" in result.stdout
        assert f"run_cds_translation={translation}" in result.stdout


@pytest.mark.skipif(SYSTEM_BASH_MAJOR < 4, reason="requires bash 4+")
@pytest.mark.parametrize("name", ["Orthogroups_filtered", "additional-20261021", "../old", "/tmp/other", ".", "a,b"])
def test_native_catalog_namespace_is_a_bounded_basename(tmp_path, name):
    helper = WORKFLOW_DIR / "support/gg_util/01_runtime_config.sh"
    command = f'source {shlex.quote(str(helper))}; gg_orthogroup_catalog_path "$1"'
    result = subprocess.run([BASH_FOR_TESTS, "-c", command, "_", name],
        env={**os.environ, "gg_workspace_output_dir": str(tmp_path)}, capture_output=True, text=True)
    if name in {"Orthogroups_filtered", "additional-20261021"}:
        assert result.returncode == 0
        assert result.stdout.strip() == str(tmp_path / "orthofinder" / name)
    else:
        assert result.returncode != 0


@pytest.mark.skipif(SYSTEM_BASH_MAJOR < 4, reason="requires bash 4+")
def test_explicit_summary_catalog_never_falls_back_to_the_old_selection(tmp_path):
    output = tmp_path / "output"
    original = output / "orthofinder/Orthogroups_filtered"
    original.mkdir(parents=True)
    for kind in ("selected", "annotated"):
        (original / f"Orthogroups.GeneCount.{kind}.tsv").write_text("old data\n")
    summary = (WORKFLOW_DIR / "core/gg_gene_summary_core.sh").read_text()
    functions = summary.split("resolve_orthogroup_genecount_selected()", 1)[1].split(
        'file_orthogroup_genecount_selected=""', 1)[0]
    functions = "resolve_orthogroup_genecount_selected()" + functions
    helper = WORKFLOW_DIR / "support/gg_util/01_runtime_config.sh"
    command = f'source {shlex.quote(str(helper))}; ' + functions + '\nresolve_orthogroup_genecount_selected'
    env = {**os.environ, "gg_workspace_output_dir": str(output), "orthogroup_catalog_name": "additional"}
    missing = subprocess.run([BASH_FOR_TESTS, "-c", command], env=env, capture_output=True, text=True)
    assert missing.returncode != 0
    assert not missing.stdout
    target = output / "orthofinder/additional"
    target.mkdir()
    (target / "Orthogroups.GeneCount.selected.tsv").write_text("new data\n")
    found = subprocess.run([BASH_FOR_TESTS, "-c", command], env=env, capture_output=True, text=True)
    assert found.returncode == 0
    assert found.stdout.strip() == str(target / "Orthogroups.GeneCount.selected.tsv")
    assert (original / "Orthogroups.GeneCount.selected.tsv").read_text() == "old data\n"


@pytest.mark.parametrize("kind", ["selected", "annotated"])
def test_incomplete_explicit_summary_catalog_stops_before_analysis(tmp_path, kind):
    summary = (WORKFLOW_DIR / "core/gg_gene_summary_core.sh").read_text()
    body = summary.split('file_orthogroup_genecount_selected=""', 1)[1].split(
        'resolve_presence_absence_species_tree()', 1)[0]
    body = 'file_orthogroup_genecount_selected=""' + body
    prelude = 'resolve_orthogroup_genecount_selected() { return 1; }; resolve_orthogroup_genecount_annotated() { return 1; };'
    prelude += f'resolve_orthogroup_genecount_{kind}() {{ echo /present; }};'
    env = {**os.environ, "orthogroup_catalog_name": "additional", "gene_family_source": "orthogroup"}
    result = subprocess.run([BASH_FOR_TESTS, "-c", prelude + body + '\necho ANALYSIS_STARTED'],
                            env=env, capture_output=True, text=True)
    assert result.returncode == 3
    assert "catalog is incomplete" in result.stderr
    assert "ANALYSIS_STARTED" not in result.stdout


@pytest.mark.skipif(SYSTEM_BASH_MAJOR < 4, reason="requires bash 4+")
@pytest.mark.parametrize("failure", [None, "sequence", "missing", "tree", "parameters", "manifest",
                                  "missing_stamp", "legacy_stamp"])
def test_selection_uses_verified_inference_inputs_after_cds_republication(tmp_path, failure):
    workspace = tmp_path / "workspace"
    cds = workspace / "input/species_cds"
    cds.mkdir(parents=True)
    for species in ("Arabidopsis_thaliana", "Oryza_sativa"):
        (cds / f"{species}_cds.fa").write_text(f">{species}_gene1\nATGAAA\n")
    (workspace / "output/species_cds_resolved").mkdir(parents=True)
    tree = workspace / "output/species_tree/species_tree_summary/undated_species_tree.nwk"
    tree.parent.mkdir(parents=True)
    tree.write_text("(Arabidopsis_thaliana:0.1,Oryza_sativa:0.1);\n")
    settings = {"input_sequence_mode": "cds", "undated_species_tree": "astral_pep",
                "species_tree_output_storage": "files", "run_cds_translation": "1"}
    result = _run_core(tmp_path, {**settings, "genome_evolution_mode": "species_tree"})
    assert result.returncode == 0, result.stdout + result.stderr
    result = _run_core(tmp_path, {**settings, "genome_evolution_mode": "orthogroups"})
    assert result.returncode == 0, result.stdout + result.stderr
    manifest = workspace / "output/artifact_provenance/genome_evolution/orthofinder.json"
    recorded = json.loads(manifest.read_text())
    sequences = next(row for row in recorded["inputs"] if row["label"] == "species_sequences")
    frozen = workspace / sequences["path"]
    assert frozen.parent.name == "species_cds_resolved_views"
    # Republish rather than editing the inode shared with the immutable view.
    current = cds / "Arabidopsis_thaliana_cds.fa"
    replacement = cds / "replacement"
    replacement.write_text(">Arabidopsis_thaliana_gene1\nATGCCC\n")
    replacement.replace(current)
    if failure == "sequence":
        (frozen / current.name).write_text("changed frozen sequence\n")
    elif failure == "missing":
        (frozen / current.name).unlink()
    elif failure == "tree":
        tree.write_text("(Arabidopsis_thaliana:9,Oryza_sativa:9);\n")
    elif failure == "parameters":
        settings["genetic_code"] = "2"
    elif failure == "manifest":
        manifest.unlink()
    elif failure == "missing_stamp":
        (workspace / "output/species_tree/.shared_protein_input_signature").unlink()
    elif failure == "legacy_stamp":
        (workspace / "output/species_tree/.shared_protein_input_signature").write_text("legacy stamp\n")
    before = {p: (p.read_bytes(), p.stat().st_mtime_ns) for directory in (
        workspace / "output/species_tree", workspace / "output/artifact_provenance/genome_evolution")
        for p in directory.rglob("*") if p.is_file()
        and not p.is_relative_to(workspace / "output/species_tree/tmp")}
    views = set(frozen.parent.iterdir())
    calls = tmp_path / "capture/orthofinder_args.txt"
    calls.unlink()
    result = _run_core(tmp_path, {**settings, "genome_evolution_mode": "orthogroup_selection",
                                  "artifact_stale_policy": "rebuild"})
    assert not calls.exists()
    assert set(frozen.parent.iterdir()) == views
    assert all((p.read_bytes(), p.stat().st_mtime_ns) == value for p, value in before.items())
    if failure:
        assert result.returncode != 0, result.stdout + result.stderr
    else:
        assert result.returncode == 0, result.stdout + result.stderr
        assert "Orthogroup inference and selection stages finished" in result.stdout


@pytest.mark.skipif(SYSTEM_BASH_MAJOR < 4, reason="requires bash 4+")
@pytest.mark.parametrize("mode", ["orthogroups", "orthogroup_selection"])
@pytest.mark.parametrize("changed", [False, True])
def test_orthogroup_modes_verify_historical_busco_plots_without_new_rendering(tmp_path, mode, changed):
    workspace, config = _prepare_audited_orthogroup_tree(tmp_path)
    settings = {**config, "genome_evolution_mode": "orthogroups", "run_orthofinder": "1",
                "run_og_selection": "0", "artifact_stale_policy": "rebuild"}
    assert _run_core(tmp_path, settings).returncode == 0
    output = workspace / "output"
    summary = output / "species_tree/species_tree_summary"
    buscos = output / "species_protein_busco_full"
    buscos.mkdir(exist_ok=True)
    (buscos / "Arabidopsis_thaliana.busco.full.tsv").write_text("historical BUSCO input\n")
    manifest = output / "artifact_provenance/genome_evolution/species_tree.busco_plot.json"
    args = [sys.executable, str(WORKFLOW_DIR / "support/artifact_provenance.py"), "record",
            "--manifest", str(manifest), "--logical-root", str(output / ".gg_global_artifacts"),
            "--workspace-root", str(workspace), "--step", "species_tree_busco_plot",
            "--family-id", "all_buscos", "--input", f"undated_tree={summary / 'undated_species_tree.nwk'}",
            "--input", f"busco_directory={buscos}", "--parameter", "min_og_species=auto"]
    for label, name in [("pdf", "busco_cds.pdf"), ("svg", "busco_cds.svg"), ("summary", "annotation_summary.tsv")]:
        path = summary / name
        path.write_text("historical plot output\n")
        args += ["--output", f"{label}={path}"]
    subprocess.run(args, check=True, capture_output=True)
    saved = {p: (p.read_bytes(), p.stat().st_mtime_ns) for p in [manifest, *summary.iterdir()] if p.is_file()}
    if changed:
        (buscos / "Arabidopsis_thaliana.busco.full.tsv").write_text("changed BUSCO input\n")
    result = _run_core(tmp_path, {**settings, "genome_evolution_mode": mode, "run_plot_species_trees": "1"})
    assert result.returncode == (3 if changed else 0), result.stdout + result.stderr
    assert {p: (p.read_bytes(), p.stat().st_mtime_ns) for p in saved} == saved
    if not changed:
        assert "Frozen plot data and outputs verified" in result.stdout + result.stderr



@pytest.mark.skipif(SYSTEM_BASH_MAJOR < 4, reason="requires bash 4+")
@pytest.mark.parametrize("cache", ["", "preserved"])
@pytest.mark.parametrize("exclusions", ["", "excluded.txt"])
@pytest.mark.parametrize("method", ["blastp", "mmseqs2"])
def test_selection_cache_prepares_real_annotation_prerequisites_for_exclusions(
    tmp_path, cache, exclusions, method,
):
    source = tmp_path / "native"
    source.mkdir()
    for name in ("Orthogroups.tsv", "Orthogroups.GeneCount.tsv"):
        (source / name).write_text("native source\n")
    core = CORE_PATH.read_text()
    block = "og_selection_needs_annotation=1" + core.split("og_selection_needs_annotation=1", 1)[1].split(
        "og_selection_needs_update=0", 1)[0]
    start = 'if [[ ${og_selection_needs_update} -eq 1 && ${run_og_selection} -eq 1 ]]; then'
    block += start + core.split(start, 1)[1].split(
        '\nif [[ "${genome_evolution_mode}" == "orthogroups"', 1)[0]
    prelude = r"""
set -euo pipefail
og_selection_prefix_args=(); og_annotation_cache_args=(); og_exclusion_args=(); og_selection_provenance_args=()
gg_step_start() { :; }
gg_artifact_record() { :; }
ensure_dir() { mkdir -p -- "$1"; }
cp_out() { cp -- "$1" "$2"; }
gg_memory_fraction_gb() { echo 1; }
gg_artifact_add_input_if_present() { :; }
prepare_species_protein_tmp() {
  mkdir -p -- "${dir_sp_protein}"
  printf '>A_gene1\nMK\n' > "${dir_sp_protein}/A.fa"
  echo proteins >> "${capture}/prepared"
}
ensure_uniprot_sprot_blast_db() { echo blastp >> "${capture}/prepared"; echo "${capture}/real-db"; }
ensure_uniprot_sprot_mmseqs_db() { echo mmseqs2 >> "${capture}/prepared"; echo "${capture}/real-db"; }
validate_uniprot_sprot_db_prefix() { [[ "$1" == "${capture}/real-db" ]]; }
python() {
  printf '%s\0' "$@" > "${capture}/selection-argv"
}
"""
    env = {**os.environ, "capture": str(tmp_path), "orthogroup_annotation_cache_name": cache,
        "orthogroup_exclude_gene_ids": exclusions, "orthogroup_annotation_method": method,
        "og_selection_needs_update": "1", "run_og_selection": "1", "task": "selection",
        "dir_sp_protein": str(tmp_path / "proteins"), "dir_orthofinder_filtered": str(tmp_path / "new"),
        "dir_orthogroup_selection_input": str(source), "gg_workspace_dir": str(tmp_path),
        "gg_workspace_downloads_dir": str(tmp_path / "downloads"), "gg_support_dir": str(WORKFLOW_DIR / "support"),
        "min_num_gene": "4", "max_num_gene": "9930", "min_num_species": "2",
        "min_percent_species_coverage": "0", "remove_unannotated_orthogroups": "no",
        "GG_MEM_TOOL_GB": "4", "GG_TASK_CPUS": "1"}
    result = subprocess.run([BASH_FOR_TESTS, "-c", prelude + block], env=env, capture_output=True, text=True)
    assert result.returncode == 0, result.stdout + result.stderr
    argv = (tmp_path / "selection-argv").read_bytes().decode().rstrip("\0").split("\0")
    needs_search = not cache or bool(exclusions)
    assert argv[argv.index("--path_search_db") + 1] == (str(tmp_path / "real-db") if needs_search else "/dev/null")
    assert (tmp_path / "proteins/A.fa").exists() == needs_search
    if needs_search:
        assert (tmp_path / "prepared").read_text().splitlines() == ["proteins", method]
    else:
        assert not (tmp_path / "prepared").exists()



@pytest.mark.skipif(SYSTEM_BASH_MAJOR < 4, reason="requires bash 4+")
@pytest.mark.parametrize("translation", ["0", "1"])
@pytest.mark.parametrize("mode", ["orthogroups", "orthogroup_selection"])
def test_selection_mode_preserves_explicit_translation_permission(tmp_path, translation, mode):
    core = CORE_PATH.read_text()
    block = 'orthogroup_requested_stale_policy=' + core.split('orthogroup_requested_stale_policy=', 1)[1].split(
        '# Synteny-only execution', 1)[0]
    program = 'set -euo pipefail\ngg_print_entrypoint_config_vars() { printf "%s\\n" run_orthofinder run_og_selection run_cds_translation run_plot_species_trees; }\n'
    program += block + '\nprintf "%s\\n" "$run_cds_translation" "$run_plot_species_trees" "$run_orthofinder"\n'
    result = subprocess.run([BASH_FOR_TESTS, "-c", program], capture_output=True, text=True,
        env={**os.environ, "genome_evolution_mode": mode, "run_cds_translation": translation,
             "run_orthofinder": "1", "run_og_selection": "1", "run_plot_species_trees": "1"})
    assert result.returncode == 0, result.stdout + result.stderr
    assert result.stdout.splitlines() == [translation, "0", "0" if mode == "orthogroup_selection" else "1"]


@pytest.mark.parametrize(("outgroup", "found"), [("AB", True), ("A", False)])
def test_species_rooting_requires_exact_outgroup_tip(tmp_path, outgroup, found):
    text = CORE_PATH.read_text()
    start = text.index("root_species_tree() {")
    end = text.index("\n}\n", start) + 3
    (tmp_path / "tree.nwk").write_text("((AB:1,CD:1):2,(EF:1,GH:1):2);\n")
    command = (
        "set -eu\n"
        + text[start:end]
        + 'ensure_parent_dir() { mkdir -p "$(dirname "$1")"; }\n'
        + 'dir_tmp=. ; species_tree_rooting_method=outgroup ; species_tree_rooting_value="$1"\n'
        + 'root_species_tree tree.nwk rooted.nwk "test tree"\n'
    )
    result = subprocess.run(
        [BASH_FOR_TESTS, "-c", command, "bash", outgroup], cwd=tmp_path, capture_output=True, text=True
    )
    assert (result.returncode == 0) == found, result.stdout + result.stderr
    assert (tmp_path / "rooted.nwk").is_file() == found
    if not found:
        assert "Outgroup label(s) not found in leaf names: A" in result.stdout
