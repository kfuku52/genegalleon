"""Deterministic, standard-library-only plant demo data, built from the curated input."""

import csv
import errno
import gzip
import hashlib
import itertools
import json
import os
import random
import re
import shutil
import stat
import tarfile
import tempfile
import zlib
from collections import Counter, defaultdict
from contextlib import ExitStack, contextmanager, nullcontext, suppress
from io import SEEK_END, BufferedWriter
from pathlib import Path

from workflow.support.build_minimal_test_dataset import open_text
from workflow.support.extend_real_test_dataset import (
    GeneCatalog,
    attributes,
    gff_rows,
    input_file,
    read_records,
    sha256,
)
from workflow.support.filesystem_io import strict_descendants

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[1] / "workspace/input"
RECIPE = HERE / "recipe.json"
CODONS = sorted(set(map("".join, itertools.product("ACGT", repeat=3))) - {"TAA", "TAG", "TGA"})


def rng(recipe, *keys):
    return random.Random("/".join(map(str, (recipe["seed"], *keys))))


def reverse(seq):
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def write(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8", newline="\n")


def write_table(path, header, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def convergence_panel(dest):
    """Ten dispersed positive tips, including six source-confounded losses."""
    check_destination(dest, SOURCE)
    dest.mkdir(parents=True)
    species = [f"{letter}{i:02d}" for i in range(1, 11) for letter in "FBCD"]

    def subtree(tips):
        if len(tips) == 1:
            return tips[0] + ":1"
        # Split between quartets wherever possible. F and B are always sisters.
        middle = 4 * (len(tips) // 8) if len(tips) > 4 else len(tips) // 2
        return f"({subtree(tips[:middle])},{subtree(tips[middle:])}):0.1"

    write(dest / "tree.nwk", subtree(species).rsplit(":", 1)[0] + ";\n")
    write_table(dest / "traits.tsv", ["species", "status"], [[s, int(s[0] == "F")] for s in reversed(species)])
    up = {"F01", "F03", "F06", "F07", "F10"}
    down = {"F02", "F03", "F04", "F06", "F08", "F09"}
    # OG 1 has zero recorded copies in exactly the six transcriptomes.
    write_table(
        dest / "quality.tsv",
        ["species", "source_type"],
        [[s, "transcriptome" if s in down else "genome"] for s in species],
    )
    rows = [
        ["five gains", "001", *(15 if s in up else 3 for s in species)],
        ["six losses", "1", *(0 if s in down else 3 for s in species)],
        ["all gains", "full", *(15 if s[0] == "F" else 3 for s in species)],
        ["opposing", "mixed", *(15 if s in up else 0 if s[0] == "F" else 3 for s in species)],
        ["constant", "NA", *([3] * len(species))],
        ["single gain", "NULL", *(255 if s == "F05" else 3 for s in species)],
        ["background", "nan", *(15 if s[0] == "C" else 3 for s in species)],
        ["one ancestral shift", "neutral", *(15 if int(s[1:]) <= 5 else 3 for s in species)],
    ]
    write_table(dest / "orthogroup_copy_number.tsv", ["besthit_0.95", "Orthogroup", *species], rows)


def real_loci(source, recipe, species):
    """Select one explicit isoform, preserving exon coordinates and strand."""
    settings = recipe["species"][species]
    paths = {role: input_file(source, role, species) for role in ("species_genome", "species_gff", "species_cds")}
    for kind, path in paths.items():
        if sha256(path) != settings["source"][kind]:
            raise ValueError(f"Seed checksum mismatch: {path}")
    genes = GeneCatalog(paths["species_gff"])
    genome = read_records(paths["species_genome"])
    cds = read_records(paths["species_cds"])
    exons = defaultdict(list)
    for row in gff_rows(paths["species_gff"]):
        if row[2] == "CDS":
            for tx in attributes(row[8])["Parent"].split(","):
                exons[tx].append(row)
    for family in ("yabby", "aha"):
        mapping = genes.map_cds(settings[family], species)
        for index, (original, tx) in enumerate(settings[family].items(), 1):
            locus = mapping[original]
            chrom, start, end, strand = genes.genes[locus]
            seq = genome[chrom][1].upper()
            left = max(0, start - 1 - recipe["flank_bp"])
            right = min(len(seq), end + recipe["flank_bp"])
            rows = sorted(exons[tx], key=lambda r: int(r[3]), reverse=strand == "-")
            blocks = []
            dna = ""
            for row in rows:
                a, b = int(row[3]), int(row[4])
                if (
                    row[0] != chrom
                    or row[6] != strand
                    or locus not in genes.row_roots(row)
                    or not start <= a <= b <= end
                ):
                    raise ValueError(f"Invalid exon for {original}")
                segment = seq[a - 1 : b]
                blocks.append((a - left, b - left))
                dna += segment if strand == "+" else reverse(segment)
            target = cds[original][1].upper()
            if not dna or len(dna) != len(target) or any(y != "N" and x != y for x, y in zip(dna, target, strict=True)):
                raise ValueError(f"Genome/CDS mismatch: {original}")
            yield f"{family.upper()}{index:02}", dna, seq[left:right], strand, blocks, original, chrom, left + 1, right


def simulated(recipe, key, variant=None):
    """Matched artificial single-copy markers with reproducible sequence divergence."""
    base = rng(recipe, key)
    codons = base.choices(CODONS, k=318)
    if variant:
        r = rng(recipe, key, variant)
        for i in r.sample(range(len(codons)), 24):
            codons[i] = r.choice(CODONS)
    return "ATG" + "".join(codons) + "TAA"


def model(contig, name, strand, blocks):
    left = min(a for a, _ in blocks)
    right = max(b for _, b in blocks)

    def feature(kind, start, end, phase, fields):
        return f"{contig}\tGGdemo\t{kind}\t{start}\t{end}\t.\t{strand}\t{phase}\t{fields}\n"

    text = feature("gene", left, right, ".", f"ID=gene_{name}")
    text += feature("mRNA", left, right, ".", f"ID={name};Parent=gene_{name}")
    size = 0
    for a, b in blocks:
        text += feature("CDS", a, b, (-size) % 3, f"Parent={name}")
        size += b - a + 1
    return text


def expression(root, recipe, species, records):
    samples = [f"tissue{t + 1}_{n + 1}" for t in range(recipe["tissues"]) for n in range(recipe["replicates"])]
    names = sorted(records)
    rates = {}
    counts = []
    for gene in names:
        level = rng(recipe, "level", gene).uniform(1, 4) * rng(recipe, "species", species, gene).uniform(0.8, 1.2)
        for sample in samples:
            tissue = sample.split("_")[0]
            effect = rng(recipe, "tissue", gene, tissue).uniform(0.5, 2)
            noise = rng(recipe, "replicate", species, gene, sample).uniform(0.88, 1.12)
            reads = round(level * effect * noise * len(records[gene]))
            rates[gene, sample] = reads / len(records[gene])
            counts.append([f"{species}_gene_{gene}", sample, reads])
    totals = {s: sum(rates[k, s] for k in names) for s in samples}
    write_table(
        root / f"input/species_expression/{species}_tpm.tsv",
        ["gene_id", *samples],
        [[f"{species}_gene_{k}", *[f"{rates[k, s] * 1e6 / totals[s]:.6f}" for s in samples]] for k in names],
    )
    write_table(root / f"truth/counts/{species}.tsv", ["gene_id", "sample", "count"], counts)
    if species != recipe["read_species"]:
        return
    # A single species, with single-copy transcripts that can be mapped back to truth.
    genes = [k for k in names if k.startswith("Marker")]
    truth = []
    for n, sample in enumerate(samples[:2], 1):
        r = rng(recipe, "fragments", sample)
        library = f"{species}_lib{n}"
        pairs = r.choices(genes, weights=[rates[k, sample] * len(records[k]) for k in genes], k=recipe["read_pairs"])
        frequencies = Counter(pairs)
        truth.extend([library, k, frequencies[k]] for k in genes)
        # Keep r.choices ahead of fragment sampling to preserve the seeded v1 data.
        directory = root / f"input/species_rnaseq/{species}"
        directory.mkdir(parents=True, exist_ok=True)
        with ExitStack() as stack:
            writers = []
            for side in (1, 2):
                file = stack.enter_context((directory / f"{library}_{side}.fastq.gz").open("wb"))
                stream = gzip.GzipFile(filename="", mode="wb", compresslevel=6, fileobj=file, mtime=0)
                writers.append(stack.enter_context(BufferedWriter(stream, buffer_size=65536)))
            for i, gene in enumerate(pairs):
                seq = records[gene]
                size = r.randint(220, 320)
                first = r.randrange(len(seq) - size + 1)
                part = seq[first : first + size]
                for side, read in enumerate((part[:100], reverse(part[-100:]))):
                    writers[side].write(f"@{library}.{i}/{side + 1}\n{read}\n+\n{'I' * 100}\n".encode())
    write_table(root / "truth/fragments.tsv", ["library", "gene", "pairs"], truth)


def fractionation(root, recipe):
    directory = root / "fractionation/input"
    for sp, contigs in [("Target_species", ["target_chr"]), ("Query_species", ["query_a", "query_b"])]:
        fasta = ""
        gff = "##gff-version 3\n"
        for c, contig in enumerate(contigs):
            for i in range(8):
                gene = f"{sp[0]}{c + 1}_{i + 1}"
                seq = simulated(recipe, f"block{i}")[:303] + "TAA"
                fasta += f">{gene}\n{seq}\n"
                gff += f"{contig}\tGGdemo\tmRNA\t{i * 1000 + 1}\t{i * 1000 + len(seq)}\t.\t+\t.\tID={gene}\n"
        write(directory / f"species_cds/{sp}.cds.fa", fasta)
        write(directory / f"species_gff/{sp}.gff3", gff)
    write(
        directory / "fractionation_bias_pairs.tsv",
        "analysis_id\ttarget_species\tquery_species\tquota\twindow_size\nsynthetic\tTarget_species\tQuery_species\t1:2\t4\n",
    )


def generate(root, recipe, source):
    species = sorted(recipe["species"])
    if sorted(re.findall(r"[A-Z][a-z]+_[a-z]+", recipe["species_tree"])) != species:
        raise ValueError("Species tree and recipe disagree")
    if (
        recipe["version"] != 1
        or recipe["read_species"] not in species
        or not all(re.fullmatch(r"[A-Z][a-z]+_[a-z]+", sp) for sp in species)
    ):
        raise ValueError("Invalid demo specification or species")
    if (
        any(
            type(recipe[k]) is not int or recipe[k] < 1
            for k in ("read_pairs", "marker_families", "tissues", "replicates", "flank_bp")
        )
        or recipe["tissues"] * recipe["replicates"] < 2
    ):
        raise ValueError("Expected positive sizes and at least two samples")
    write(root / "recipe.json", json.dumps(recipe, indent=2) + "\n")
    manifest = []
    origin = []
    query = []
    for n, sp in enumerate(species):
        records = {}
        genome = ""
        gff = "##gff-version 3\n"
        for gene, seq, region, strand, blocks, original, chrom, start, end in real_loci(source, recipe, sp):
            records[gene] = seq
            contig = f"window{gene}"
            genome += f">{contig}\n{region}\n"
            gff += model(contig, gene, strand, blocks)
            origin.append([sp, gene, original, chrom, start, end, strand])
            if gene.startswith("YABBY"):
                query.append(f"{sp}_gene_{gene}")
        markers = [(f"Marker{i:02}", i) for i in range(recipe["marker_families"])]
        if n != 0:  # known loss and duplication, independent of the real gene family
            markers.append(("VariableA", "variable"))
        if n == 1:
            markers.append(("VariableB", "variable"))
        for gene, key in markers:
            seq = simulated(recipe, key, sp + gene)
            records[gene] = seq
            contig = f"synthetic{gene}"
            genome += f">{contig}\n{seq}\n"
            gff += model(contig, gene, "+", [(1, len(seq))])
            origin.append([sp, gene, "simulated", contig, 1, len(seq), "+"])
        files = {
            "cds": (f"{sp}.cds.fa", "".join(f">{k}\n{seq}\n" for k, seq in records.items())),
            "gff": (f"{sp}.gff3", gff),
            "genome": (f"{sp}.genome.fa", genome),
        }
        for name, text in files.values():
            write(root / "assets" / name, text)
        names = [name for name, _ in files.values()]
        manifest.append(["local", sp, sp, *["/workspace/assets/" + name for name in names], *names])
        expression(root, recipe, sp, records)
    write_table(
        root / "input/input_generation/local.tsv",
        [
            "provider",
            "id",
            "species_key",
            "local_cds_path",
            "local_gff_path",
            "local_genome_path",
            "cds_filename",
            "gff_filename",
            "genome_filename",
        ],
        manifest,
    )
    write_table(root / "truth/loci.tsv", ["species", "gene", "origin", "chrom", "start", "end", "strand"], origin)
    write(root / "input/query_gene/YABBY", "\n".join(query) + "\n")
    write_table(
        root / "truth/species_trait.tsv",
        ["species", "is_carnivorous", "simulated_trait"],
        [[sp, recipe["species"][sp]["trait"], f"{rng(recipe, 'trait', sp).random():.6f}"] for sp in species],
    )
    write(root / "truth/dated_species_tree.nwk", recipe["species_tree"] + "\n")
    shutil.copyfile(HERE.parent / "tests/fixtures/species_taxonomy/lineages.json", root / "truth/lineages.json")
    fractionation(root, recipe)
    write_table(
        root / "truth/synteny.tsv",
        ["target_gene", "query_genes"],
        [[f"T1_{i}", f"Q{j}_{i}"] for i in range(1, 9) for j in (1, 2)],
    )
    shutil.copyfile(HERE / "DATA.md", root / "README.md")
    write(root / "manifest.json", json.dumps(inventory(root), indent=2, sort_keys=True) + "\n")


def _regular_files(paths):
    """Check each member just before use, after reads of earlier members."""
    for path in paths:
        info = path.lstat()
        if stat.S_ISLNK(info.st_mode):
            raise ValueError("Demo data must not contain symbolic links")
        if stat.S_ISREG(info.st_mode):
            yield path, info.st_size
        elif not stat.S_ISDIR(info.st_mode):
            raise ValueError(f"Expected a regular file or directory in demo data: {path}")


def _inventory(root, paths, *, read_metadata=False):
    checksums = {}
    manifest = recipe = None
    for path, _ in _regular_files(paths):
        name = path.relative_to(root).as_posix()
        if name == "manifest.json":
            if read_metadata:
                manifest = path.read_text()
        elif read_metadata and name == "recipe.json":
            # Parse the same bytes we hash, without reopening the path later.
            recipe = path.read_bytes()
            checksums[name] = hashlib.sha256(recipe).hexdigest()
        else:
            checksums[name] = sha256(path)
    return checksums, manifest, recipe


def inventory(root):
    return _inventory(root, strict_descendants(root))[0]


def verify(root):
    paths = strict_descendants(root)
    expected = {
        "assets",
        "truth",
        "input",
        "fractionation",
        "fractionation/input",
        "README.md",
        "recipe.json",
        "manifest.json",
    }
    parents = {root, root / "fractionation"}
    if {p.relative_to(root).as_posix() for p in paths if p.parent in parents} != expected:
        # Preserve specific stat and link errors even for unexpected members.
        for _ in _regular_files(paths):
            pass
        raise ValueError("Expected fresh demo data")
    checksums, manifest, recipe_data = _inventory(root, paths, read_metadata=True)
    require(manifest is not None and recipe_data is not None, "Expected fresh demo data")
    if checksums != json.loads(manifest):
        raise ValueError("Demo file inventory or checksum mismatch")
    recipe = json.loads(recipe_data.decode())
    check_inputs(root, recipe)
    return recipe


def check_destination(dest, *sources):
    if dest.exists() or dest.is_symlink() or any(dest.resolve().is_relative_to(src.resolve()) for src in sources):
        raise ValueError(f"Choose a new destination outside the source dataset: {dest}")


def rebuild(dest, recipe=RECIPE, source=SOURCE, *, archive=None):
    check_destination(dest, source)
    if archive:
        check_destination(archive, source, dest)
        require(not dest.resolve().is_relative_to(archive.resolve()), "Archive cannot contain the dataset directory")
    dest.parent.mkdir(exist_ok=True, parents=True)
    with _archive_layer(tempfile.TemporaryDirectory(dir=dest.parent)) as td:
        root = Path(td) / "data"
        generate(root, json.loads(recipe.read_text()), source)
        verified = verify(root)
        _publish_directory(root, dest, archive)
        return verified


def table(path):
    with open_text(path) as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    if not rows:
        raise ValueError(f"Empty table: {path}")
    return rows


def require(condition, message):
    if not condition:
        raise ValueError(message)


def check_model(root, sp):
    """Independently reconstruct spliced CDS in transcription order."""
    genome = read_records(root / f"assets/{sp}.genome.fa")
    cds = read_records(root / f"assets/{sp}.cds.fa")
    genes = {}
    transcripts = {}
    sequences = defaultdict(str)
    for row in gff_rows(root / f"assets/{sp}.gff3"):
        chrom, _, kind, start, end, _, strand, phase, fields = row
        a, b = int(start), int(end)
        seq = genome[chrom][1]
        require(1 <= a <= b <= len(seq) and strand in ("+", "-"), f"Invalid coordinates in {sp}")
        attr = attributes(fields)
        if kind == "gene":
            genes[attr["ID"]] = (chrom, strand, a, b)
        elif kind == "mRNA":
            tx = attr["ID"]
            transcripts[tx] = genes[attr["Parent"]]
            require(
                attr["Parent"] == "gene_" + tx and transcripts[tx] == (chrom, strand, a, b), f"Invalid parent for {tx}"
            )
        elif kind == "CDS":
            tx = attr["Parent"]
            ref, direction, left, right = transcripts[tx]
            require(
                ref == chrom
                and direction == strand
                and left <= a <= b <= right
                and int(phase) == (-len(sequences[tx])) % 3,
                f"Invalid exon or phase for {tx}",
            )
            segment = seq[a - 1 : b]
            sequences[tx] += segment if strand == "+" else reverse(segment)
    require(
        sequences == {k: v[1] for k, v in cds.items()} and len(genes) == len(transcripts) == len(cds),
        f"GFF/CDS mismatch in {sp}",
    )
    return {f"{sp}_gene_{k}": len(seq) for k, seq in sequences.items()}


def check_inputs(root, recipe):
    species = sorted(recipe["species"])
    require(
        recipe["version"] == 1
        and all(re.fullmatch(r"[A-Z][a-z]+_[a-z]+", sp) for sp in species)
        and recipe["read_species"] in species,
        "Invalid recipe",
    )
    local = table(root / "input/input_generation/local.tsv")
    require([x["species_key"] for x in local] == species, "Invalid local manifest")
    for row in local:
        for role, suffix in (("cds", "cds.fa"), ("gff", "gff3"), ("genome", "genome.fa")):
            name = f"{row['species_key']}.{suffix}"
            require(
                row[role + "_filename"] == name and row["local_" + role + "_path"] == "/workspace/assets/" + name,
                "Invalid local path",
            )
    queries = set()
    for sp in species:
        lengths = check_model(root, sp)
        queries.update(k for k in lengths if "_gene_YABBY" in k)
        rows = table(root / f"input/species_expression/{sp}_tpm.tsv")
        require(len(rows) == len(lengths) and {r["gene_id"] for r in rows} == lengths.keys(), f"Expression IDs in {sp}")
        counts = {(r["gene_id"], r["sample"]): int(r["count"]) for r in table(root / f"truth/counts/{sp}.tsv")}
        for sample in rows[0].keys() - {"gene_id"}:
            rates = {k: counts[k, sample] / size for k, size in lengths.items()}
            total = sum(rates.values())
            require(
                all(abs(float(r[sample]) - rates[r["gene_id"]] * 1e6 / total) < 1e-6 for r in rows),
                f"Invalid TPM in {sp}",
            )
    require(sorted(queries) == sorted((root / "input/query_gene/YABBY").read_text().splitlines()), "Invalid YABBY IDs")
    sp = recipe["read_species"]
    fragments = table(root / "truth/fragments.tsv")
    for n in (1, 2):
        lib = f"{sp}_lib{n}"
        size = sum(int(r["pairs"]) for r in fragments if r["library"] == lib)
        require(size == recipe["read_pairs"], f"Unexpected fragment count in {lib}")
        for side in (1, 2):
            path = root / f"input/species_rnaseq/{sp}/{lib}_{side}.fastq.gz"
            with gzip.open(path, "rt") as stream:
                for i in range(size):
                    require(stream.readline().strip() == f"@{lib}.{i}/{side}", f"Read ID in {lib}")
                    seq = stream.readline().strip()
                    require(
                        len(seq) == 100
                        and stream.readline().strip() == "+"
                        and len(stream.readline().strip()) == len(seq),
                        f"FASTQ in {lib}",
                    )
                require(not stream.readline(), f"Extra reads in {lib}")


def pack(root, dest):
    check_destination(dest, root, SOURCE)
    verify(root)
    _write_archive(root, dest)


@contextmanager
def _archive_layer(manager):
    """Report close failures unless an earlier error is already propagating."""
    resource = manager.__enter__()
    try:
        yield resource
    except BaseException as exc:
        # A full disk can cause both the write and the final flush to fail.
        with suppress(Exception):
            manager.__exit__(type(exc), exc, exc.__traceback__)
        raise
    else:
        manager.__exit__(None, None, None)


def _write_archive(root, dest):
    with _stage_archive(root, dest) as staged:
        os.link(staged, dest)


@contextmanager
def _stage_archive(root, dest):
    dest.parent.mkdir(parents=True, exist_ok=True)
    paths = strict_descendants(root)
    with _archive_layer(tempfile.TemporaryDirectory(dir=dest.parent)) as td:
        staged = Path(td) / "archive"
        with (
            _archive_layer(staged.open("xb")) as raw,
            _archive_layer(gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0, compresslevel=9)) as zipped,
            _archive_layer(tarfile.open(fileobj=zipped, mode="w|")) as tar,
        ):
            for path, size in _regular_files(paths):
                member = tarfile.TarInfo(path.relative_to(root).as_posix())
                member.size = size
                with _archive_layer(path.open("rb")) as stream:
                    tar.addfile(member, stream)
        yield staged


def _publish_directory(data, dest, archive=None):
    with _stage_archive(data, archive) if archive else nullcontext() as staged:
        # Reserve the name exclusively. A bare rename can replace an empty directory.
        dest.mkdir()
        reserved = dest.lstat()
        linked = False
        try:
            if archive:
                os.link(staged, archive)
                linked = True
                if not os.path.samestat(reserved, dest.lstat()):
                    raise FileExistsError(errno.EEXIST, "File exists", dest)
            data.rename(dest)
        except BaseException:
            # Remove only our own entries and preserve the publication error.
            if linked:
                with suppress(OSError):
                    if os.path.samestat(staged.stat(), archive.lstat()):
                        archive.unlink()
            with suppress(OSError):
                if os.path.samestat(reserved, dest.lstat()):
                    dest.rmdir()
            raise


def _extract_archive(archive, root):
    """Only unpack regular data files, even on Python versions without tar filters."""
    with tarfile.open(archive, "r:gz") as tar:
        for member in tar:
            path = Path(member.name)
            if not member.isfile() or path.is_absolute() or ".." in path.parts:
                raise ValueError(f"Invalid demo archive member: {member.name}")
            target = root / path
            target.parent.mkdir(parents=True, exist_ok=True)
            with tar.extractfile(member) as src, target.open("xb") as dest:
                shutil.copyfileobj(src, dest)
        # tarfile also stops on a malformed later header, before checking the gzip trailer.
        tar.fileobj.seek(tar.offset)
        end = bytes(2 * tarfile.BLOCKSIZE)
        if tar.fileobj.read(len(end)) != end:
            raise tarfile.ReadError("invalid or truncated tar end marker")
        tar.fileobj.seek(0, SEEK_END)


def unpack(archive, root):
    """Publish a new demo directory only after extraction and verification succeed."""
    if root.exists() or root.is_symlink():
        raise FileExistsError(errno.EEXIST, "File exists", root)
    with _archive_layer(tempfile.TemporaryDirectory(dir=root.parent)) as td:
        data = Path(td) / "data"
        data.mkdir()
        try:
            _extract_archive(archive, data)
        except (tarfile.TarError, gzip.BadGzipFile, EOFError, zlib.error) as exc:
            raise ValueError(f"Invalid demo archive {archive}: {exc}") from exc
        recipe = verify(data)
        _publish_directory(data, root)
        return recipe
