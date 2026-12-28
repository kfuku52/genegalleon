"""Dependency-free tests of the genomic CDS admission contract."""

import argparse
import csv
import gzip
import hashlib
import json
import sys
import tempfile
import unittest
from importlib import import_module
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "support"))
policy = import_module("short_cds_policy")


def candidate(size=90, identifier="t", source="OrionGeno", *, partial=False):
    return dict(candidate_id=identifier, source_transcript_id=identifier, seqid="c", strand="-",
                blocks=[[300, 340, 0], [10, size - 30, 2]], coding_key=identifier,
                cds="ATG" + "GCT" * (size // 3 - 2) + "TGA", source_annotation_sources=[source],
                quality=dict(valid_orf=not partial, usable=True, partial=partial))


class ShortCdsPolicy(unittest.TestCase):
    def test_stop_inclusive_boundary_and_disable(self):
        audit = []
        for size, expected in ((6, False), (90, False), (93, True), (96, True)):
            self.assertEqual(policy.allows({}, "S", "test", candidate(size), audit), expected)
        self.assertEqual([row[policy.FIELDS.index("cds_nt")] for row in audit], [6, 90])
        self.assertTrue(policy.allows(policy.freeze(0), "S", "test", candidate(6)))
        self.assertTrue(policy.allows(policy.freeze(90), "S", "test", candidate(90)))
        self.assertFalse(policy.allows(policy.freeze(94), "S", "test", candidate(93)))
        self.assertFalse(policy.allows({"min_intron": 4}, "S", "test", candidate(90)))

    def test_cli_and_invalid_floors(self):
        parser = argparse.ArgumentParser()
        policy.add_arguments(parser)
        self.assertEqual(parser.parse_args([]).min_cds_nt, 93)
        self.assertEqual(parser.parse_args(["--min-cds-nt", "0"]).min_cds_nt, 0)
        for value in (-1, 2.5, False, None, "", "-1", "3.0", "+93", "1_2"):
            with self.subTest(value=value), self.assertRaises(ValueError):
                policy.freeze(value)

    def test_exact_exception_is_scoped_audited_and_frozen(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "review.tsv"
            row = candidate()
            key = hashlib.sha256(row["cds"].encode()).hexdigest()
            path.write_text(f"species\tcds_sha256\tjustification\nS\t{key}\treviewed peptide P17\n")
            settings = policy.freeze(93, path)
            policy.verify(settings)
            audit = []
            self.assertTrue(policy.allows(settings, "S", "native", row, audit))
            self.assertFalse(policy.allows(settings, "T", "native", row, audit))
            altered = {**row, "cds": row["cds"].replace("GCT", "GCA", 1)}
            self.assertFalse(policy.allows(settings, "S", "rescued", altered, audit, support={"donors": ["D"]}))
            policy.write(directory, audit)
            with (Path(directory) / policy.AUDIT).open(newline="") as handle:
                keep, other, changed = csv.DictReader(handle, delimiter="\t")
            self.assertEqual((keep["decision"], keep["justification"], keep["cds_sha256"]),
                             ("allow", "reviewed peptide P17", key))
            self.assertEqual((other["decision"], other["support"], other["justification"]), ("withhold", "none", ""))
            self.assertEqual(json.loads(changed["support"]), {"donors": ["D"]})
            self.assertEqual(json.loads(keep["blocks_0based_half_open"]), row["blocks"])
            path.write_text(path.read_text().replace("P17", "P18"))
            with self.assertRaisesRegex(ValueError, "changed"):
                policy.verify(settings)

    def test_combined_audit_preserves_support_and_has_one_header(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            worker = root / 'worker'
            worker.mkdir()
            records = []
            policy.allows({}, 'S', 'rescue', candidate(), records, support={'donor': 'D'})
            policy.write(worker, records)
            policy.write(root, records, include=[root / 'historical', worker])
            with (root / policy.AUDIT).open(newline='') as handle:
                first, second = csv.DictReader(handle, delimiter='\t')
            self.assertEqual(first, second)
            self.assertEqual(json.loads(first['support']), {'donor': 'D'})

    def test_invalid_or_duplicate_reviews_fail_closed(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "review.tsv"
            header = "species\tcds_sha256\tjustification\n"
            row = "S\t" + "a" * 64 + "\treviewed\n"
            for data in ("", header + row * 2, header + row.replace("reviewed", " "),
                         header + "S\t*\tall\n", header + row.replace("S\t", "\t")):
                path.write_text(data)
                with self.assertRaises(ValueError):
                    policy.freeze(93, path)

    def test_frozen_predictions_cannot_return_via_baseline_or_alternative(self):
        public = candidate(60, "public", "RefSeq")
        partial = candidate(60, "fragment", partial=True)
        old = candidate(90, "previous", "genegalleon_rescue")
        alternative = dict(candidate(87, "alternative", "genegalleon_rescue"),
                           rescue_alternative_coding_path=True, support={"donors": ["a", "b"]})
        long = candidate(93, "boundary")
        catalog = dict(species="S", summary={}, loci=[
            dict(candidates=[old, long, alternative], source_baseline_candidate_id="previous"),
            dict(candidates=[partial, public]), dict(candidates=[candidate(60, "only")])])
        audit = []
        policy.filter_catalog(catalog, {}, audit)
        self.assertEqual([g["candidates"] for g in catalog["loci"]], [[long], [partial, public]])
        self.assertNotIn("source_baseline_candidate_id", catalog["loci"][0])
        self.assertEqual(catalog["withheld_short_transcripts"], ["previous", "alternative", "only"])
        self.assertEqual(len(audit), 3)

    def test_prune_shared_children_preserves_public_path_and_embedded_fasta(self):
        prune = import_module("short_cds_gff").prune
        def feature(kind, attributes):
            return f"chr\tOrionGeno\t{kind}\t1\t90\t.\t+\t.\t{attributes}\n"
        lines = [feature("gene", "ID=g"), feature("mRNA", "ID=short;Parent=g"),
                 feature("mRNA", "ID=long;Parent=g"), feature("exon", "Parent=short,long"),
                 feature("CDS", "Parent=short"), feature("CDS", "Parent=long"),
                 feature("gene", "ID=orphan"), feature("mRNA", "ID=alone;Parent=orphan"),
                 "##FASTA\n", ">short\n", "ACGT\n"]
        expected = [lines[0], lines[2], feature("exon", "Parent=long"), lines[5], *lines[-3:]]
        self.assertEqual(list(prune(lines, {"short", "alone"})), expected)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "source.gff3.gz"
            path.write_bytes(gzip.compress("".join(lines).encode()))
            filtered = import_module("short_cds_gff").filtered_lines
            self.assertEqual(list(filtered(path, {"short", "alone"})), expected)
            self.assertEqual(list(filtered(path, set())), lines)

    def test_public_partial_and_mixed_cds_are_never_reinterpreted_as_predictions(self):
        gff = import_module("short_cds_gff")
        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory) / "source.gff3"
            source.write_text(
                "c\tRefSeq\tCDS\t1\t60\t.\t+\t0\tParent=public\n"
                "c\tOrionGeno\tmRNA\t1\t60\t.\t+\t.\tID=partial;partial=true\n"
                "c\tOrionGeno\tCDS\t1\t60\t.\t+\t0\tParent=partial\n"
                "c\tOrionGeno\tCDS\t1\t30\t.\t+\t0\tParent=mixed\n"
                "c\tRefSeq\tCDS\t61\t90\t.\t+\t0\tParent=mixed\n")
            audit = []
            self.assertEqual(gff.evaluate(source, None, "S", 1, {}, audit), {})
            self.assertEqual(audit, [])
