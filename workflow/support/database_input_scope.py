"""Logical inputs and direct producer contracts of the native scoped family database."""
from __future__ import annotations

import hashlib

from gene_family_output_store import canonical_output_path, orthogroup_id_from_name


class DatabaseInputScope:
    def __init__(self, profile, *, workspace_root=None, producer_archive=None, snapshot_store=None):
        if profile not in {"statistics-v1", "reconciliation-v1"}:
            raise ValueError(f"Unknown database input profile: {profile}")
        self.profile = profile
        self.workspace_root = workspace_root
        self.producer_archive = producer_archive
        self.snapshot_store = snapshot_store
        self.producers = {
            "stat_tree": "summary_statistics",
            "stat_branch": "summary_statistics",
            "pgls_comparison": "expression_trait_pgls",
            "csubst_scan": "csubst_scan",
            "csubst_scan_units": "csubst_scan",
            "iqtree_anc": "iqtree_anc",
        }
        if profile == "reconciliation-v1":
            self.producers.update(generax_xml="generax", stat_species_branch="summary_statistics",
                                  reconciliation_events="summary_statistics")
        self.steps = set(self.producers.values()) | {"csubst"}

    def producer(self, subdir):
        if subdir.startswith("csubst_cb_") and subdir != "csubst_cb_stats":
            return "csubst"
        return self.producers.get(subdir)

    def includes(self, subdir, name):
        if subdir == "artifact_provenance":
            family = orthogroup_id_from_name(name)
            return family is not None and name.startswith(family + ".") and name.endswith(".json") and (
                name[len(family) + 1:-5] in self.steps)
        if subdir == "pgls_comparison" and not name.endswith(".tsv"):
            return False
        return self.producer(subdir) is not None

    @staticmethod
    def logical_output(entry):
        subdir, _, name = entry["path"].partition("/")
        return "/".join(canonical_output_path(subdir, name))

    def producer_contract(self, payload):
        step = payload["step"]
        result = dict(payload)
        def consumed(entry):
            if entry.get("scope") != "logical":
                return False
            subdir, name = self.logical_output(entry).split("/", 1)
            return self.producer(subdir) == step and self.includes(subdir, name)

        for group in ("outputs", "optional_outputs"):
            result[group] = [entry for entry in payload.get(group, []) if consumed(entry)]
        return result

    @staticmethod
    def selection_key(families):
        return hashlib.sha256("\n".join(sorted(families)).encode()).hexdigest()

    def required_outputs(self, store, memo, scoped_reader):
        def subdirs():
            return tuple(s for s in store.logical_subdirs() if self.producer(s))
        def names(subdir):
            return tuple(n for n in store.file_names(subdir) if self.includes(subdir, n))

        selection = self.selection_key(store.families)
        directories = subdirs()
        memo.guard((str(store.root), "database_directories"), directories, scoped_reader(subdirs))
        required = {}
        for subdir in directories:
            selected = names(subdir)
            memo.guard((str(store.root), "collection_inventory", subdir, selection), selected,
                       scoped_reader(lambda subdir=subdir: names(subdir)))
            for name in selected:
                key = (orthogroup_id_from_name(name), self.producer(subdir))
                required.setdefault(key, set()).add(f"{subdir}/{name}")
        return required
