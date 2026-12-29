"""Read species-tree branch identifiers without interpreting them as support."""

import gzip
from contextlib import nullcontext

from Bio import Phylo


def event_species_branch(event, side):
    """Use a verified analysis-tree ID without changing original GeneRax identity."""
    return str(event.get(f'analysis_{side}_node') or event[f'generax_{side}_node']).strip().replace(' ', '_')


def read_species_tree(path):
    # Bio.Phylo normally converts numeric internal names into float confidence
    # values, losing leading zeros and precision. This documented parser mode
    # takes confidence from comments instead and preserves ALL node names.
    # Confidence is not used in either HGT context or transfer plotting.
    source = gzip.open(path, "rt", encoding="utf-8") if str(path).endswith(".gz") else nullcontext(path)
    with source as handle:
        tree = Phylo.read(handle, "newick", comments_are_confidence=True)
    aliases = set()
    for node in tree.find_clades():
        if node.name is None:
            if node.is_terminal():
                raise ValueError("Species tree contains an unnamed terminal")
            continue
        key = node.name.strip().replace(" ", "_")
        if not key or key in aliases:
            raise ValueError(f"Ambiguous species-tree label: {node.name!r}")
        aliases.add(key)
    return tree
