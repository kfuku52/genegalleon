"""Check the compact benchmark's comparison across independent worker directories."""
import json
import shutil

import pytest

from workflow.benchmarks import benchmark_zip_readers as benchmark
from workflow.support import gene_family_output_store as store


def test_compact_benchmark_validates_both_indexes_before_comparing_copies(tmp_path):
    seed = tmp_path / 'seed'
    benchmark.prepare_fixture(seed, 'compact-small', store)
    fingerprints = []
    for name in ('first', 'second'):
        root = shutil.copytree(seed / 'families', tmp_path / name)
        with benchmark.fixed_wall_clock():
            store.compact_archives(root, 'orthogroup')
        fingerprints.append(benchmark.fingerprint_archive(root, store))
    assert fingerprints[0] == fingerprints[1]

    # A mismatch between indexes is caught by the existing deep verification.
    state = store.GeneFamilyOutputStore(root).archive_root
    family = next((state / store.INDEX_DIR_NAME).glob('*.json'))
    subdir = next((state / store.SUBDIR_INDEX_DIR_NAME).glob('*.json'))
    member = next(iter(json.loads(family.read_bytes())['artifacts']))
    for path in (family, subdir):
        index = json.loads(path.read_bytes())
        index['artifacts'][member]['zip_signature'][1] += 1
        path.write_text(json.dumps(index))
        if path == family:
            with pytest.raises(store.ArchiveStoreError, match='metadata disagree'):
                benchmark.fingerprint_archive(root, store)

    # Even when the two indexes agree, their identity must match the published file.
    with pytest.raises(ValueError, match='ZIP signature'):
        benchmark.fingerprint_archive(root, store)
