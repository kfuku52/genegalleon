"""Training context and identifier boundaries for structural history."""

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "support"))
from wgd_ancestral_linkage import Gene, Genome, identifier  # noqa: E402
from wgd_multiway import Block  # noqa: E402
from wgd_rearrangements import extended  # noqa: E402


@pytest.mark.parametrize(
    "records, expected",
    [
        ([], False),
        ([(9, 25, "a"), (20, 21, "b")], True),  # Overlapping left gene and exact right boundary.
        ([(9, 10, "a"), (10, 11, "b"), (10, 24, "c"), (19, 25, "d")], False),
        ([(1, 2, "a"), (9, 10, "a"), (20, 21, "a"), (22, 23, "x")], False),
        ([(1, 2, "x"), (20, 21, "a")], False),
        ([(1, 2, "a"), (2, 3, "a"), (3, 4, "b")], True),
        ([(20, 22, "x"), (20, 21, "a"), (20, 23, "b")], True),
    ],
)
def test_extended_counts_distinct_ogs_by_start(records, expected):
    genes = [Gene(start, end, og, str(i)) for i, (start, end, og) in enumerate(records)]
    block = Block("s", 0, "copy", "chr", 10, 20, {"x"})
    assert extended(block, Genome(train={"chr": genes})) is expected


@pytest.mark.parametrize("start, end", [(0, 2048), (2048, 4096)])
def test_extended_stops_early_on_either_flank(start, end):
    class Genes:
        reads = 0

        def __len__(self):
            return 4096

        def __getitem__(self, index):
            assert isinstance(index, int), "unexpected chromosome slice"
            self.reads += 1
            assert self.reads <= 32  # Two binary searches and a few markers.
            return Gene(index, index + 1, str(index), str(index))

    block = Block("s", 0, "copy", "chr", start, end)
    assert extended(block, Genome(train={"chr": Genes()}))


@pytest.mark.parametrize("value", ["...", ".gene:1|A-B_2'", "β根🌱", "e\u0301", "，／＂"])
def test_identifier_preserves_printable_values(value):
    assert identifier(value) is value


@pytest.mark.parametrize(
    "value",
    ["", ".", "..", "a b", "a\tb", "a\n", "a,b", "a/b", "a\\b", 'a"b', "α\xa0β", "根\u200b", "a\0b", "\ud800"],
)
def test_identifier_rejects_invalid_values(value):
    with pytest.raises(ValueError) as error:
        identifier(value)
    assert error.value.args == (f"invalid identifier {value!r}",)
