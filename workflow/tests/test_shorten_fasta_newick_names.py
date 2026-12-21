import gzip
import subprocess
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
SCRIPT = REPO_ROOT / "workflow" / "support" / "shorten_fasta_newick_names.py"


def _run_script(
    in_fasta: Path,
    out_fasta: Path,
    in_newick: Path,
    out_newick: Path,
    max_length: int,
    *options: str,
) -> None:
    subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            str(in_fasta),
            str(out_fasta),
            str(in_newick),
            str(out_newick),
            str(max_length),
            *options,
        ],
        check=True,
        cwd=str(REPO_ROOT),
        text=True,
        capture_output=True,
    )


def test_shorten_fasta_newick_names_rewrites_long_ids(tmp_path: Path):
    in_fasta = tmp_path / "in.fa"
    out_fasta = tmp_path / "out.fa"
    in_newick = tmp_path / "in.nwk"
    out_newick = tmp_path / "out.nwk"

    in_fasta.write_text(
        (
            ">long.name+alpha123\n"
            "ATGC\n"
            ">short\n"
            "ATGC\n"
            ">long.name+beta456\n"
            "ATGC\n"
        ),
        encoding="utf-8",
    )
    in_newick.write_text(
        "(long.name+alpha123:0.1,short:0.2,long.name+beta456:0.3);\n",
        encoding="utf-8",
    )

    _run_script(in_fasta, out_fasta, in_newick, out_newick, max_length=10)

    fasta_out = out_fasta.read_text(encoding="utf-8")
    newick_out = out_newick.read_text(encoding="utf-8")

    # NR-based suffixing: long.name+alpha123 -> long.nam_1, long.name+beta456 -> long.nam_2
    assert ">long.nam_1" in fasta_out
    assert ">long.nam_2" in fasta_out
    assert "long.name+alpha123" not in fasta_out
    assert "long.name+beta456" not in fasta_out
    assert "long.nam_1:0.1" in newick_out
    assert "long.nam_2:0.3" in newick_out
    assert "long.name+alpha123" not in newick_out
    assert "long.name+beta456" not in newick_out


def test_shorten_fasta_newick_names_keeps_inputs_when_no_long_ids(tmp_path: Path):
    in_fasta = tmp_path / "in.fa"
    out_fasta = tmp_path / "out.fa"
    in_newick = tmp_path / "in.nwk"
    out_newick = tmp_path / "out.nwk"

    fasta_text = ">sp1\nATGC\n>sp2\nATGC\n"
    newick_text = "(sp1:0.1,sp2:0.2);\n"
    in_fasta.write_text(fasta_text, encoding="utf-8")
    in_newick.write_text(newick_text, encoding="utf-8")

    _run_script(in_fasta, out_fasta, in_newick, out_newick, max_length=10)

    assert out_fasta.read_text(encoding="utf-8") == fasta_text
    assert out_newick.read_text(encoding="utf-8") == newick_text


def test_shortening_quoted_newick_tips_uses_the_same_mapping(tmp_path):
    from ete4 import Tree
    fasta, tree = tmp_path / "in.fa", tmp_path / "in.nwk"
    output, output_tree = tmp_path / "out.fa", tmp_path / "out.nwk"
    fasta.write_text(">abcdefghijk\nATG\n>short\nATG\n")
    tree.write_text("('abcdefghijk':1,short:2);\n")
    _run_script(fasta, output, tree, output_tree, 8)
    tips = set(Tree(output_tree.read_text(), parser=1).leaf_names())
    assert tips == {line[1:] for line in output.read_text().splitlines() if line.startswith(">")}
    assert tips == {"abcdef_1", "short"}


@pytest.mark.parametrize('maximum', [8, 20])
def test_shortening_preserves_crlf_sequence_bytes_and_missing_final_newline(tmp_path, maximum):
    source, tree = tmp_path / 'in.fa', tmp_path / 'in.nwk'
    output, output_tree = tmp_path / 'out.fa', tmp_path / 'out.nwk'
    data = b'>abcdefghijk\r\nAc-G\r\n>short\r\nA?TG'
    source.write_bytes(data)
    tree.write_text("('abcdefghijk':1,short:2);")
    _run_script(source, output, tree, output_tree, maximum)
    expected = data.replace(b'abcdefghijk', b'abcdef_1') if maximum == 8 else data
    assert output.read_bytes() == expected
    assert source.read_bytes() == data


def test_shortening_failure_preserves_the_existing_fasta_tree_pair(tmp_path, monkeypatch):
    import importlib.util
    path = SCRIPT.with_suffix('.py')
    spec = importlib.util.spec_from_file_location('shorten_adapter', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    source, tree = tmp_path / 'in.fa', tmp_path / 'in.nwk'
    output, output_tree = tmp_path / 'out.fa', tmp_path / 'out.nwk'
    source.write_text('>abcdefghijk\nATG\n>short\nATG\n')
    tree.write_text('(abcdefghijk:1,short:2);')
    output.write_bytes(b'previous fasta')
    output_tree.write_bytes(b'previous tree')
    def fail(_args):
        raise ValueError('tree serialization failure')
    monkeypatch.setattr(module, 'rename_main', fail)
    with pytest.raises(ValueError, match='tree serialization failure'):
        module.shorten(source, output, tree, output_tree, 8)
    assert output.read_bytes() == b'previous fasta'
    assert output_tree.read_bytes() == b'previous tree'


def test_shorten_fasta_newick_names_avoids_collisions_with_existing_ids(tmp_path: Path):
    in_fasta = tmp_path / "in.fa"
    out_fasta = tmp_path / "out.fa"
    in_newick = tmp_path / "in.nwk"
    out_newick = tmp_path / "out.nwk"

    in_fasta.write_text(
        (
            ">long.name+alpha123\n"
            "ATGC\n"
            ">long.nam_1\n"
            "ATGC\n"
            ">long.name+beta456\n"
            "ATGC\n"
        ),
        encoding="utf-8",
    )
    in_newick.write_text(
        "(long.name+alpha123:0.1,long.nam_1:0.2,long.name+beta456:0.3);\n",
        encoding="utf-8",
    )

    _run_script(in_fasta, out_fasta, in_newick, out_newick, max_length=10)

    fasta_out = out_fasta.read_text(encoding="utf-8")
    newick_out = out_newick.read_text(encoding="utf-8")

    # "long.nam_1" already exists, so generated IDs must skip to non-colliding values.
    assert ">long.nam_1" in fasta_out
    assert ">long.nam_2" in fasta_out
    assert ">long.nam_3" in fasta_out
    assert "long.name+alpha123" not in fasta_out
    assert "long.name+beta456" not in fasta_out
    assert "(long.nam_2:0.1,long.nam_1:0.2,long.nam_3:0.3);" in newick_out


@pytest.mark.parametrize("max_length", [8, 90])
def test_codeml_gzip_is_always_decoded_and_keeps_tree_labels(tmp_path, max_length):
    from ete4 import Tree

    source = tmp_path / "trimmed.fa.gz"
    tree = tmp_path / "marked.nwk"
    fasta_out = tmp_path / "codeml.fa"
    tree_out = tmp_path / "codeml.nwk"
    data = b">abcdefghijk\nATGAAA\n>B\nATGAAC\n>C\nATGAAT\n"
    source.write_bytes(gzip.compress(data))
    tree.write_text("((abcdefghijk:1,B:1)#1:2,C:3);")
    _run_script(source, fasta_out, tree, tree_out, max_length, "--paml")
    text = fasta_out.read_text()
    assert text.replace(text.splitlines()[0], ">abcdefghijk").encode() == data
    assert tree_out.read_bytes().endswith(b";\n")
    header, newick = tree_out.read_text().splitlines()
    assert header == "3 1"
    parsed = Tree(newick, parser=1)
    assert parsed.children[0].name == "#1"
    assert list(parsed.leaf_names()) == [line[1:] for line in text.splitlines() if line.startswith(">")]
    assert max(map(len, parsed.leaf_names())) <= max_length
    assert gzip.decompress(source.read_bytes()) == data


def test_damaged_gzip_does_not_publish_partial_codeml_inputs(tmp_path):
    source, tree = tmp_path / "in.fa.gz", tmp_path / "tree.nwk"
    output, out_tree = tmp_path / "out.fa", tmp_path / "out.nwk"
    source.write_bytes(gzip.compress(b">A\nATG\n>B\nCTG\n")[:-5])
    tree.write_text("(A:1,B:2);")
    for file in (output, out_tree):
        file.write_bytes(b"previous")
    with pytest.raises(subprocess.CalledProcessError):
        _run_script(source, output, tree, out_tree, 90)
    assert output.read_bytes() == out_tree.read_bytes() == b"previous"


@pytest.mark.parametrize("max_length", [8, 90])
def test_codeml_preserves_singleton_foregrounds_on_tips(tmp_path, max_length):
    from ete4 import Tree

    fasta, tree = tmp_path / "in.fa.gz", tmp_path / "in.nwk"
    output, out_tree = tmp_path / "out.fa", tmp_path / "out.nwk"
    fasta.write_bytes(gzip.compress(b">abcdefghijk\nATG\n>B\nCTG\n>C\nCCT\n"))
    tree.write_text("((abcdefghijk#1:1,B:2):3,C#1:4);")
    _run_script(fasta, output, tree, out_tree, max_length)
    names = [line[1:] for line in output.read_text().splitlines() if line.startswith(">")]
    assert names == ["abcdef_1" if max_length == 8 else "abcdefghijk", "B", "C"]
    assert list(Tree(out_tree.read_text(), parser=1).leaf_names()) == [names[0] + "#1", "B", "C#1"]


def test_codeml_rejects_marked_duplicate_tip(tmp_path):
    fasta, tree = tmp_path / "in.fa.gz", tmp_path / "in.nwk"
    fasta.write_bytes(gzip.compress(b">A\nATG\n>B\nCTG\n"))
    tree.write_text("(A:1,A#1:2);")
    with pytest.raises(subprocess.CalledProcessError):
        _run_script(fasta, tmp_path / "out.fa", tree, tmp_path / "out.nwk", 90)


def test_codeml_reads_shortened_gzip_pair_and_finishes_one_tree(tmp_path):
    source, tree = tmp_path / "in.fa.gz", tmp_path / "tree.nwk"
    output, out_tree = tmp_path / "input.fa", tmp_path / "input.nwk"
    long_id = "taxon_" + "x" * 90
    records = {
        long_id: "GCTATCGGTACAGTCCCGAGCCTGTTTAAGTACGCCATGGAACGA",
        "B": "GCCATTGGTACAGTCCCCAGCCTGTTCAAGTACGCCATGGAACGA",
        "C": "ACTATCGGCACGGTGCCGAACCTCTTCAAGTTCGCCATGGAACGT",
        "D": "ACTATCGGTACGGTACCGAACTTCTTCAAGTTCGCTATGGAGCGT",
    }
    source.write_bytes(gzip.compress("".join(f">{name}\n{seq}\n" for name, seq in records.items()).encode()))
    tree.write_text(f"(({long_id}#1:0.1,B:0.1):0.1,C:0.1,D:0.1);")
    _run_script(source, output, tree, out_tree, 90, "--paml")
    template = (SCRIPT.parent / "codeml" / "codeml_two_ratio.ctl.template").read_text()
    ctl = template.replace("__SEQFILE__", output.name).replace("__TREEFILE__", out_tree.name).replace("__ICODE__", "0")
    (tmp_path / "codeml.ctl").write_text(ctl)
    result = subprocess.run(["codeml", "codeml.ctl"], cwd=tmp_path, text=True, capture_output=True, timeout=60)
    assert result.returncode == 0, result.stderr + result.stdout[-400:]
    report = (tmp_path / "mlc").read_text()
    assert "Time used:" in report
    omegas = report.split("w (dN/dS) for branches:", 1)[1].splitlines()[0]
    assert len(omegas.split()) == 2
