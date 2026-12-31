"""Prepare a checked, reusable nucleotide reference from Rfam seed alignments."""

import argparse
import fcntl
import hashlib
import json
import tempfile
import time
import urllib.request
from pathlib import Path

# Data checksums, not executable dependencies. Do not silently mix Rfam releases.
SEEDS = {
    "RF00001": "18f91da6b0d9a668caf3d50849db437584140923e5477f7b21ed59453100f77c",
    "RF00002": "d70a3a4a76d2f351b7f8a3704c0eaa3ff6083dc5f508c21f5526f32f313d2b5c",
    "RF01960": "76f7bfa55107abc2fc00af545343b74ccbb29d32660aaeb7e9138f9529c1dfd3",
    "RF02543": "3076e20f9f5e5263633ff5830769ad66a13b8552189cd59ac2b7e20ecb131cb6",
}
URL = "https://rfam.org/family/{}/alignment/stockholm"
LIMIT = 8 << 20
REFERENCE_SHA256 = 'e1a486fd4578d8abc1304fd1dc9cb78d4d572b88b2994f2afe0c2407e14e9ae1'


def download(accession):
    url = URL.format(accession)
    for delay in (1, 3, None):
        try:
            with urllib.request.urlopen(url, timeout=90) as response:
                return response.read(LIMIT + 1)
        except OSError:
            if delay is None:
                raise
            time.sleep(delay)


def sequences(accession, data):
    lines = data.decode("utf-8").strip().splitlines()
    if not lines or lines[0] != "# STOCKHOLM 1.0" or lines[-1] != "//":
        raise ValueError(f"Incomplete Rfam alignment for {accession}")
    records = {}
    family = size = None
    for line in lines[1:-1]:
        if line.startswith("#=GF AC "):
            family = line.split()[2]
        elif line.startswith("#=GF SQ "):
            size = int(line.split()[2])
        elif line.strip() and not line.startswith("#"):
            name, seq = line.split()
            records.setdefault(name, []).append(seq)
    if family != accession or not records or len(records) != size:
        raise ValueError(f"Unexpected Rfam family or sequence count for {accession}")
    for name, parts in records.items():
        seq = "".join(parts).upper().translate(str.maketrans("U", "T", "-."))
        if not seq or set(seq) - set("ACGTRYSWKMBDHVN"):
            raise ValueError(f"Invalid seed sequence for {accession}")
        yield f"{accession}_{name}", seq


def prepare(cache):
    cache = Path(cache).resolve()
    cache.mkdir(parents=True, exist_ok=True)
    identity = hashlib.sha256(json.dumps([1, SEEDS]).encode()).hexdigest()
    dest = cache / identity
    path = dest / "reference.fa"
    with (cache / ".rfam.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if not dest.exists():
            with tempfile.TemporaryDirectory(dir=cache) as tmp:
                stage = Path(tmp) / "snapshot"
                stage.mkdir()
                seen = set()
                with (stage / path.name).open("xb") as stream:
                    for accession, checksum in SEEDS.items():
                        data = download(accession)
                        if hashlib.sha256(data).hexdigest() != checksum:
                            raise ValueError(f"Rfam checksum mismatch for {accession}. "
                                             "Check the release or supply gene_model_rescue_rrna_reference.")
                        for name, seq in sequences(accession, data):
                            if seq not in seen:
                                stream.write(f">{name}\n{seq}\n".encode("ascii"))
                                seen.add(seq)
                info = {"sources": SEEDS, "url": URL, "records": len(seen),
                        "sha256": hashlib.sha256((stage / path.name).read_bytes()).hexdigest()}
                if info["sha256"] != REFERENCE_SHA256:
                    raise ValueError("Unexpected normalized Rfam sequence content")
                (stage / "manifest.json").write_text(json.dumps(info, indent=2) + "\n")
                stage.rename(dest)
        info = json.loads((dest / "manifest.json").read_bytes())
        if (dest.is_symlink() or path.is_symlink() or info["sources"] != SEEDS or
                info["sha256"] != REFERENCE_SHA256 or hashlib.sha256(path.read_bytes()).hexdigest() != REFERENCE_SHA256):
            raise ValueError(f"Invalid cached rRNA reference in {dest}")
    return path


def resolve(cache, donor_plan=None, rescue_plan=None):
    if rescue_plan:
        request = json.loads((Path(rescue_plan) / "plan.json").read_bytes())["request"]
        if request.get("rrna"):
            return Path(request["rrna"]["file"]).resolve(strict=True)
    if donor_plan:
        request = json.loads((Path(donor_plan) / "plan.json").read_bytes())["request"]
        if not request.get("rrna"):
            raise ValueError("Frozen donor panel is unscreened. Rebuild it or set gene_model_rescue_rrna_reference=off.")
        # The plan reader verifies the original path, digest, scanner and policy.
        return Path(request["rrna"]["file"]).resolve(strict=True)
    return prepare(cache)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    frozen = parser.add_mutually_exclusive_group()
    frozen.add_argument("--donor-plan", type=Path)
    frozen.add_argument("--rescue-plan", type=Path)
    args = parser.parse_args()
    print(resolve(args.cache, args.donor_plan, args.rescue_plan))
