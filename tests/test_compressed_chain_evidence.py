"""Integrity checks for compressed Cobaya chain evidence artifacts."""

import gzip
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def test_cobaya_chain0_compressed_roundtrip_hash():
    base = ROOT / "results" / "outputs"
    manifest = json.loads((base / "cobaya_chain_evidence_sha256.json").read_text())
    row = next(x for x in manifest["files"] if x["compressed_evidence_file"].endswith("tep_cobaya_joint_chain0.1.txt.gz") and x["set"] == "current")
    compressed = ROOT / row["compressed_evidence_file"]
    assert compressed.stat().st_size == row["compressed_size_bytes"]
    digest = hashlib.sha256()
    with gzip.open(compressed, "rb") as stream:
        for chunk in iter(lambda: stream.read(4 * 1024 * 1024), b""):
            digest.update(chunk)
    assert digest.hexdigest() == row["uncompressed_sha256"]
