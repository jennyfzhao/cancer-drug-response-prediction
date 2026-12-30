"""Verify saved aggregate-result provenance without raw data or model fitting."""
import hashlib
import json
from pathlib import Path

from summarize_final_results import ROOT, SOURCES, build_summary


def read_json(root, path):
    return json.loads((root / path).read_text())


def verify_hashes(root, expected):
    for path, digest in expected.items():
        target = root / path
        if not target.is_file():
            raise ValueError(f"Missing provenance file: {path}")
        if hashlib.sha256(target.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Provenance checksum mismatch: {path}")


def verify_results(root=ROOT):
    root = Path(root)
    lock = read_json(root, "results/final/final_protocol_v1.json")
    holdout = read_json(root, SOURCES["holdout"])
    split = read_json(root, "results/audit/split_v1.json")
    interpretation = read_json(root, "results/final/interpretation_v1.json")

    verify_hashes(root, lock["provenance_sha256"])
    source_hashes = interpretation["source_sha256"]
    if set(source_hashes) != set(SOURCES):
        raise ValueError("Interpretation source manifest changed")
    verify_hashes(root, {SOURCES[k]: digest for k, digest in source_hashes.items()})

    if len({lock["assignment_sha256"], holdout["assignment_sha256"],
            split["assignment_sha256"], interpretation["assignment_sha256"]}) != 1:
        raise ValueError("Frozen split assignments disagree")
    if lock["protocol"] != holdout["protocol"]:
        raise ValueError("Holdout protocol differs from the pre-evaluation lock")
    if lock["holdout_outcomes_read"] or not holdout["holdout_outcomes_read"]:
        raise ValueError("Unexpected holdout evaluation state")
    if split["group_overlap"] != 0 or split["holdout"]["models"] != 88:
        raise ValueError("Unexpected frozen holdout roster or group overlap")

    data = {key: read_json(root, path) for key, path in SOURCES.items()}
    expected = build_summary(data)
    actual = {k: v for k, v in interpretation.items()
              if k not in ("source_sha256", "matplotlib_version")}
    if expected != actual:
        raise ValueError("Interpretation summary differs from saved aggregate results")

    for name in ("final_model_rmse.png", "final_paired_improvements.png",
                 "final_mutation_panel.png"):
        if not (root / "results/figures" / name).is_file():
            raise ValueError(f"Missing final figure: {name}")

    return len(lock["provenance_sha256"]), len(source_hashes)


if __name__ == "__main__":
    locked, sources = verify_results()
    print(f"Verified {locked} locked artifact checksums and {sources} summary input checksums.")
    print("Frozen split, protocol, aggregate summary and final figure presence agree.")
    print("No raw data, row-level predictions, model fitting or holdout access required.")
