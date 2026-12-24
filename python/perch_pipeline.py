"""Rebuild Perch clip embeddings and species profiles from Raven selections.

Run from any directory with Python 3.11 and the pinned requirements. Preparation
uses FFmpeg; inference uses the CPU perch_8 model from Perch-Hoplite. Model weights
must be available locally or downloadable on the first inference run. The R
analysis uses the archived embeddings so a model download is not needed for R.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import subprocess
from pathlib import Path


def dataset_paths(root: Path, dataset: str) -> tuple[Path, Path, Path]:
    """Return the selection manifest, archived clips, and archived centroids."""
    if dataset == "primary":
        base = root / "data/02_acoustic/perch_embeddings"
        return tuple(base / name for name in (
            "perch_clip_manifest.csv", "perch_clip_embeddings.csv",
            "perch_species_embedding_profiles.csv"))
    base = root / "data/02_acoustic/no_tp_external_sensitivity"
    return tuple(base / name for name in (
        "no_tp_external_recording_manifest.csv",
        "no_tp_external_perch_clip_embeddings.csv",
        "no_tp_external_perch_species_profiles.csv"))


def read_manifest(root: Path, dataset: str) -> list[dict[str, str]]:
    """Read complete selection bounds; Raven frequency limits are not a filter."""
    with dataset_paths(root, dataset)[0].open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    expected = 483 if dataset == "primary" else 77
    if len(rows) != expected or len({r["clip_name"] for r in rows}) != expected:
        raise ValueError("Unexpected or duplicated recording selections")
    for row in rows:
        if float(row["end_time_s"]) <= float(row["begin_time_s"]):
            raise ValueError(f"Invalid time bounds: {row['clip_name']}")
        if Path(row["clip_name"]).name != row["clip_name"]:
            raise ValueError("Clip names must be basenames")
    return rows


def prepare(root: Path, dataset: str, out: Path) -> None:
    """Extract full selections as mono 32-kHz PCM16 clips without a bandpass."""
    clips = out / "clips"
    clips.mkdir(parents=True, exist_ok=True)
    for row in read_manifest(root, dataset):
        audio = (root / row["reference_audio_path"] if dataset == "primary" else
                 root / "data/02_acoustic/no_tp_external_sensitivity/reference_recordings" /
                 row["source_audio_file"])
        if not audio.is_file():
            raise FileNotFoundError(audio)
        subprocess.run([
            "ffmpeg", "-y", "-hide_banner", "-loglevel", "error",
            "-ss", row["begin_time_s"], "-to", row["end_time_s"],
            "-i", str(audio), "-ac", "1", "-ar", "32000", "-c:a", "pcm_s16le",
            str(clips / row["clip_name"]),
        ], check=True)
    print(f"Prepared {dataset} clips", flush=True)


def extract(root: Path, dataset: str, out: Path) -> None:
    """Average model windows, then L2-normalize each recording embedding.

    Float32 pooling matches the original extractor. Checkpoints are replaced
    atomically and are accepted only for the same manifest and model versions.
    """
    import importlib.metadata
    import numpy as np
    import pandas as pd
    from perch_hoplite import audio_io
    from perch_hoplite.zoo import model_configs

    manifest = read_manifest(root, dataset)
    features = [f"perch_{i:04d}" for i in range(1, 1281)]
    output = out / "clip_embeddings.csv"
    provenance_file = out / "inference_provenance.json"
    provenance = {
        "model": "perch_8", "dataset": dataset,
        "manifest_sha256": hashlib.sha256(dataset_paths(root, dataset)[0].read_bytes()).hexdigest(),
        "versions": {p: importlib.metadata.version(p) for p in
                     ["perch-hoplite", "tensorflow", "numpy", "pandas"]},
    }
    rows: list[dict] = []
    if output.exists():
        if not provenance_file.exists() or json.loads(provenance_file.read_text()) != provenance:
            raise ValueError("Checkpoint provenance differs; use a fresh output directory")
        previous = pd.read_csv(output)
        if list(previous.columns) != ["clip_name", *features] or previous.clip_name.duplicated().any():
            raise ValueError("Invalid checkpoint schema")
        if not set(previous.clip_name) <= {r["clip_name"] for r in manifest}:
            raise ValueError("Checkpoint contains clips outside the manifest")
        if not np.isfinite(previous[features].to_numpy()).all():
            raise ValueError("Checkpoint contains non-finite embeddings")
        rows = previous.to_dict("records")
    provenance_file.write_text(json.dumps(provenance, indent=2) + "\n")
    completed = {r["clip_name"] for r in rows}
    model = model_configs.load_model_by_name("perch_8")
    for index, row in enumerate(manifest, 1):
        if row["clip_name"] in completed:
            continue
        path = out / "clips" / row["clip_name"]
        audio = audio_io.load_audio(path, target_sample_rate=32000)
        windows = np.asarray(model.embed(audio).embeddings, dtype=np.float32)
        if windows.size == 0 or windows.shape[-1] != 1280 or not np.isfinite(windows).all():
            raise ValueError(f"Invalid model output: {path}")
        vector = windows.reshape(-1, 1280).mean(axis=0)
        norm = np.linalg.norm(vector)
        if not np.isfinite(norm) or norm == 0:
            raise ValueError(f"Invalid embedding norm: {path}")
        vector /= norm
        rows.append({"clip_name": row["clip_name"], **dict(zip(features, map(float, vector)))})
        if index % 10 == 0 or index == len(manifest):
            temporary = output.with_suffix(".tmp")
            pd.DataFrame(rows)[["clip_name", *features]].sort_values("clip_name").to_csv(temporary, index=False)
            temporary.replace(output)
            print(f"{dataset}: {index}/{len(manifest)} embeddings", flush=True)


def aggregate(root: Path, dataset: str, out: Path, input_file: Path | None) -> None:
    """Check full coverage, reconstruct centroids, and compare archived vectors."""
    import numpy as np
    import pandas as pd

    manifest_file, archived_clips, archived_profiles = dataset_paths(root, dataset)
    manifest = pd.read_csv(manifest_file)
    clips = pd.read_csv(input_file or out / "clip_embeddings.csv")
    features = [f"perch_{i:04d}" for i in range(1, 1281)]
    if list(clips.columns) != ["clip_name", *features] or clips.clip_name.duplicated().any():
        raise ValueError("Unexpected embedding columns or duplicate clip names")
    if set(clips.clip_name) != set(manifest.clip_name):
        raise ValueError("Embeddings do not cover the complete recording manifest")
    values = clips[features].to_numpy()
    if not np.isfinite(values).all() or np.max(np.abs(np.linalg.norm(values, axis=1) - 1)) > 1e-5:
        raise ValueError("Clip vectors must be finite and L2-normalized")
    joined = manifest[["clip_name", "species_slug"]].merge(clips, validate="one_to_one")
    profiles = joined.groupby("species_slug", sort=True)[features].mean()
    norms = np.linalg.norm(profiles.to_numpy(), axis=1)
    if np.any(norms == 0) or not np.isfinite(norms).all():
        raise ValueError("Invalid centroid norms")
    profiles.loc[:, features] = profiles.to_numpy() / norms[:, None]
    profiles.to_csv(out / "species_profiles.csv")
    comparisons = {}
    for label, current, archived, key in [
        ("clip", clips.set_index("clip_name"), archived_clips, "clip_name"),
        ("centroid", profiles, archived_profiles, "species_slug"),
    ]:
        reference = pd.read_csv(archived).set_index(key)
        if set(current.index) != set(reference.index):
            raise ValueError(f"Archived {label} identifiers disagree")
        comparisons[f"maximum_{label}_absolute_difference"] = float(np.max(np.abs(
            current[features].to_numpy() - reference.loc[current.index, features].to_numpy())))
    audit = {"dataset": dataset, "clips": len(clips), "species": len(profiles), **comparisons}
    (out / "comparison.json").write_text(json.dumps(audit, indent=2) + "\n")
    print(json.dumps(audit), flush=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["prepare", "extract", "aggregate", "all"])
    parser.add_argument("dataset", choices=["primary", "extra"])
    parser.add_argument("--project", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--output", type=Path, help="Defaults to outputs/perch/<dataset>")
    parser.add_argument("--embeddings", type=Path, help="Complete input CSV for aggregate")
    args = parser.parse_args()
    root = args.project.resolve()
    out = (args.output or root / "outputs/perch" / args.dataset).resolve()
    if out.is_relative_to(root / "data"):
        parser.error("Outputs must be outside data/")
    out.mkdir(parents=True, exist_ok=True)
    if args.stage in ["prepare", "all"]:
        prepare(root, args.dataset, out)
    if args.stage in ["extract", "all"]:
        extract(root, args.dataset, out)
    if args.stage in ["aggregate", "all"]:
        aggregate(root, args.dataset, out, args.embeddings)


if __name__ == "__main__":
    main()
