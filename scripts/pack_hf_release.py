"""Stage the single-flagship OpenFEC-Bench v0.1.0-alpha Hugging Face dataset package locally.

Outputs to `hf_release/OpenFEC-Bench/`:
  - README.md        (copied from results/phase3/dataset_card_OpenFEC_Bench.md)
  - data/            (all flagship CSV, JSON, and NPZ files)
  - figures/         (all flagship PNG figures)
  - manifest.json    (version, status, byte sizes, CSV row counts, SHA-256 hashes)
"""

from __future__ import annotations

import hashlib
import json
import shutil
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PHASE3_DIR = ROOT / "results" / "phase3"
TRACK2_DIR = ROOT / "results" / "track2"
CARD_SRC = PHASE3_DIR / "dataset_card_OpenFEC_Bench.md"
LICENSE_SRC = ROOT / "LICENSE"
OUT_ROOT = ROOT / "hf_release" / "OpenFEC-Bench"

DATA_FILES = [
    PHASE3_DIR / "phase3_cross_species.csv",
    PHASE3_DIR / "phase3_cross_species_dual.csv",
    PHASE3_DIR / "phase3_ecoli_4d_cube.csv",
    PHASE3_DIR / "phase3_catpred_closedloop.csv",
    PHASE3_DIR / "phase3_aux_ultra.csv",
    PHASE3_DIR / "phase3_cobrak_ich360.csv",
    PHASE3_DIR / "phase3_cobrak_threeway.csv",
    PHASE3_DIR / "phase3_fiveway_closedloop.csv",
    PHASE3_DIR / "phase3_scalability.csv",
    PHASE3_DIR / "phase3_summary.json",
    PHASE3_DIR / "phase3_stage2_summary.json",
    PHASE3_DIR / "exp_validation_summary.json",
    PHASE3_DIR / "sciml_trajectories.npz",
    PHASE3_DIR / "sciml_trajectories_dual.npz",
    TRACK2_DIR / "ecoli_core_catpred_kinetics.csv",
    TRACK2_DIR / "track2_fiveway_metrics.csv",
    TRACK2_DIR / "track2_fiveway_summary.json",
    TRACK2_DIR / "track2_threeway_metrics.csv",
    TRACK2_DIR / "track2_summary.json",
]

FIGURE_FILES = [
    PHASE3_DIR / "phase3_scalability.png",
    PHASE3_DIR / "phase3_cobrak_ich360.png",
    PHASE3_DIR / "phase3_cobrak_threeway.png",
    PHASE3_DIR / "phase3_cross_species.png",
    PHASE3_DIR / "phase3_cross_species_dual.png",
    PHASE3_DIR / "exp_validation_anchoring.png",
    TRACK2_DIR / "track2_fiveway_pareto.png",
    TRACK2_DIR / "track2_threeway_pareto.png",
]


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _csv_rows(path: Path) -> int | None:
    if path.suffix.lower() != ".csv":
        return None
    with path.open("r", encoding="utf-8", errors="replace") as f:
        lines = sum(1 for _ in f)
    return max(0, lines - 1)


def main() -> None:
    missing = [p for p in [CARD_SRC, LICENSE_SRC, *DATA_FILES, *FIGURE_FILES] if not p.is_file()]
    if missing:
        raise FileNotFoundError(
            "Missing required release files:\n" + "\n".join(str(p) for p in missing)
        )

    data_out = OUT_ROOT / "data"
    fig_out = OUT_ROOT / "figures"
    data_out.mkdir(parents=True, exist_ok=True)
    fig_out.mkdir(parents=True, exist_ok=True)

    shutil.copy2(CARD_SRC, OUT_ROOT / "README.md")
    shutil.copy2(LICENSE_SRC, OUT_ROOT / "LICENSE")

    entries = []
    for src in DATA_FILES:
        dst = data_out / src.name
        shutil.copy2(src, dst)
        entries.append(
            {
                "path": f"data/{src.name}",
                "bytes": dst.stat().st_size,
                "rows": _csv_rows(dst),
                "sha256": _sha256(dst),
            }
        )

    for src in FIGURE_FILES:
        dst = fig_out / src.name
        shutil.copy2(src, dst)
        entries.append(
            {
                "path": f"figures/{src.name}",
                "bytes": dst.stat().st_size,
                "rows": None,
                "sha256": _sha256(dst),
            }
        )

    manifest = {
        "dataset": "OpenFEC-Bench",
        "version": "0.1.0-alpha",
        "status": "development_and_validation",
        "note": "First public staging release; still under active development and validation.",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "file_count": len(entries),
        "total_bytes": sum(e["bytes"] for e in entries),
        "files": entries,
    }
    manifest_path = OUT_ROOT / "manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")

    print(
        f"[pack_hf_release] Staged {len(entries)} files "
        f"({manifest['total_bytes'] / (1024 * 1024):.2f} MB) -> {OUT_ROOT}"
    )


if __name__ == "__main__":
    main()
