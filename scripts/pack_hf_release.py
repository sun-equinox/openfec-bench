"""Stage the OpenFEC-Bench Hugging Face dataset package locally.

Default output directory: `hf_release/OpenFEC-Bench/` (override via `--out-dir`):
  - README.md        (copied from results/phase3/dataset_card_OpenFEC_Bench.md)
  - LICENSE          (copied from repository root)
  - data/            (structured CSV, JSON, and NPZ benchmark files)
  - figures/         (PNG benchmark figures)
  - manifest.json    (version, status, byte sizes, CSV row counts, SHA-256 hashes)
"""

from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import sys
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from openfec import __version__ as OPENFEC_VERSION
PHASE3_DIR = ROOT / "results" / "phase3"
TRACK2_DIR = ROOT / "results" / "track2"
CARD_SRC = PHASE3_DIR / "dataset_card_OpenFEC_Bench.md"
LICENSE_SRC = ROOT / "LICENSE"
DEFAULT_OUT_ROOT = ROOT / "hf_release" / "OpenFEC-Bench"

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
    PHASE3_DIR / "statistical_rigor_summary.json",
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


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=f"Stage the OpenFEC-Bench (v{OPENFEC_VERSION}) dataset package locally."
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=DEFAULT_OUT_ROOT,
        help="Destination directory (default: hf_release/OpenFEC-Bench).",
    )
    parser.add_argument(
        "--version",
        default=OPENFEC_VERSION,
        help=f"Release version recorded in manifest.json (default: {OPENFEC_VERSION}).",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    out_root = args.out_dir.resolve()

    missing = [p for p in [CARD_SRC, LICENSE_SRC, *DATA_FILES, *FIGURE_FILES] if not p.is_file()]
    if missing:
        raise FileNotFoundError(
            "Missing required release files:\n" + "\n".join(str(p) for p in missing)
        )

    data_out = out_root / "data"
    fig_out = out_root / "figures"
    data_out.mkdir(parents=True, exist_ok=True)
    fig_out.mkdir(parents=True, exist_ok=True)

    shutil.copy2(CARD_SRC, out_root / "README.md")
    shutil.copy2(LICENSE_SRC, out_root / "LICENSE")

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
        "version": str(args.version),
        "status": "development_and_validation",
        "note": "Public staging release; still under active development and validation.",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "file_count": len(entries),
        "total_bytes": sum(e["bytes"] for e in entries),
        "files": entries,
    }
    manifest_path = out_root / "manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")

    print(
        f"[pack_hf_release] Staged {len(entries)} files "
        f"({manifest['total_bytes'] / (1024 * 1024):.2f} MB) -> {out_root}"
    )


if __name__ == "__main__":
    main()
