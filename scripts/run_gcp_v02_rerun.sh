#!/usr/bin/env bash
# OpenFEC-Bench v0.2 Tier B + P2 unattended GCP rerun driver (Debian 12).
# Idempotent setup (bzip2 + micromamba + ipopt 3.14.20/MUMPS + cobrak + repo deps),
# pre-flight verification gates, full parallel sweep, stats computation, and tarball export.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"

MODE="full"
WORKERS="$(nproc 2>/dev/null || echo 8)"
ODE_SPACE="log"
TASKS="all"
REUSE_ICH360_STEADY=""
INCLUDE_PHASE12="false"
SCALABILITY_INCLUDE_LOG="true"
OUT_ARCHIVE="/tmp/openfec_v02_results.tar.gz"
SKIP_SETUP="false"
RUN_CATPRED_DELTA="false"
CATPRED_WORK_DIR="${CATPRED_WORK_DIR:-$HOME/catpred_work}"
ENV_NAME="openfec-v02"
CATPRED_ENV_NAME="catpred-cpu"

usage() {
  cat <<'EOF'
Usage: run_gcp_v02_rerun.sh [options]
  --mode {smoke,full}               Sweep mode (default: full)
  --workers N                       Worker processes (default: nproc)
  --ode-space {linear,log}          ODE integration space (default: log)
  --tasks LIST                      Comma-separated tasks or 'all' (default: all)
  --reuse-ich360-steady CSV_PATH    Reuse verified iCH360 IPOPT steady states
  --run-catpred-delta               Run Track 2 (7+7) & OpenBiGG (156+156) CatPred CPU deltas first
  --catpred-work-dir DIR            Directory for CatPred repo & weights (default: ~/catpred_work)
  --include-phase12                 Also rerun sweep_phase1.py and sweep_phase2.py
  --no-scalability-log              Skip extra ode_space=log rows in scalability suite
  --out-archive PATH                Output tarball path (default: /tmp/openfec_v02_results.tar.gz)
  --skip-setup                      Skip apt/micromamba environment installation
  -h, --help                        Show this help message
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --mode) MODE="$2"; shift 2 ;;
    --workers) WORKERS="$2"; shift 2 ;;
    --ode-space) ODE_SPACE="$2"; shift 2 ;;
    --tasks) TASKS="$2"; shift 2 ;;
    --reuse-ich360-steady) REUSE_ICH360_STEADY="$2"; shift 2 ;;
    --run-catpred-delta) RUN_CATPRED_DELTA="true"; shift ;;
    --catpred-work-dir) CATPRED_WORK_DIR="$2"; shift 2 ;;
    --include-phase12) INCLUDE_PHASE12="true"; shift ;;
    --no-scalability-log) SCALABILITY_INCLUDE_LOG="false"; shift ;;
    --out-archive) OUT_ARCHIVE="$2"; shift 2 ;;
    --skip-setup) SKIP_SETUP="true"; shift ;;
    -h|--help) usage; exit 0 ;;
    *) echo "[ERROR] Unknown argument: $1" >&2; usage; exit 2 ;;
  esac
done

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-$HOME/micromamba}"
export PATH="$HOME/.local/bin:$PATH"

cd "${REPO_ROOT}"
echo "[v0.2] Repo: ${REPO_ROOT} | mode=${MODE} | workers=${WORKERS} | ode_space=${ODE_SPACE} | tasks=${TASKS}"

if [[ "${SKIP_SETUP}" != "true" ]]; then
  echo "[v0.2:setup] Checking system tools (bzip2, curl, ca-certificates)..."
  if ! command -v bzip2 >/dev/null 2>&1 || ! command -v curl >/dev/null 2>&1; then
    sudo apt-get update -qq
    sudo apt-get install -y -qq bzip2 curl ca-certificates
  fi

  if ! command -v micromamba >/dev/null 2>&1; then
    echo "[v0.2:setup] Installing micromamba into ~/.local/bin..."
    mkdir -p "$HOME/.local/bin"
    ARCH="$(uname -m)"
    case "${ARCH}" in
      x86_64) MAMBA_SUBDIR="linux-64" ;;
      aarch64|arm64) MAMBA_SUBDIR="linux-aarch64" ;;
      *) echo "[ERROR] Unsupported Linux architecture for micromamba: ${ARCH}" >&2; exit 2 ;;
    esac
    curl -Ls "https://micro.mamba.pm/api/micromamba/${MAMBA_SUBDIR}/latest" | tar -xvj -C "$HOME/.local/bin" --strip-components=1 bin/micromamba
  fi

  if [[ ! -d "${MAMBA_ROOT_PREFIX}/envs/${ENV_NAME}" ]]; then
    echo "[v0.2:setup] Creating micromamba env '${ENV_NAME}' with Python 3.11 + IPOPT 3.14.20 (MUMPS)..."
    micromamba create -y -n "${ENV_NAME}" -c conda-forge \
      python=3.11 ipopt=3.14.20 numpy scipy pandas matplotlib requests
  else
    echo "[v0.2:setup] Reusing existing micromamba env '${ENV_NAME}'."
  fi

  echo "[v0.2:setup] Installing Python dependencies (osqp, cobra, cobrak, pyomo, openfec-bench)..."
  micromamba run -n "${ENV_NAME}" pip install -q --upgrade pip
  micromamba run -n "${ENV_NAME}" pip install -q "osqp>=0.6.5" "cobra>=0.29" "cobrak" "pyomo"
  micromamba run -n "${ENV_NAME}" pip install -q --no-deps -e "${REPO_ROOT}"

  if [[ "${RUN_CATPRED_DELTA}" == "true" ]]; then
    echo "[v0.2:setup] Preparing CatPred CPU environment '${CATPRED_ENV_NAME}' under ${CATPRED_WORK_DIR}..."
    mkdir -p "${CATPRED_WORK_DIR}"
    if [[ ! -d "${CATPRED_WORK_DIR}/CatPred" ]]; then
      git clone --depth 1 https://github.com/maranasgroup/CatPred.git "${CATPRED_WORK_DIR}/CatPred"
    fi
    if [[ ! -d "${CATPRED_WORK_DIR}/data/pretrained/production" ]]; then
      if [[ ! -f "${CATPRED_WORK_DIR}/capsule_data_update.tar.gz" ]]; then
        curl -Ls -o "${CATPRED_WORK_DIR}/capsule_data_update.tar.gz" \
          https://catpred.s3.us-east-1.amazonaws.com/capsule_data_update.tar.gz
      fi
      tar -xzf "${CATPRED_WORK_DIR}/capsule_data_update.tar.gz" -C "${CATPRED_WORK_DIR}"
    fi
    if [[ ! -d "${MAMBA_ROOT_PREFIX}/envs/${CATPRED_ENV_NAME}" ]]; then
      micromamba create -y -n "${CATPRED_ENV_NAME}" -c conda-forge python=3.10 pip
    fi
    micromamba run -n "${CATPRED_ENV_NAME}" pip install -q --upgrade pip
    micromamba run -n "${CATPRED_ENV_NAME}" pip install -q --index-url https://download.pytorch.org/whl/cpu torch
    micromamba run -n "${CATPRED_ENV_NAME}" pip install -q \
      rdkit fair-esm biopython typed-argument-parser tensorboardX ipdb \
      tqdm scikit-learn scipy matplotlib seaborn hyperopt networkx \
      "rotary-embedding-torch==0.6.5" pandas-flavor descriptastorus einops faiss-cpu pandas numpy
    micromamba run -n "${CATPRED_ENV_NAME}" pip install -q --no-deps -e "${CATPRED_WORK_DIR}/CatPred"
  fi
fi

if command -v micromamba >/dev/null 2>&1 && [[ -d "${MAMBA_ROOT_PREFIX}/envs/${ENV_NAME}" ]]; then
  PY_RUN=(micromamba run -n "${ENV_NAME}" python)
else
  PY_RUN=(python3)
fi

echo "[v0.2:preflight] Verifying native IPOPT + COBRA-k + glpk solver + e_coli_core inputs + NADH QA..."
"${PY_RUN[@]}" - <<'PY'
import json
from pathlib import Path
import cobra
from cobra.flux_analysis import pfba
import pandas as pd
from openfec.biochem_qa import HAS_RDKIT, validate_smiles
from openfec.cobra_adapter import load_cobra_model
from openfec.cobrak_bridge import has_native_cobrak, has_native_ipopt

# Protect against cobrak pulling in unlicensed gurobipy as default COBRApy solver
cobra.Configuration().solver = "glpk"
sol = pfba(load_cobra_model("textbook"))
assert sol.status == "optimal", f"Preflight textbook pFBA failed: {sol.status}"

assert has_native_cobrak(), "COBRA-k is not installed in this environment!"
assert has_native_ipopt(), "Native IPOPT (with MUMPS) is not available!"

for rel in ("data/external/ecoli_core_drg0.json", "data/external/ecoli_core_variability_dict.json"):
    p = Path(rel)
    assert p.exists() and p.stat().st_size > 100, f"Missing or empty P2 input: {rel}"

ms = json.loads(Path("data/track2/ecoli_core_mapping_summary.json").read_text(encoding="utf-8"))
smap = ms["metabolite_smiles_map"]
nad_smi = str(smap.get("nad_c", {}).get("smiles", "")).strip()
nadh_smi = str(smap.get("nadh_c", {}).get("smiles", "")).strip()
assert nadh_smi and nadh_smi != nad_smi, f"nadh_c SMILES collides with nad_c or is empty: {nadh_smi!r}"
if HAS_RDKIT:
    ik = validate_smiles(nadh_smi).inchikey
    assert ik == "BOPGDPNILDQYTO-NNYOXOHSSA-N", f"nadh_c InChIKey mismatch: {ik!r}"

okm = pd.read_csv("data/openbigg_kinetics/openbigg_km_input.csv")
n_bad_s = int((okm.get("substrate_bare", pd.Series(dtype=str)) == "s").sum())
assert n_bad_s == 0, f"Found {n_bad_s} collapsed substrate_bare=='s' rows in openbigg_km_input.csv"
print("[v0.2:preflight] PASS: native IPOPT + COBRA-k + e_coli_core P2 inputs + NADH QA verified.")
PY

echo "[v0.2:preflight] Running offline biochemical QA audit..."
"${PY_RUN[@]}" scripts/audit_biochem_data.py

if [[ "${RUN_CATPRED_DELTA}" == "true" ]]; then
  echo "[v0.2:stage0] Running CatPred CPU NADH deltas (Track 2 7+7 + OpenBiGG 156+156)..."
  OMP_NUM_THREADS="${WORKERS}" OPENBLAS_NUM_THREADS="${WORKERS}" MKL_NUM_THREADS="${WORKERS}" \
    micromamba run -n "${CATPRED_ENV_NAME}" python scripts/run_catpred_cpu_delta.py \
      --repo-root "${REPO_ROOT}" \
      --catpred-dir "${CATPRED_WORK_DIR}/CatPred" \
      --weights-root "${CATPRED_WORK_DIR}/data/pretrained/production" \
      --work-dir "${CATPRED_WORK_DIR}/delta_run" \
      --threads "${WORKERS}"
  echo "[v0.2:stage0] Refreshing OpenBiGG consensus & Track 2 FEC metrics..."
  "${PY_RUN[@]}" track2/analyze_openbigg_kinetics.py
  "${PY_RUN[@]}" bridge_track2_fec.py --fiveway --ode-space "${ODE_SPACE}" --workers "${WORKERS}"
fi

OUT_DIR="results/phase3"
if [[ "${MODE}" == "smoke" ]]; then
  OUT_DIR="results/phase3_smoke"
fi

echo "[v0.2:prewarm] Pre-warming BiGG model cache in single process before multiprocessing..."
"${PY_RUN[@]}" - "${MODE}" <<'PY'
import json
import sys
from pathlib import Path
from openfec.multispecies import CATALOG_OUT, load_bigg_model

mode = sys.argv[1] if len(sys.argv) > 1 else "full"
if CATALOG_OUT.exists():
    models = [r["model_id"] for r in json.loads(CATALOG_OUT.read_text(encoding="utf-8")) if r.get("feasible")]
else:
    models = ["e_coli_core", "iAB_RBC_283", "iIT341"]
if mode == "smoke":
    models = [m for m in ("e_coli_core", "iAB_RBC_283", "iIT341", "iML1515") if m in models or m == "iML1515"]
for mid in models:
    load_bigg_model(mid)
print(f"[v0.2:prewarm] Cached {len(models)} BiGG models cleanly.")
PY

SWEEP_ARGS=(
  sweep_phase3.py
  --mode "${MODE}"
  --tasks "${TASKS}"
  --workers "${WORKERS}"
  --ode-space "${ODE_SPACE}"
  --out-dir "${OUT_DIR}"
)
if [[ -n "${REUSE_ICH360_STEADY}" ]]; then
  SWEEP_ARGS+=(--reuse-ich360-steady "${REUSE_ICH360_STEADY}")
fi
if [[ "${INCLUDE_PHASE12}" == "true" ]]; then
  SWEEP_ARGS+=(--include-phase12)
fi
if [[ "${SCALABILITY_INCLUDE_LOG}" == "true" ]]; then
  SWEEP_ARGS+=(--scalability-include-log)
fi

echo "[v0.2:sweep] Launching: ${PY_RUN[*]} ${SWEEP_ARGS[*]}"
"${PY_RUN[@]}" "${SWEEP_ARGS[@]}"

if [[ "${MODE}" == "full" && "${TASKS}" == "all" ]]; then
  echo "[v0.2:stats] Computing publication-grade statistical summary..."
  "${PY_RUN[@]}" scripts/compute_benchmark_stats.py --phase3-dir "${OUT_DIR}"
fi

TAR_ITEMS=("${OUT_DIR}" "results/biochem_qa_report.json")
if [[ "${RUN_CATPRED_DELTA}" == "true" ]]; then
  TAR_ITEMS+=("results/track2" "results/openbigg_kinetics")
fi
if [[ -f "docs/STATISTICAL_ANALYSIS.md" ]]; then
  TAR_ITEMS+=("docs/STATISTICAL_ANALYSIS.md")
fi
if [[ -f "docs/STATISTICAL_ANALYSIS.zh-CN.md" ]]; then
  TAR_ITEMS+=("docs/STATISTICAL_ANALYSIS.zh-CN.md")
fi
if [[ "${INCLUDE_PHASE12}" == "true" ]]; then
  if [[ "${MODE}" == "smoke" ]]; then
    [[ -d "results/phase1_smoke" ]] && TAR_ITEMS+=("results/phase1_smoke")
    [[ -d "results/phase2_smoke" ]] && TAR_ITEMS+=("results/phase2_smoke")
  else
    [[ -d "results/phase1" ]] && TAR_ITEMS+=("results/phase1")
    [[ -d "results/phase2" ]] && TAR_ITEMS+=("results/phase2")
  fi
fi

echo "[v0.2:pack] Archiving results into ${OUT_ARCHIVE}..."
tar -czf "${OUT_ARCHIVE}" "${TAR_ITEMS[@]}"
ls -lh "${OUT_ARCHIVE}"
echo "[v0.2] COMPLETE."
