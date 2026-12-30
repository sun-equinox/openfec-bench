# OpenFEC-Bench v0.2 Tier B + P2 GCP Rerun Runbook

**Language / 语言**: **English** | [简体中文](GCP_V02_RERUN_PLAN.zh-CN.md)

> **Maintainer Runbook Note**: This document is an internal maintainer runbook recording the exact GCP environment used to regenerate `v0.2.0` (including local proxy `127.0.0.1:10808`, zone `us-west1-b`, persistent instance `gcp-us-west1`, and personal `$250` cost cap). External users reproducing the suite on their own cloud or HPC host should adapt the proxy, zone/region, instance names, and budget guards to their own environment (or invoke `scripts/run_gcp_v02_rerun.sh` directly on any Linux host).

Operational runbook for refreshing the full **OpenFEC-Bench v0.2** benchmark on a temporary Google Cloud Platform (GCP) compute VM after the `core.py` Jacobian/MPC fixes (`e68be28`), log-space ODE option (`ode_space="log"`), Track 2 `nadh` CatPred delta patch, and P2 true nonlinear `COBRA-k` IPOPT NLP support for `e_coli_core`.

> **Safety & Budget Policy**
> - **Explicit user approval required** before creating any GCP VM.
> - **Hard cost ceiling**: `~$250` cumulative (historical cumulative spend `~$2.26`; this v0.2 rerun is estimated at **`~$1.60–$2.50`** on `c2d-standard-16`, strictly within the **16 vCPU** quota).
> - **Mandatory self-destruct guard**: every temporary VM MUST include `--max-run-duration=5h --instance-termination-action=DELETE`.
> - **Immediate teardown**: delete the VM right after pulling and verifying results, then confirm only the persistent `gcp-us-west1` instance remains.

---

## 1. Pre-Flight Checklist (Local, Zero GCP Cost)

Run these steps locally before provisioning a VM:

1. **Offline Biochemical QA Verification**:
   ```powershell
   python scripts/audit_biochem_data.py
   ```
   Confirm in `results/biochem_qa_report.json`:
   - `nadh_c` resolves to reduced NADH (`BOPGDPNILDQYTO-NNYOXOHSSA-N`), **0** redox collisions with NAD+.
   - Yeast9 `substrate_bare == "s"` collapse count is **0**.
2. **Verify Delta Inputs, P2 `e_coli_core` COBRA-k Inputs & Tests**:
   - Confirm `data/track2/catpred_nadh_delta_{km,kcat}.csv` (7+7 rows) and `data/openbigg_kinetics/catpred_nadh_delta_openbigg_{km,kcat}.csv` (156+156 rows) exist.
   - Confirm `data/external/ecoli_core_drg0.json` and `data/external/ecoli_core_variability_dict.json` exist and are committed.
   - Run full test suite:
     ```powershell
     python -W default -m unittest discover -s tests -v
     ```
3. **Git Commit & Push** (via local Windows proxy `127.0.0.1:10808`):
   ```powershell
   git status -s
   git -c http.proxy=http://127.0.0.1:10808 -c https.proxy=http://127.0.0.1:10808 push origin main
   ```

*(No manual Colab Pro step needed: Stage 0 runs both Track 2 7+7 and OpenBiGG 156+156 CatPred NADH delta inferences on CPU directly on the GCP VM via `--run-catpred-delta`.)*

---

## 2. Provision Temporary GCP VM (Requires User Approval)

Recommended machine: **`c2d-standard-16`** (16 vCPU AMD EPYC Milan, 64 GB RAM, Debian 12 minimal, `us-west1-b`, fits strictly within the **16 vCPU quota**, on-demand `~$0.67/hr` or Spot `~$0.22/hr`).

```powershell
# Run ONLY after explicit user approval:
gcloud compute instances create openfec-v02-rerun `
  --zone=us-west1-b `
  --machine-type=c2d-standard-16 `
  --image-family=debian-12 `
  --image-project=debian-cloud `
  --boot-disk-size=80GB `
  --boot-disk-type=pd-balanced `
  --max-run-duration=5h `
  --instance-termination-action=DELETE `
  --scopes=default
```

Fetch external IP and prepare a Windows-safe OpenSSH key copy (restricting ACLs so OpenSSH accepts it):

```powershell
$VM_IP = (gcloud compute instances describe openfec-v02-rerun --zone=us-west1-b --format="get(networkInterfaces[0].accessConfigs[0].natIP)").Trim()
Write-Host "VM IP: $VM_IP"
```

---

## 3. Remote Launch via Windows Proxy (`127.0.0.1:10808`)

Direct SSH to port 22 times out on Windows; always route via `connect.exe -H 127.0.0.1:10808` and launch detached with `setsid -f`:

```powershell
$SSH_KEY = "$env:USERPROFILE\.ssh\google_compute_engine"
$PROXY   = "C:/Program Files/Git/mingw64/bin/connect.exe -H 127.0.0.1:10808 %h %p"
$SSH_OPTS = @("-i", $SSH_KEY, "-o", "StrictHostKeyChecking=no", "-o", "ProxyCommand=$PROXY")

# 1. Clone repo and launch idempotent v0.2 driver in background (setsid -f)
ssh @SSH_OPTS "$env:USERNAME@$VM_IP" @"
set -euo pipefail
sudo apt-get update -qq && sudo apt-get install -y -qq git bzip2 curl ca-certificates
if [ ! -d ~/openfec-bench ]; then
  git clone https://github.com/sun-equinox/openfec-bench.git ~/openfec-bench
else
  git -C ~/openfec-bench pull --ff-only
fi
chmod +x ~/openfec-bench/scripts/run_gcp_v02_rerun.sh
setsid -f bash ~/openfec-bench/scripts/run_gcp_v02_rerun.sh --workers 16 --run-catpred-delta --ode-space log --reuse-ich360-steady results/phase3/phase3_cobrak_ich360.csv > ~/v02_rerun.log 2>&1 < /dev/null
echo "Launched v0.2 rerun in background. Monitor ~/v02_rerun.log."
"@

# 2. Monitor progress (safe to disconnect/reconnect)
ssh @SSH_OPTS "$env:USERNAME@$VM_IP" "tail -n 40 ~/v02_rerun.log"
```

> **Optional Flags for `scripts/run_gcp_v02_rerun.sh`**:
> - `--run-catpred-delta` installs a separate `catpred-cpu` micromamba env (`PyTorch CPU`), runs Track 2 (7+7) and OpenBiGG (156+156) NADH deltas, merges them, and refreshes OpenBiGG consensus + Track 2 FEC metrics before sweeping Phase 3.
> - `--ode-space linear` (default in `sweep_phase3.py` is `linear`; pass `--ode-space log` for v0.2 fractional-$H_A$ stability).
> - `--reuse-ich360-steady results/phase3/phase3_cobrak_ich360.csv` reuses verified `126/126` `iCH360` IPOPT steady states and recomputes only the updated dynamic `FEC-MPC` metrics (saves ~8–15 min wall time).
> - `--include-phase12` also refreshes `results/phase1/` and `results/phase2/`.
> - `--mode smoke` runs a <2 min end-to-end verification before full compute.

---

## 4. Expected Table-by-Table Row Counts, Wall Time & Cost (`c2d-standard-16`)

| Stage / Artifact | Sweep Task (`--tasks`) | Expected Rows | Est. Wall Time (16 vCPU) | Notes |
|---|---|---:|---:|---|
| **Stage 0:** CatPred CPU NADH deltas + refresh | `--run-catpred-delta` | 7+7 (Track 2) + 156+156 raw / 156+146 valid (OpenBiGG) | ~15–25 min | Separate `catpred-cpu` env; `156+156` raw delta input rows yield `156+146` valid predictions after filtering `10` OpenBiGG `kcat` rows containing wildcard `*` residues; refreshes `openbigg_kinetics` consensus & `track2` FEC |
| `phase3_cross_species.csv` + `sciml_trajectories.npz` | `cross_species` | 5,600 (14×400) | ~12–20 min | Clean uniform grid (v0.1 had 7,856 due to 3 legacy 1,152-row checkpoints); 14 trajectories |
| `phase3_cross_species_dual.csv` + `sciml_trajectories_dual.npz` | `cross_species_dual` | 2,240 (14×2×80) | ~8–14 min | Topology vs GotEnzymes2 (Km-only elasticity); 28 trajectories (`ode_space=log` fixes `iSB619`/`iIT341`/`iYO844`) |
| `phase3_ecoli_4d_cube.csv` | `ecoli_4d_cube` | 18,000 | ~12–18 min | 6 O2 × 15 shocks × 20 R × 10 `sub_e` |
| `phase3_catpred_closedloop.csv` | `catpred_closedloop` | 6,000 | ~16–24 min | 200×20 `e_coli_core` + 200×10 `iML1515` |
| `phase3_fiveway_closedloop.csv` | `fiveway_closedloop` | 1,175 | ~4–8 min | 5 deterministic + `catpred_uq` on `e_coli_core` & `iML1515` |
| `phase3_aux_ultra.csv` | `aux_ultra` | 20,000 | ~6–10 min | 10,000 Sys2 + 10,000 Sys3 |
| `phase3_scalability.csv` | `scalability` | 12 (or 20 w/ log) | ~2–4 min | Includes `nz_qp`, `nv` up to `iJN1463_rich` (`nv=1,026`) |
| `phase3_cobrak_threeway.csv` (P2) | `cobrak_threeway` | 486 | ~30–45 min | True nonlinear `IPOPT 3.14.20 + MUMPS` NLP on `e_coli_core` using `ecoli_core_drg0.json` + `ecoli_core_variability_dict.json` |
| `phase3_cobrak_ich360.csv` | `cobrak_ich360` | 126 | ~2 min (reuse) / ~16 min (fresh) | `--reuse-ich360-steady` preserves verified `126/126` IPOPT steady states, refreshes dynamic FEC-MPC |
| `statistical_rigor_summary.json` + `docs/STATISTICAL_ANALYSIS.md` | `compute_benchmark_stats.py` | — | ~1–2 min | 10,000-resample bootstrap CIs & FDR-adjusted tests |
| **Total (Stage 0 + Tier B + P2)** | **All** | **7+7 + 156+156 raw (156+146 valid) delta + 53,627 sweep** | **~2.2–3.3 hr** | On-demand `c2d-standard-16` (`~$0.67/hr` + 80 GB disk): **`~$1.60–$2.50`** (well under `$250` cap) |

*(Note: Historical v0.1 reported 55,883 Phase 3 sweep rows + 350 Track 2 rows = 56,233 unique runs because 3 `cross_species` checkpoints used an older 1,152-row grid instead of 400. Optional `--include-phase12` adds ~3,355 Phase 1/2 rows and ~3 min wall time.)*

---

## 5. Pull Results via `scp -O`, Verify, and Delete VM

Always use **`scp -O`** (legacy SCP protocol; SFTP stalls through `connect.exe` HTTP proxy on Windows):

```powershell
# 1. Download results archive from VM
scp -O @SSH_OPTS "$env:USERNAME@${VM_IP}:/tmp/openfec_v02_results.tar.gz" ".\openfec_v02_results.tar.gz"

# 2. Inspect & unpack into repo
tar -tzf .\openfec_v02_results.tar.gz | Select-Object -First 30
tar -xzf .\openfec_v02_results.tar.gz -C .
Remove-Item .\openfec_v02_results.tar.gz

# 3. Verify v0.2 artifacts locally
python scripts/compute_benchmark_stats.py --phase3-dir results/phase3
python -W default -m unittest discover -s tests -v
```

### Mandatory Post-Pull VM Teardown & Verification

Delete the temporary VM **immediately** after `scp -O` succeeds and confirm **only `gcp-us-west1`** remains:

```powershell
gcloud compute instances delete openfec-v02-rerun --zone=us-west1-b --quiet
gcloud compute instances list --format="table(name,zone,machineType,status)"
```

Expected output: only the persistent `gcp-us-west1` instance (zero temporary OpenFEC VMs).
