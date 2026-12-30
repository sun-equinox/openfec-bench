# OpenFEC-Bench v0.2 Tier B + P2 GCP 重跑操作手册

**Language / 语言**: [English](GCP_V02_RERUN_PLAN.md) | **简体中文**

> **维护者内部手册提示**：本文档记录了维护者重跑 `v0.2.0` 时使用的具体 GCP 环境（包含本地代理 `127.0.0.1:10808`、可用区 `us-west1-b`、常驻实例 `gcp-us-west1` 及个人 `$250` 费用上限）。外部用户在自己的云主机或 HPC 集群上复现时，请按实际环境调整代理、地域/可用区、实例名称与预算限制（或在任意 Linux 主机上直接调用 `scripts/run_gcp_v02_rerun.sh`）。

在完成 `core.py` Jacobian/MPC 修复（`e68be28`）、对数空间 ODE 选项（`ode_space="log"`）、Track 2 `nadh` CatPred 增量修补以及 `e_coli_core` 的真实非线性 `COBRA-k` IPOPT NLP 支持（P2）之后，在临时 Google Cloud Platform（GCP）计算虚拟机上刷新完整 **OpenFEC-Bench v0.2** 基准的操作手册。

> **安全与预算策略**
> - 创建任何 GCP 虚拟机前必须获得**用户明确批准**。
> - **硬性费用上限**：累计约 `~$250`（历史累计花费约 `~$2.26`；本次 v0.2 重跑在 `c2d-standard-16` 上预计 **`~$1.60–$2.50`**，严格控制在 **16 vCPU** 配额内）。
> - **强制自毁保护**：每台临时虚拟机都必须包含 `--max-run-duration=5h --instance-termination-action=DELETE`。
> - **立即销毁**：拉取并核验结果后立即删除虚拟机，然后确认仅保留常驻实例 `gcp-us-west1`。

---

## 1. 启动前检查清单（本地执行，零 GCP 费用）

创建虚拟机前先在本地执行以下步骤：

1. **离线生化 QA 验证**：
   ```powershell
   python scripts/audit_biochem_data.py
   ```
   在 `results/biochem_qa_report.json` 中确认：
   - `nadh_c` 解析为还原态 NADH（`BOPGDPNILDQYTO-NNYOXOHSSA-N`），与 NAD+ **0** 氧化还原碰撞。
   - Yeast9 `substrate_bare == "s"` 折叠计数为 **0**。
2. **核验增量输入、P2 `e_coli_core` COBRA-k 输入与单元测试**：
   - 确认 `data/track2/catpred_nadh_delta_{km,kcat}.csv`（7+7 行）和 `data/openbigg_kinetics/catpred_nadh_delta_openbigg_{km,kcat}.csv`（156+156 行）存在。
   - 确认 `data/external/ecoli_core_drg0.json` 与 `data/external/ecoli_core_variability_dict.json` 存在并已提交。
   - 运行完整测试套件：
     ```powershell
     python -W default -m unittest discover -s tests -v
     ```
3. **Git 提交与推送**（通过本地 Windows 代理 `127.0.0.1:10808`）：
   ```powershell
   git status -s
   git -c http.proxy=http://127.0.0.1:10808 -c https.proxy=http://127.0.0.1:10808 push origin main
   ```

*（无需手动执行 Colab Pro 步骤：Stage 0 通过 `--run-catpred-delta` 直接在 GCP 虚拟机 CPU 上完成 Track 2 7+7 与 OpenBiGG 156+156 的 CatPred NADH 增量推理。）*

---

## 2. 创建临时 GCP 虚拟机（需用户批准）

推荐机型：**`c2d-standard-16`**（16 vCPU AMD EPYC Milan、64 GB RAM、Debian 12 minimal、`us-west1-b`，严格符合 **16 vCPU 配额**，按需约 `~$0.67/hr` 或 Spot 约 `~$0.22/hr`）。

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

获取外部 IP 并准备 Windows 安全的 OpenSSH 密钥副本（收紧 ACL 以便 OpenSSH 接受）：

```powershell
$VM_IP = (gcloud compute instances describe openfec-v02-rerun --zone=us-west1-b --format="get(networkInterfaces[0].accessConfigs[0].natIP)").Trim()
Write-Host "VM IP: $VM_IP"
```

---

## 3. 通过 Windows 代理远程启动（`127.0.0.1:10808`）

在 Windows 上直连 22 端口会超时；务必通过 `connect.exe -H 127.0.0.1:10808` 路由，并使用 `setsid -f` 后台脱离运行：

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

> **`scripts/run_gcp_v02_rerun.sh` 可选参数**：
> - `--run-catpred-delta`：安装独立的 `catpred-cpu` micromamba 环境（`PyTorch CPU`），运行 Track 2（7+7）与 OpenBiGG（156+156）NADH 增量，合并并刷新 OpenBiGG 共识结果与 Track 2 FEC 指标，随后再执行 Phase 3 扫描。
> - `--ode-space linear`：`sweep_phase3.py` 默认值为 `linear`；传入 `--ode-space log` 可获得 v0.2 分数 $H_A$ 稳定性。
> - `--reuse-ich360-steady results/phase3/phase3_cobrak_ich360.csv`：复用已核验的 `126/126` `iCH360` IPOPT 稳态解，仅重新计算更新后的动态 `FEC-MPC` 指标（节省约 8–15 分钟墙钟时间）。
> - `--include-phase12`：同时刷新 `results/phase1/` 与 `results/phase2/`。
> - `--mode smoke`：在全量计算前运行 <2 分钟的端到端烟雾测试。

---

## 4. 各表预期行数、耗时与费用（`c2d-standard-16`）

| 阶段 / 产物 | 扫描任务（`--tasks`） | 预期行数 | 预计耗时（16 vCPU） | 说明 |
|---|---|---:|---:|---|
| **Stage 0:** CatPred CPU NADH 增量 + 刷新 | `--run-catpred-delta` | 7+7（Track 2）+ 156+156 原始 / 156+146 有效（OpenBiGG） | ~15–25 分钟 | 独立 `catpred-cpu` 环境；`156+156` 条原始增量输入在过滤 `10` 行含通配符 `*` 残基的 OpenBiGG `kcat` 后得到 `156+146` 条有效预测；刷新 `openbigg_kinetics` 共识与 `track2` FEC |
| `phase3_cross_species.csv` + `sciml_trajectories.npz` | `cross_species` | 5,600（14×400） | ~12–20 分钟 | 规整统一网格（v0.1 因 3 个旧 1,152 行检查点为 7,856 行）；14 条轨迹 |
| `phase3_cross_species_dual.csv` + `sciml_trajectories_dual.npz` | `cross_species_dual` | 2,240（14×2×80） | ~8–14 分钟 | Topology vs GotEnzymes2（仅 Km 弹性）；28 条轨迹（`ode_space=log` 改善 `iSB619`/`iIT341`/`iYO844`） |
| `phase3_ecoli_4d_cube.csv` | `ecoli_4d_cube` | 18,000 | ~12–18 分钟 | 6 O2 × 15 shocks × 20 R × 10 `sub_e` |
| `phase3_catpred_closedloop.csv` | `catpred_closedloop` | 6,000 | ~16–24 分钟 | 200×20 `e_coli_core` + 200×10 `iML1515` |
| `phase3_fiveway_closedloop.csv` | `fiveway_closedloop` | 1,175 | ~4–8 分钟 | `e_coli_core` 与 `iML1515` 上的 5 种确定性模式 + `catpred_uq` |
| `phase3_aux_ultra.csv` | `aux_ultra` | 20,000 | ~6–10 分钟 | 10,000 Sys2 + 10,000 Sys3 |
| `phase3_scalability.csv` | `scalability` | 12（含 log 共 20） | ~2–4 分钟 | 含 `nz_qp`、`nv`，最大至 `iJN1463_rich`（`nv=1,026`） |
| `phase3_cobrak_threeway.csv`（P2） | `cobrak_threeway` | 486 | ~30–45 分钟 | 使用 `ecoli_core_drg0.json` 与 `ecoli_core_variability_dict.json` 在 `e_coli_core` 上运行真实非线性 `IPOPT 3.14.20 + MUMPS` NLP |
| `phase3_cobrak_ich360.csv` | `cobrak_ich360` | 126 | ~2 分钟（复用）/ ~16 分钟（全新） | `--reuse-ich360-steady` 保留已核验的 `126/126` IPOPT 稳态解并刷新动态 FEC-MPC |
| `statistical_rigor_summary.json` + `docs/STATISTICAL_ANALYSIS.md` | `compute_benchmark_stats.py` | — | ~1–2 分钟 | 10,000 次 bootstrap 置信区间与 FDR 校正检验 |
| **合计（Stage 0 + Tier B + P2）** | **全部** | **7+7 + 156+156 原始（156+146 有效）增量 + 53,627 扫描** | **~2.2–3.3 小时** | 按需 `c2d-standard-16`（约 `~$0.67/hr` + 80 GB 磁盘）：**`~$1.60–$2.50`**（远低于 `$250` 上限） |

*（注：历史 v0.1 报告了 55,883 条 Phase 3 扫描行 + 350 条 Track 2 行 = 56,233 次唯一运行，原因是 3 个 `cross_species` 检查点使用了旧的 1,152 行网格而非 400 行。可选 `--include-phase12` 会额外增加约 3,355 条 Phase 1/2 行与约 3 分钟墙钟时间。）*

---

## 5. 通过 `scp -O` 拉取结果、核验并删除虚拟机

务必使用 **`scp -O`**（传统 SCP 协议；SFTP 在 Windows 下通过 `connect.exe` HTTP 代理时会卡死）：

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

### 拉取后强制销毁虚拟机与核验

`scp -O` 成功后**立即**删除临时虚拟机，并确认**仅保留 `gcp-us-west1`**：

```powershell
gcloud compute instances delete openfec-v02-rerun --zone=us-west1-b --quiet
gcloud compute instances list --format="table(name,zone,machineType,status)"
```

预期输出：仅存在常驻实例 `gcp-us-west1`（无临时 OpenFEC 虚拟机）。
