# DTU HPC — Glucose Monte Carlo Simulation: Documentation & Performance Analysis

> **Author:** Nicolò Pandolfo (`s240103`)
> **Last updated:** 20 February 2026
> **Cluster:** DTU Central HPC (LSF 10)

---

## Table of Contents

1. [Architecture Overview](#1-architecture-overview)
2. [File Inventory](#2-file-inventory)
3. [Simulation Parameters](#3-simulation-parameters)
4. [Run Results — February 18, 2026](#4-run-results--february-18-2026)
5. [Cluster Capabilities](#5-cluster-capabilities)
6. [Performance Analysis & Optimization Roadmap](#6-performance-analysis--optimization-roadmap)
7. [Quick-Reference Commands](#7-quick-reference-commands)

---

## 1. Architecture Overview

The simulation is split into a **parallel job-array** architecture on DTU's LSF
scheduler, avoiding the need for MATLAB Parallel Computing Toolbox:

```
┌──────────────────┐
│ config_glucose_   │  Single source of truth
│ v2.m             │  (wavelengths, grid, photons, tissue params)
└────────┬─────────┘
         │
         ▼
┌──────────────────────────────────────────────┐
│     submit_glucose_v2_parallel.sh            │
│  Submits LSF job array [1–N_LAMBDA]          │
│  + dependency gather job                     │
└────────┬────────────────────────┬────────────┘
         │                        │
    ┌────▼────┐              ┌────▼────┐
    │Worker 1 │  ...  ...    │Worker N │   (one per wavelength)
    │  3 MC   │              │  3 MC   │   (baseline + μ_a pert + μ_s' pert)
    │ runs    │              │ runs    │
    └────┬────┘              └────┬────┘
         │                        │
         ▼                        ▼
    wl001.mat              wlN.mat
         │                        │
         └────────┬───────────────┘
                  ▼
    ┌───────────────────────────┐
    │ analysis_glucose_v2_      │
    │ gather.m                  │   Combines all per-λ .mat files
    │ (dependency job)          │   → glucose_v2_results_<site>.mat
    └─────────────┬─────────────┘
                  │
                  ▼  (download via scp)
    ┌───────────────────────────┐
    │ analysis_glucose_v2_      │
    │ plot.m  (LOCAL)           │   7 interactive figures on your Mac
    └───────────────────────────┘
```

**Key design decisions:**
- No MATLAB Parallel Toolbox needed — parallelism is at the OS/scheduler level
- Each worker is fully independent (embarrassingly parallel)
- Wavelength index passed via `LSB_JOBINDEX` environment variable
- Gather job uses LSF dependency (`-w "done(GlucoseV2)"`) to auto-run after all workers

---

## 2. File Inventory

| File | Role | Runs on |
|------|------|---------|
| `config_glucose_v2.m` | Single source of truth for all parameters | HPC |
| `analysis_glucose_v2_worker.m` | Parallel worker — 3 MC sims for 1 wavelength | HPC |
| `analysis_glucose_v2_gather.m` | Combines per-λ results into final `.mat` | HPC |
| `analysis_glucose_v2_compute.m` | Sequential version (all λ in one job) | HPC |
| `analysis_glucose_v2_plot.m` | Loads `.mat`, produces all figures | Local Mac |
| `submit_glucose_v2_parallel.sh` | LSF job array submission (parallel) | HPC |
| `submit_glucose_v2.sh` | LSF single-job submission (sequential) | HPC |
| `setup_hpc.sh` | One-time: rsync project to HPC | Local Mac |
| `download_results.sh` | scp results from HPC | Local Mac |
| `compile_mex.sh` | Compile MCmatlab MEX on HPC | HPC |

---

## 3. Simulation Parameters

### Current Configuration (`config_glucose_v2.m`)

| Parameter | Value |
|-----------|-------|
| **Wavelengths** | Band I: 700:10:1200 nm (51 λ), Band II: 1400:10:1900 nm (51 λ) → **102 total** |
| **Photons/wavelength** | 3 × 10⁶ |
| **MC runs/wavelength** | 3 (baseline, +10% μ_a, −5% μ_s') |
| **Voxel grid** | 151 × 151 × 460 |
| **Domain size** | 0.596 × 0.596 × 0.202 cm³ |
| **Body site** | Temple (epidermal thickness: 117.2 µm) |
| **VAD** | 32.8% (site-specific) |
| **Glucose range** | 5 → 20 mM (ΔC = 15 mM) |
| **Emitter** | 1 mm × 1 mm, isotropic angular, P = 1 W |
| **Sensor** | 1 mm × 1 mm, gap = 0.5 mm from emitter |
| **Memory/worker** | 8 GB |
| **Wall time/worker** | 12:00 (h:mm) |

### Gap in wavelength grid (1200–1400 nm)

The 1200–1400 nm region is intentionally skipped because water absorption
dominates heavily there (μ_a > 10 cm⁻¹), causing very short photon path lengths
and negligible sensitivity to dermal glucose changes. This makes it
spectroscopically uninteresting for this application.

---

## 4. Run Results — February 18, 2026

### Job IDs

| Job | LSF ID | Type |
|-----|--------|------|
| Worker array | 27832508 | `GlucoseV2[1-102]` |
| Gather | 27832509 | `GlucoseV2_gather` |

### Timing Summary

| Metric | Value |
|--------|-------|
| **Total worker CPU time** | 229 hours (summed across 102 workers) |
| **Actual wall-clock time** | ~2 hours 9 min (19:18 → 21:27) |
| **Speedup factor** | ~107× vs sequential |
| **Per-worker min** | 76.4 min (4,581 s) — λ = 1440 nm |
| **Per-worker max** | 205.7 min (12,344 s) — λ = 1620 nm |
| **Per-worker average** | 149.3 min (8,960 s) |
| **Per-worker median** | 148.0 min (8,879 s) |
| **P10 / P90** | 126 min / 175 min |
| **Gather job** | 41 s |
| **Worker memory (actual)** | ~1.4 GB peak (of 8 GB requested) |

### Wall-clock breakdown

```
18:00:20  Submit
~18:15    First workers start running (queue wait ~15 min)
19:18     Fastest worker finishes (λ=1440nm, 76 min)
21:27     Slowest worker finishes (λ=1620nm, 206 min)
21:28     Gather job completes (41 s)
────────────────────────────────────────
          Total: ~3h 28min submit-to-done (including queue wait)
          Compute wall-clock: ~2h 09min
```

### Output file

`glucose_v2_results_Temple.mat` — 16 KB, contains all raw reflectance
fractions, derived sensitivities, ΔR/R, ΔP, and full parameter snapshot.

---

## 5. Cluster Capabilities

### DTU HPC (LSF 10) — Hardware

| Component | Spec |
|-----------|------|
| **Total nodes** | ~400 |
| **Node types** | Intel Xeon (Gold 6126/6226R/6342/Platinum 8462Y+), AMD EPYC (7542/7543/9554) |
| **Cores per node** | 24 – 128 |
| **RAM per node** | 128 GB – 1,536 GB |
| **Interconnect** | FDR/EDR InfiniBand + 10 GbE |
| **Storage** | Home (NFS, quota-based), Scratch (high-throughput) |

### Queue Limits (`hpc` queue)

| Limit | Value |
|-------|-------|
| **`TASKLIMIT`** (max cores per job) | 128 |
| **`JL/U`** (jobs per user) | **Unlimited** (`-`) |
| **`JL/P`** (jobs per project) | **Unlimited** (`-`) |
| **`MAX`** (queue total jobs) | **Unlimited** (`-`) |
| **Wall time (`-W`)** | User-specified; no queue-enforced maximum. DTU docs use 24:00 as standard. |
| **Default wall time** (if omitted) | 15 minutes |
| **Scheduling** | Fairshare + Backfill |

### Practical limits for your use case

- **No hard cap on simultaneous array tasks.** You ran 102 and they all dispatched.
  Users on the cluster routinely run hundreds of simultaneous tasks.
- **Fairshare priority** decays as you consume more CPU-hours, so very large
  batches (1000+) may see increasing queue wait times, but won't be rejected.
- **Memory:** your workers only used ~1.4 GB of the 8 GB requested. You could
  safely reduce to 2–4 GB to improve scheduling priority.

---

## 6. Performance Analysis & Optimization Roadmap

### 6.1 Current Baseline

```
102 wavelengths × 3 runs × 3M photons
Grid: 151×151×460 = 10.5M voxels
Avg worker time: 149 min (2.5 hours)
Wall clock: ~2.1 hours compute
Total CPU: 229 hours
```

### 6.2 What Fits in a 6-Hour Worker?

With 6 hours (360 min) per worker and the current avg of 149 min/worker for
3M photons on a 151³ grid, each worker has a **~2.4× budget multiplier**.

Since MC photon transport scales **linearly** with photon count, and
approximately linearly with voxel count for fixed domain size:

| Upgrade | Photons | Grid | Est. time/worker | Fits in 6h? |
|---------|---------|------|-------------------|-------------|
| **Current** | 3M | 151×151×460 | 149 min | ✅ (2.5h) |
| **2× photons** | 6M | 151×151×460 | ~298 min | ✅ (5.0h) |
| **2.4× photons** | 7.2M | 151×151×460 | ~358 min | ✅ (6.0h) — max |
| **3× photons** | 9M | 151×151×460 | ~447 min | ❌ (7.5h) |
| **Same photons, finer grid** | 3M | 201×201×600 | ~260 min* | ✅ (4.3h) |
| **2× photons + finer grid** | 6M | 201×201×600 | ~520 min* | ✅ (8.7h) — ❌ |

*Grid scaling is sublinear — more voxels means finer spatial resolution but
similar photon path computation; the overhead is mostly in geometry lookup.

### 6.3 Optimization Scenarios

#### Scenario A: Denser Wavelength Grid (Recommended First Step)

**Current:** 10 nm steps → 102 wavelengths
**Upgrade to 5 nm steps:** 700:5:1200 (101) + 1400:5:1900 (101) = **202 wavelengths**
**Upgrade to 2 nm steps:** 700:2:1200 (251) + 1400:2:1900 (251) = **502 wavelengths**

| Step size | Workers | CPU hours (est.) | Wall clock (est.) | Improvement |
|-----------|---------|-------------------|--------------------|-------------|
| 10 nm (current) | 102 | 229 h | ~2.1 h | — |
| 5 nm | 202 | ~454 h | ~2.5 h | 2× spectral resolution |
| 2 nm | 502 | ~1,127 h | ~3.5 h* | 5× spectral resolution |
| 1 nm | 1002 | ~2,254 h | ~5–6 h* | 10× spectral resolution |

*Wall clock increases because the cluster can't schedule 500+ single-core jobs
as instantly — fairshare priority decreases and some workers queue longer.
Still very manageable with 6h wall time.

**Verdict:** Denser wavelengths is the **easiest and most impactful** upgrade.
Going to 5 nm or even 2 nm steps costs essentially the same wall clock but
gives you much smoother spectra and reveals fine spectral features (water
overtones, C-H, O-H sub-bands) that 10 nm steps may alias.

#### Scenario B: More Photons (Reduce MC Noise)

**Current:** 3M photons → SNR ∝ √N

| Photons | Relative SNR | Time/worker | Wall clock |
|---------|-------------|-------------|------------|
| 3M (current) | 1.0× | 2.5 h | ~2.1 h |
| 7M | 1.5× | 5.8 h | ~5.8 h |
| 10M | 1.8× | 8.3 h | ❌ needs 9h |
| 30M | 3.2× | 25 h | ❌ needs multi-worker |

To get 10M+ photons within 6h, you could **split a single wavelength across
multiple workers** (run 3×3M on 3 workers and average), but this adds gather
complexity.

**Verdict:** Increasing to ~7M photons (1.5× SNR) is the max that fits in
6h with the current grid. Diminishing returns beyond that.

#### Scenario C: Fill the 1200–1400 nm Gap

Adding the water-absorption band:

- 1200:10:1400 = 21 extra wavelengths (→ 123 total)
- 1200:5:1400 = 41 extra wavelengths (→ 143 with 5 nm elsewhere)

**Cost:** ~21 more workers × 2.5h = 52.5 CPU-hours, 0 extra wall clock

**Value:** Marginal for glucose sensing (deep water absorption kills signal),
but useful for **completeness** in a thesis. The reflectance will be very
low in this band, yielding tiny ΔP values, but plotting the full spectrum
shows *why* it's avoided.

#### Scenario D: Multiple Body Sites in Parallel

6 body sites × 102 wavelengths = **612 simultaneous workers**

| Sites | Workers | CPU hours | Wall clock (est.) |
|-------|---------|-----------|---------------------|
| 1 (Temple) | 102 | 229 h | ~2.1 h |
| 6 (all sites) | 612 | ~1,374 h | ~3–4 h (fairshare hit) |

**Verdict:** You can run all 6 body sites simultaneously with minimal
wall-clock penalty. The `config_glucose_v2.m` already has the body-site
look-up table — you'd just need to parameterize `BODY_SITE` per worker
(e.g., array indices 1–102 = Temple, 103–204 = Fingertip, etc.).

#### Scenario E: Multiple Source-Detector Gaps

Varying `sensorGap_cm` (e.g., 0.3, 0.5, 0.7, 1.0, 1.5, 2.0 mm) adds
another dimension. 6 gaps × 102 wavelengths = 612 workers.

**Verdict:** Same overhead structure as multi-site. Can even combine:
6 sites × 6 gaps × 102 λ = 3,672 workers — still feasible on the cluster
(runs ~6–8h wall clock with fairshare delay), but eats ~8,200 CPU-hours.

### 6.4 "Maximum Performance" Estimate

If you want the densest, most comprehensive sweep that fits in **6 hours
wall time per worker** and **~6 hours total wall clock**:

```
Wavelengths:    700:2:1200 + 1400:2:1900         = 502 λ
Photons:        7M per wavelength                 = 2.4× current SNR
Grid:           151×151×460 (unchanged)           = proven stable
Body sites:     1 (Temple)                        = focused
Workers:        502
Est. CPU/worker: ~5.8 hours
Est. wall clock: ~6 hours (some queue delay)
Est. total CPU:  ~2,900 hours
Memory/worker:   4 GB (reduce from 8 GB)
```

**What you gain:**
- 5× spectral resolution (2 nm steps reveal fine O-H/C-H sub-bands)
- 1.5× noise reduction (√(7M/3M))
- Same wall-clock time as before (fully parallel)

**For a thesis sweep (multi-site + dense):**
```
Wavelengths:    700:5:1200 + 1400:5:1900         = 202 λ
Photons:        5M per wavelength
Body sites:     6 (all)
Workers:        202 × 6 = 1,212
Est. CPU/worker: ~4 hours
Est. wall clock: ~6–8 hours (fairshare)
Est. total CPU:  ~4,850 hours
```

### 6.5 Summary — What to Prioritize

| Priority | Upgrade | Cost | Impact |
|----------|---------|------|--------|
| **1** | **Denser λ (5 or 2 nm)** | Same wall clock | Smooth spectra, reveal fine features |
| **2** | **More photons (5–7M)** | +2× per worker | Less MC noise in ΔR/R |
| **3** | **All 6 body sites** | 6× workers, ~same wall clock | Complete thesis comparison |
| **4** | **Multiple gaps** | Nx workers | Source-detector optimization |
| **5** | **Fill 1200–1400 gap** | +20–40 workers | Completeness (low glucose sensitivity there) |
| **6** | **Finer grid** | +1.5–2× per worker | Marginal spatial accuracy gain |

---

## 7. Quick-Reference Commands

### Submit and Monitor

```bash
# Submit parallel job
ssh s240103@login1.hpc.dtu.dk
source /lsf/conf/profile.lsf
cd ~/MCmatlab/nicolo_thesis/hpc
bash submit_glucose_v2_parallel.sh

# Monitor
bjobs -w                    # all your jobs
bjobs -p                    # pending jobs with reasons
bpeek <JOBID>               # live output of running job
bhist -a                    # completed job history
bkill <JOBID>               # cancel a job
bkill 0                     # cancel ALL your jobs

# Check results
ls -la ~/MCmatlab/nicolo_thesis/hpc/glucose_v2_wl*.mat | wc -l
ls -la ~/MCmatlab/nicolo_thesis/hpc/glucose_v2_results_*.mat
```

### Download Results

```bash
# From your Mac:
cd /path/to/ankrh-MCmatlab-4/nicolo_thesis/hpc
./download_results.sh s240103

# Or manually:
scp s240103@transfer.gbar.dtu.dk:~/MCmatlab/nicolo_thesis/hpc/glucose_v2_results_Temple.mat .
```

### Re-upload After Local Edits

```bash
# Single file:
scp config_glucose_v2.m s240103@transfer.gbar.dtu.dk:~/MCmatlab/nicolo_thesis/hpc/

# Full project:
./setup_hpc.sh s240103
```

---

## Appendix: Per-Worker Timing Distribution

```
                  ┌─────────────────────────────────────────────────┐
                  │  Worker time distribution (102 workers)         │
                  │                                                 │
  Count           │         ██                                      │
   30  ─          │        ████                                     │
                  │       ██████                                    │
   20  ─          │      ████████                                   │
                  │     ██████████                                  │
   10  ─          │    ████████████    ██                            │
                  │  ████████████████████  ██                       │
    0  ─          │████████████████████████████                     │
                  └─────────────────────────────────────────────────┘
                  76   100   125   149   175   206  min
                  min  P10   ──    avg   P90   max
```

Band I (700–1200 nm) workers averaged ~148 min.
Band II (1400–1900 nm) workers averaged ~150 min, with more variance due to
the much higher water absorption at longer wavelengths.
