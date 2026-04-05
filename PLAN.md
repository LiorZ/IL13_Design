# Execution Plan — IL-13 Mini Protein Binder (80aa, Experiment 2)

**Date**: 2025-02-25
**Target**: IL-13 (PDB 4I77), epitope residues 6-21 and 91-110
**Binder length**: 80 residues (cyclic, C4 75 4)
**Goal**: End-to-end pipeline from backbone generation to final ipSAE-scored candidates, maximally parallelized on Vast.ai

---

## Pipeline Overview

```
Step 1: BoltzGen Backbone Generation ──── 5 Vast.ai instances in parallel (20k each)
          │
Step 2: Backbone Filtering ─────────────── Local (CPU)
          │
Step 3: MPNN Inverse Folding ────────────── 2 Vast.ai instances in parallel
          │
Step 4: Boltz YAML Generation ──────────── Local (CPU), fast
          │
Step 5: Boltz-2 Refolding ─────────────── 3 Vast.ai instances in parallel
          │
Step 6: Refolding Analysis ─────────────── Local (CPU)
          │
Step 7: Refinement MPNN + NLL Scoring ──── up to 4 Vast.ai instances in parallel
          │
Step 8: Refinement Boltz-2 Refolding ───── 2 Vast.ai instances in parallel
          │
Step 9: Final Filtering + ipSAE ────────── Local (CPU)
          │
Step 10: Summary ───────────────────────── Local
```

---

## Step 1: BoltzGen Backbone Generation

> **Context refresh**: Re-read `ClaudeFiles/BOLTZGEN_BACKBONE.md` before starting this step.

### Goal
Generate 100,000 diverse cyclic backbone scaffolds for 80aa binders targeting IL-13.

### Parallelism: 3 instances × 2 rounds (20,000 designs each, 100k total)

Due to BoltzGen Docker image caching constraints, only 3 machines had the image pre-cached and loaded within the 15-minute window. Strategy: Round 1 generates 60k across 3 instances, then the 2 fastest rerun for Round 2 (40k more).

**Round 1 (60k):**

| Instance | Image | GPU | VRAM | Disk | num_designs | Rate |
|----------|-------|-----|------|------|-------------|------|
| BG-1 (32011963) | `liorz/boltzgen-vast-ai:cuda-12.4.1` | 8x RTX 3090 | 24 GB | 40 GB | 20,000 | ~80/min |
| BG-2 (32011361) | `liorz/boltzgen-vast-ai:cuda-12.4.1` | 8x RTX 3090 | 24 GB | 40 GB | 20,000 | ~120/min |
| BG-5 (32011365) | `liorz/boltzgen-vast-ai:cuda-12.4.1` | 8x RTX 4090 | 24 GB | 40 GB | 20,000 | ~200/min |

SSH details:
- BG-1: `root@168.148.126.7:40722`
- BG-2: `root@168.148.126.6:40214`
- BG-5: `root@81.183.231.113:41904`

**Round 2 (40k):** Reuse BG-5 and BG-2 for another 20k each after Round 1 completes.

**Template hash**: `be73827f43f3afcf7d82922601da55dd`

### Procedure per instance
1. Create instance, tag with `exp2_80aa`
2. Upload `config_files/design.yaml` and `targets/4i77.cif`
3. Ensure `design.yaml` references the correct path to `4i77.cif` on the instance
4. Run:
   ```bash
   boltzgen run /workspace/design.yaml \
     --output /workspace/output \
     --protocol protein-anything \
     --steps design \
     --num_designs 20000
   ```
5. Monitor until complete
6. Tar and download `output/intermediate_designs/` (~20,000 CIF files)
7. Destroy instance

### Post-download
- Merge all instance outputs into a single `Length_80/intermediate_designs/` directory
- Rename files with batch prefix to avoid collisions: `batch1_design_00000.cif`, `batch2_design_00000.cif`, etc.
  - Round 1: BG-1 → `batch1_`, BG-2 → `batch2_`, BG-5 → `batch3_`
  - Round 2: BG-5 → `batch4_`, BG-2 → `batch5_`

### Estimated time: 2-4 hours per instance (running in parallel → wall-clock 2-4 hours)
### Estimated cost: ~$5-10 total (5 instances × $0.40-0.70/hr × 3 hrs)

---

## Step 2: Backbone Filtering

> **Context refresh**: Re-read `ClaudeFiles/BACKBONE_FILTER.md` before starting this step.

### Goal
Apply 3 sequential structural filters (Terminal SS, Cyclization Orientation, SASA) to identify scaffolds suitable for sequence design.

### Parallelism: Local, 1 process (serial at ~12 struct/s)

For 100,000 backbones at ~12 struct/s: **~139 minutes (~2.3 hours)**

### Procedure
```bash
source .venv/bin/activate
python scripts/filter_backbones.py \
  --input-dir Length_80/intermediate_designs \
  --output-csv Length_80/filter_results.csv \
  --binding-residues 14,104,107
```

Then extract passing scaffolds:
```bash
python scripts/extract_passing_scaffolds.py \
  --filter-csv Length_80/filter_results.csv \
  --input-dir Length_80/intermediate_designs \
  --output-dir Length_80/passing_scaffolds
```

### Expected yield
- 80aa is longer than the 50-55aa sweet spot documented in Campaign 5
- Conservative estimate: **0.10-0.20%** pass rate → **100-200 passing scaffolds** from 100,000
- SASA filter remains the universal bottleneck (~1%)

### Note on 80aa pass rates
80aa binders have more structural freedom than 50aa, which may improve terminal SS and orientation pass rates, but the SASA bottleneck (~1%) is length-invariant. The longer core may also change the orientation geometry. This is a new length variant — actual rates will be determined empirically.

### Estimated time: ~2.5 hours
### Estimated cost: $0 (local)

---

## Step 3: MPNN Inverse Folding

> **Context refresh**: Re-read `ClaudeFiles/MPNN_STEP.md` before starting this step.

### Goal
Design 10 sequences per passing scaffold per MPNN method (3 methods = 30 sequences/backbone).

### Parallelism: 2 instances (splitting ~100-200 backbones evenly)

| Instance | Image | GPU | VRAM | Disk | Backbones |
|----------|-------|-----|------|------|-----------|
| MPNN-1 | Foundry | 1x RTX 3090 | 24 GB | 40 GB | ~50-100 |
| MPNN-2 | Foundry | 1x RTX 3090 | 24 GB | 40 GB | ~50-100 |

**Template hash**: `60b96e98f7f54c103e01b73ce9bb3055`

### Models
| Model | Checkpoint | Install |
|-------|-----------|---------|
| ProteinMPNN | `proteinmpnn_v_48_020.pt` | `foundry install proteinmpnn` |
| SolubleMPNN | `solublempnn_v_48_020.pt` | `foundry install solublempnn` |
| Enhanced MPNN | `enhanced_mpnn_step_80000.pt` | Manual SCP upload |

### Parameters
- `--number_of_batches 10` (10 seqs/backbone/model)
- `--temperature 0.1`
- `--structure_noise 0.15`
- `--fixed_residues "A1"` (leading Cys) + `--fixed_chains B` (target)
- `--is_legacy_weights True`

### Procedure per instance
1. Create Foundry instance, tag with `exp2_80aa`
2. Install checkpoints
3. Upload half the passing scaffolds + `targets/4i77.cif` + Enhanced MPNN weights
4. Upload and run `scripts/run_mpnn_batch.sh`
5. Monitor (~30-60 min for ~100 backbones × 3 models)
6. Tar and download `mpnn_outputs/`
7. Destroy instance

### Expected output
- 200 backbones × 3 models × 10 seqs = **6,000 sequences** (FASTA + CIF)

### Estimated time: ~45-60 minutes (parallel across 2 instances)
### Estimated cost: ~$0.50-1.00 (2 × 1x3090 @ ~$0.30/hr)

---

## Step 4: Boltz-2 Refolding YAML Generation

> **Context refresh**: Re-read `ClaudeFiles/MPNN_STEP.md` (Part 2: YAML Generation) before starting this step.

### Goal
Generate one Boltz-2 prediction YAML per MPNN-designed sequence.

### Parallelism: Local, fast (minutes)

### Procedure
```bash
source .venv/bin/activate
python scripts/generate_boltz_yamls.py
```

### YAML template
```yaml
sequences:
- protein:
    id: A
    sequence: <IL-13 target, 97 residues>
    msa: empty
- protein:
    id: B
    sequence: <designed binder, ~80 residues>
    msa: empty
templates:
- cif: /root/4i77.cif
  chain_id: A
  template_id: C
```

### Naming convention
`loop80_{backbone_num}_{method}_{batch_num}.yaml`

### Expected output
- **~6,000 YAML files** in `Length_80/boltz_inputs/`
- `mpnn_scores.csv` with all design metadata

### Estimated time: ~5 minutes
### Estimated cost: $0 (local)

---

## Step 5: Boltz-2 Independent Refolding

> **Context refresh**: Re-read `ClaudeFiles/REFOLDING.md` before starting this step.

### Goal
Predict the structure of each binder-target complex independently (3 diffusion samples per design).

### Parallelism: 3 instances, splitting YAMLs evenly (~2,000 each)

| Instance | Image | GPUs | VRAM/GPU | Disk | YAMLs |
|----------|-------|------|----------|------|-------|
| BOLTZ-1 | `liorz/boltz-vast-ai` | 8x RTX 3090 | 24 GB | 60 GB | ~2,000 |
| BOLTZ-2 | `liorz/boltz-vast-ai` | 8x RTX 3090 | 24 GB | 60 GB | ~2,000 |
| BOLTZ-3 | `liorz/boltz-vast-ai` | 8x RTX 3090 | 24 GB | 60 GB | ~2,000 |

**Template hash**: `adf40d9e3ce6d08240402e23f0e9c274`

### Procedure per instance
1. Create 8xGPU instance, tag with `exp2_80aa`
2. Upload `4i77.cif` to `/root/4i77.cif`, verify file size (~850KB)
3. Split YAML files into three batches, upload one batch per instance as tar.gz
4. Run:
   ```bash
   nohup boltz predict /root/boltz_inputs/ \
     --diffusion_samples 3 \
     --devices 8 \
     --out_dir /root/boltz_outputs \
     > /root/boltz_run.log 2>&1 &
   ```
5. Monitor every 15-30 min (batch progress + prediction directory count)
6. Tar, download, destroy instance

### Performance estimate per instance
- ~2,000 YAMLs ÷ 8 GPUs = 250 batches
- 250 batches × 23s/batch ≈ **1.6 hours**
- With overhead: **~2 hours**

### Expected output
- 6,000 prediction directories, each containing 15 files (5 types × 3 models)
- ~5.3 GB compressed total across all 3 instances

### Estimated time: ~2 hours (parallel)
### Estimated cost: ~$5-8 total (3 × 8x3090 @ $1.39/hr × 2 hrs)

---

## Step 6: Refolding Analysis & Backbone Selection

> **Context refresh**: Re-read `ClaudeFiles/REFOLDING_ANALYSIS.md` before starting this step.

### Goal
Apply 4-criteria filtering to identify passing sequences and backbones for refinement.

### Parallelism: Local (CPU)

### Success criteria per sequence (all must hold)
| Metric | Aggregation | Threshold |
|--------|-------------|-----------|
| Complex RMSD | max across samples | < 4 A |
| ipTM | median across samples | > 0.75 |
| N-C terminal distance | max across samples | < 6 A |
| Internal RMSD | max across samples | <= 1.5 A |

### Backbone passes if >= 25% of its sequences pass all 4 criteria.

### Procedure
1. Merge downloaded Boltz outputs from all 3 instances
2. Run metric extraction:
   ```bash
   python scripts/extract_all_metrics.py \
     --predictions-dir Length_80/boltz_outputs/boltz_results_boltz_inputs/predictions \
     --output Length_80/all_confidence_metrics.csv \
     --scaffolds-dir Length_80/passing_scaffolds \
     --bb-binder-chain A --bb-target-chain B \
     --ref-binder-chain B --ref-target-chain A \
     --design-id-parts 2 --n-models 3
   ```
3. Filter sequences and identify passing backbones
4. Collect passing backbone CIFs + best-sample refolded CIFs into `Length_80/passing_25/`

### Expected yield
- ~0.1% of designs pass all 4 criteria → ~6 passing sequences
- ~2-4 passing backbones (at 25% threshold)
- Complex RMSD is the dominant bottleneck

### Estimated time: ~30 minutes
### Estimated cost: $0 (local)

---

## Step 7: Refinement — MPNN Generation + NLL Scoring

> **Context refresh**: Re-read `ClaudeFiles/REFINEMENT_STEP.md` (Steps 1-3) before starting this step.

### Goal
Expand sequence diversity for each passing backbone: 10,000 seqs × 3 methods → NLL score → select top 1,000.

### Parallelism: 1 instance per passing backbone (up to 4 instances simultaneously)

| Instance | Image | GPU | VRAM | Disk | Backbone |
|----------|-------|-----|------|------|----------|
| REF-MPNN-1 | Foundry | 1x RTX 3090 | 24 GB | 40 GB | Backbone A |
| REF-MPNN-2 | Foundry | 1x RTX 3090 | 24 GB | 40 GB | Backbone B |
| REF-MPNN-3 | Foundry | 1x RTX 3090 | 24 GB | 40 GB | Backbone C |
| REF-MPNN-4 | Foundry | 1x RTX 3090 | 24 GB | 40 GB | Backbone D |

**Template hash**: `60b96e98f7f54c103e01b73ce9bb3055`

### Parameters (refinement scale)
- `--batch_size 100 --number_of_batches 100` (10,000 seqs/backbone/model)
- `--temperature 0.1`
- `--structure_noise 0.15`
- `--fixed_residues` depending on backbone CIF chain assignment
- `--is_legacy_weights True`

### Procedure per instance
1. Create Foundry instance, tag with `exp2_80aa`
2. Install checkpoints
3. Upload single backbone CIF + target CIF + Enhanced MPNN weights
4. Upload and run `scripts/run_refine_and_score.sh`
   - Phase 1: Generate 10,000 seqs × 3 models = 30,000 sequences
   - Phase 2: NLL score each method's sequences with model-matched checkpoint
5. Monitor until both phases complete (~2-3 hours)
6. Tar and download `mpnn_outputs/` + `scores/`
7. Destroy instance

### Post-download (local)
1. For each backbone, merge NLL scores across 3 methods
2. Sort by NLL ascending, select top 1,000 sequences
3. Generate Boltz-2 refolding YAMLs for selected sequences

### Expected output per backbone
- 30,000 sequences generated
- 30,000 NLL scores
- Top 1,000 selected for refolding

### Estimated time: ~2-3 hours per instance (all running in parallel → wall-clock 2-3 hours)
### Estimated cost: ~$1-4 total (4 × $0.30/hr × 3 hrs)

---

## Step 8: Refinement — Boltz-2 Refolding

> **Context refresh**: Re-read `ClaudeFiles/REFINEMENT_STEP.md` (Steps 4-6) and `ClaudeFiles/REFOLDING.md` before starting this step.

### Goal
Refold the top 1,000 selected sequences per backbone with 3 diffusion samples each.

### Parallelism: Split across instances based on total YAMLs

For 4 backbones × 1,000 seqs = 4,000 YAMLs total:

| Instance | Image | GPUs | YAMLs | Batches |
|----------|-------|------|-------|---------|
| REF-BOLTZ-1 | `liorz/boltz-vast-ai` | 8x RTX 3090 | 2,000 | 250 |
| REF-BOLTZ-2 | `liorz/boltz-vast-ai` | 8x RTX 3090 | 2,000 | 250 |

**Template hash**: `adf40d9e3ce6d08240402e23f0e9c274`

### Procedure
Same as Step 5 — upload YAMLs + 4i77.cif, run `boltz predict`, monitor, download.

### Performance estimate per instance
- 250 batches × 23s/batch ≈ **1.6 hours**
- With overhead: **~2 hours**

### Estimated time: ~2 hours (parallel)
### Estimated cost: ~$3-6 total (2 × 8x3090 @ $1.39/hr × 2 hrs)

---

## Step 9: Final Filtering + ipSAE

> **Context refresh**: Re-read `ClaudeFiles/REFINEMENT_STEP.md` (Steps 7-9) and `ClaudeFiles/REFOLDING_ANALYSIS.md` before starting this step.

### Goal
Apply REFOLDING_ANALYSIS 4-criteria filter to refinement outputs, then compute ipSAE for passing designs.

### Parallelism: Local (CPU)

### Procedure
1. Merge refinement Boltz outputs
2. Run `scripts/extract_all_metrics.py` on refinement predictions
3. Filter with same 4 criteria (complex RMSD < 4, ipTM > 0.75, N-C dist < 6, internal RMSD <= 1.5)
4. Run ipSAE on all passing designs:
   ```bash
   python scripts/run_ipsae.py --length-dir Refinement_80/ --top <N_PASSING>
   ```
5. Compile final metrics:
   ```bash
   python scripts/compile_metrics.py --length-dir Refinement_80/
   ```

### ipSAE thresholds
| ipSAE | Interpretation |
|-------|----------------|
| > 0.7 | High confidence — strong binding signal |
| 0.4-0.7 | Moderate — worth investigating |
| < 0.1 | No binding signal |

### Expected yield
- ~0.1% of refolded designs pass all 4 criteria → ~4 passing per 4,000
- ipSAE > 0.7: ~1 in 1,000 refolded designs → ~4 candidates total (optimistic)

### Estimated time: ~1-2 hours
### Estimated cost: $0 (local)

---

## Step 10: Summary

### Procedure
Write `SUMMARY.md` with:
- All metrics for designs with ipSAE > 0.4
- Best candidates ranked by ipSAE
- Per-backbone performance breakdown
- Method attribution (which MPNN method produced the best designs)
- File paths to all relevant data

---

## Timeline Summary

```
Hour  0 ──── Launch 5 BoltzGen instances (Step 1)
              │
Hour  3 ──── Download backbones, merge, start filtering (Step 2)
              │
Hour  5.5 ── Filtering done (~2.3 hrs for 100k), launch 2 MPNN instances (Step 3)
              │
Hour  6.5 ── MPNN done, generate YAMLs (Step 4), launch 3 Boltz instances (Step 5)
              │
Hour  8.5 ── Refolding done, download, analyze (Step 6)
              │
Hour  9 ──── Refolding analysis done, launch refinement MPNN instances (Step 7)
              │
Hour 12 ──── Refinement MPNN done, select top seqs, launch refinement Boltz (Step 8)
              │
Hour 14 ──── Refinement refolding done, download, final analysis (Step 9)
              │
Hour 15.5 ── ipSAE scoring complete, write summary (Step 10)
```

**Total wall-clock time: ~15.5 hours** (with aggressive parallelism)
**Sequential time (no parallelism): ~24+ hours**

---

## Cost Summary

| Step | Instances | GPU Config | Hours | Est. Cost |
|------|-----------|-----------|-------|-----------|
| 1 - BoltzGen | 5 | 1x 4090 each | ~3 | $5-10 |
| 3 - MPNN | 2 | 1x 3090 each | ~1 | $0.50-1.00 |
| 5 - Refolding | 3 | 8x 3090 each | ~2 | $5-8 |
| 7 - Refinement MPNN | 1-4 | 1x 3090 each | ~3 | $1-4 |
| 8 - Refinement Boltz | 2 | 8x 3090 each | ~2 | $3-6 |
| **Total** | | | | **$15-29** |

---

## Instance Inventory (Peak Concurrent)

| Phase | Max Concurrent Instances | Total GPUs |
|-------|--------------------------|------------|
| Backbone generation | 5 BoltzGen instances | 5 GPUs |
| MPNN + Refolding | 2 MPNN + 3 Boltz instances | 26 GPUs |
| Refinement | 4 MPNN or 2 Boltz instances | 4-16 GPUs |

Peak GPU demand: **26 GPUs** (during Step 5 refolding)

---

## Directory Structure

```
exp2_length_80_20260225/
├── config_files/
│   └── design.yaml                      # BoltzGen config (80aa binder)
├── targets/
│   └── 4i77.cif                         # IL-13 target structure
├── models/
│   └── enhanced_mpnn_step_80000.pt      # Enhanced MPNN weights
├── scripts/                             # All pipeline scripts
├── Length_80/
│   ├── intermediate_designs/            # Step 1: 100,000 BoltzGen backbones
│   ├── filter_results.csv               # Step 2: per-backbone filter metrics
│   ├── passing_scaffolds/               # Step 2: CIFs passing all 3 filters
│   ├── mpnn_outputs/                    # Step 3: MPNN-designed sequences
│   │   ├── proteinmpnn/
│   │   ├── solublempnn/
│   │   └── enhanced/
│   ├── mpnn_scores.csv                  # Step 4: design metadata
│   ├── boltz_inputs/                    # Step 4: refolding YAMLs
│   ├── boltz_outputs/                   # Step 5: Boltz-2 predictions
│   ├── all_confidence_metrics.csv       # Step 6: extracted metrics
│   └── passing_25/                      # Step 6: passing backbone CIFs
├── Refinement_80/
│   ├── backbones/                       # Passing backbone CIFs for refinement
│   ├── mpnn_outputs/                    # Step 7: 10,000×3 sequences/backbone
│   ├── scores/                          # Step 7: NLL scores
│   ├── selected/                        # Step 7: top 1,000 per backbone
│   ├── boltz_inputs/                    # Step 7: refinement refolding YAMLs
│   ├── boltz_outputs/                   # Step 8: refinement Boltz-2 predictions
│   ├── all_confidence_metrics.csv       # Step 9: refinement metrics
│   ├── ipsae_results.csv                # Step 9: ipSAE scores
│   └── all_metrics.csv                  # Step 9: final compiled metrics
├── PLAN.md                              # This file
└── SUMMARY.md                           # Step 10: final results
```

---

## Risk Factors & Mitigations

| Risk | Impact | Mitigation |
|------|--------|------------|
| 80aa is a new length variant — pass rates unknown | May get fewer/more passing scaffolds | Generated 100,000 backbones (5x typical) to compensate |
| Vast.ai instance dies mid-run | Lost compute, must restart | Filter for `reliability > 0.95`, monitor every 15-30 min |
| 0 passing backbones at Step 6 | Cannot proceed to refinement | Lower ipTM threshold to 0.6, or relax success_threshold to 10% |
| SCP drops on large Boltz outputs | Must retry or split-download | Use split-download fallback (50MB chunks) per REFOLDING.md |
| BoltzGen instance takes >15 min to load | Wastes time | Destroy and relaunch on a different machine |
| Enhanced MPNN weights upload fails | Missing 1 of 3 MPNN methods | Verify file size after SCP, re-upload if truncated |

---

## Key Configuration Notes

- **Instance tagging**: Tag every Vast.ai instance with `--label exp2_80aa` immediately after creation, since other projects share the same account. Use `vastai label instance <id> exp2_80aa`. This applies to all steps (BoltzGen, MPNN, Boltz refolding, refinement).
- **Binding residues for orientation filter**: `14,104,107` (IL-13 specific from BACKBONE_FILTER.md)
- **Target chain in 4i77.cif**: `label_asym_id: C` (= `auth_asym_id: Z`)
- **Boltz template mapping**: `chain_id: A` (YAML target), `template_id: C` (CIF chain)
- **Backbone CIF chain mapping**: A = binder, B = target (BoltzGen convention)
- **Refolded CIF chain mapping**: A = target, B = binder (Boltz-2 convention)
- **Fixed residues for MPNN**: `A1` (leading Cys) + `--fixed_chains B` (target)
- **IL-13 target sequence starts with**: `TALRELIEELV` (used for binder/target split in FASTA)
