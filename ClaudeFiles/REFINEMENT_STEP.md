## Refinement Step — Expanding Sequence Diversity for Passing Backbones

This document describes the refinement step that follows `REFOLDING_ANALYSIS.md`. At this point you have a set of **passing backbones** — scaffolds where at least 25% of initial MPNN sequences survived all four structural filters (complex RMSD, ipTM, N-C distance, internal RMSD).

The refinement step dramatically expands sequence diversity for each passing backbone by generating 10,000× more MPNN sequences per backbone, scoring them, selecting the best 1,000, refolding with Boltz-2, filtering, and computing ipSAE on survivors.

---

### Overview

```
passing_N/ backbones
    │
    ▼
[Step 1] MPNN sequence generation (10,000 seqs × 3 methods × N backbones)
    │
    ▼
[Step 2] NLL scoring (teacher-forcing log probability)
    │
    ▼
[Step 3] Select top 1,000 sequences per backbone by NLL
    │
    ▼
[Step 4] Generate Boltz-2 refolding YAMLs
    │
    ▼
[Step 5] Boltz-2 independent refolding (3 diffusion samples)
    │
    ▼
[Step 6] Download results
    │
    ▼
[Step 7] REFOLDING_ANALYSIS filtering (4 criteria)
    │
    ▼
[Step 8] ipSAE scoring on passing designs
    │
    ▼
[Step 9] Compile final all_metrics.csv
```

---

### Input

- Passing backbone CIF files from `REFOLDING_ANALYSIS.md` Step 4, located in `passing_N/`
- Each backbone has a `backbone_id` (e.g., `loop55_01905`) and a CIF file

**Important — which CIF to use as the MPNN input backbone**:

For refinement, the backbone CIF used for MPNN must match the structure that MPNN expects: chain A = binder, chain B = target. There are two scenarios:

1. **If using original BoltzGen backbone CIFs** (from `passing_scaffolds/`): These already have chain A = binder, chain B = target. Use directly.

2. **If using a best-sample refolded CIF** (from `passing_N/`): Boltz-2 refolded CIFs have chain A = target, chain B = binder — the **opposite** of what MPNN expects. You must either swap chains or set MPNN's `--fixed_residues` accordingly (fix chain A instead of B).

In Campaign 5 refinement runs, the best-sample refolded CIFs were used as backbones (chain A = target, chain B = binder), with `--fixed_residues` adjusted to fix chain A and position B1.

---

### Step 1: MPNN Sequence Generation

Generate 10,000 sequences per backbone per MPNN method using the Foundry MPNN tool on a Vast.ai GPU instance.

#### MPNN Models

| Model | Foundry `model_type` | Checkpoint | Notes |
|---|---|---|---|
| ProteinMPNN | `protein_mpnn` | `proteinmpnn_v_48_020.pt` | `foundry install proteinmpnn` |
| SolubleMPNN | `protein_mpnn` | `solublempnn_v_48_020.pt` | `foundry install solublempnn` |
| Enhanced MPNN | `ligand_mpnn` | `enhanced_mpnn_step_80000.pt` | Manual upload (finetuned LigandMPNN via ResiDPO) |

All three models use `--is_legacy_weights True`.

#### Parameters

| Parameter | Value | Notes |
|---|---|---|
| `--batch_size` | 100 | Sequences per batch |
| `--number_of_batches` | 100 | Total: 100 × 100 = 10,000 sequences per backbone per model |
| `--temperature` | 0.1 | Low temperature for high-quality sequences |
| `--structure_noise` | 0.15 | Gaussian noise level |
| `--fixed_residues` | See below | Fix the leading Cys + all target residues |

#### Fixed Residues

The leading Cysteine on the binder chain must be fixed (cyclic disulfide constraint), and the entire target chain must be fixed.

For refolded CIFs (chain A = target, chain B = binder):
```bash
# Fix B1 (binder leading Cys) + all of chain A (target, residues 1-97)
FIXED_RES="B1"
for i in $(seq 1 97); do
    FIXED_RES="$FIXED_RES,A$i"
done
```

For original backbone CIFs (chain A = binder, chain B = target):
```bash
# Fix A1 (binder leading Cys) + use --fixed_chains B
--fixed_residues "A1" --fixed_chains B
```

**Important**: Do NOT use `--designed_chains` and `--fixed_chains` together — they conflict.

#### Vast.ai Instance Setup

```bash
# Create instance with Foundry image
vastai create instance <offer_id> \
  --template_hash 60b96e98f7f54c103e01b73ce9bb3055 \
  --disk 40

# Install checkpoints on instance
ssh -i ~/.ssh/id_vastai -p <port> root@<host> \
  'source /venv/main/bin/activate && \
   uv pip install "rc-foundry[all]" && \
   foundry install proteinmpnn && \
   foundry install solublempnn'

# Upload backbone CIFs
scp -i ~/.ssh/id_vastai -P <port> passing_N/backbone_*.cif root@<host>:/workspace/backbones/

# Upload target structure
scp -i ~/.ssh/id_vastai -P <port> targets/4i77.cif root@<host>:/workspace/backbones/

# Upload Enhanced MPNN weights
scp -i ~/.ssh/id_vastai -P <port> ../models/enhanced_mpnn_step_80000.pt root@<host>:/workspace/checkpoints/
```

GPU: RTX 3090 or 4090, min 24 GB VRAM.

#### Batch Script

Create a shell script (e.g., `run_refine_mpnn.sh`) that loops over all backbone CIFs and runs all 3 MPNN models. See `scripts/run_mpnn_batch.sh` for the template, adjusting `--batch_size 100 --number_of_batches 100` instead of `--number_of_batches 10`.

```bash
# Run on instance
scp -i ~/.ssh/id_vastai -P <port> run_refine_mpnn.sh root@<host>:/workspace/
ssh -i ~/.ssh/id_vastai -p <port> root@<host> \
  'source /venv/main/bin/activate && nohup bash /workspace/run_refine_mpnn.sh > /workspace/mpnn.log 2>&1 &'
```

#### Expected Output

Per backbone: 3 FASTA files (one per method), each containing 10,000 sequences.
For N backbones: 3N FASTA files, 30,000N total sequences.

---

### Step 2: NLL Scoring

Score all generated sequences using teacher-forcing NLL (negative log-likelihood). Lower NLL = better sequence for the backbone.

**Each sequence is scored by the same model that generated it** (model-matched scoring):
- ProteinMPNN sequences → scored with `proteinmpnn_v_48_020.pt`
- SolubleMPNN sequences → scored with `solublempnn_v_48_020.pt`
- Enhanced MPNN sequences → scored with `enhanced_mpnn_step_80000.pt`

**Script**: `scripts/score_sequences.py`

This script:
1. Loads the specified MPNN model in teacher-forcing mode (via `mpnn --score_only`)
2. Feeds the backbone structure + each designed sequence through the model
3. Computes per-residue NLL over binder positions only
4. Returns the mean NLL per sequence

#### Running

Add a scoring phase to the same Vast.ai instance after MPNN generation completes:

```bash
# Upload scoring script
scp -i ~/.ssh/id_vastai -P <port> scripts/score_sequences.py root@<host>:/workspace/

# Checkpoint paths
PROTEINMPNN_CKPT="/root/.foundry/checkpoints/proteinmpnn_v_48_020.pt"
SOLUBLEMPNN_CKPT="/root/.foundry/checkpoints/solublempnn_v_48_020.pt"
ENHANCED_CKPT="/workspace/checkpoints/enhanced_mpnn_step_80000.pt"

# Score each method's sequences with the SAME model that generated them
for BACKBONE in /workspace/backbones/<backbone>.cif; do
    BASENAME=$(basename "$BACKBONE" .cif)

    # ProteinMPNN sequences → ProteinMPNN checkpoint
    python /workspace/score_sequences.py \
        --backbone "$BACKBONE" \
        --fasta /workspace/mpnn_outputs/proteinmpnn/${BASENAME}.fa \
        --output /workspace/scores/${BASENAME}_proteinmpnn_scores.csv \
        --checkpoint "$PROTEINMPNN_CKPT" \
        --model-type protein_mpnn \
        --design-chain B --batch-size 100

    # SolubleMPNN sequences → SolubleMPNN checkpoint
    python /workspace/score_sequences.py \
        --backbone "$BACKBONE" \
        --fasta /workspace/mpnn_outputs/solublempnn/${BASENAME}.fa \
        --output /workspace/scores/${BASENAME}_solublempnn_scores.csv \
        --checkpoint "$SOLUBLEMPNN_CKPT" \
        --model-type protein_mpnn \
        --design-chain B --batch-size 100

    # Enhanced MPNN sequences → Enhanced MPNN checkpoint
    python /workspace/score_sequences.py \
        --backbone "$BACKBONE" \
        --fasta /workspace/mpnn_outputs/enhanced/${BASENAME}.fa \
        --output /workspace/scores/${BASENAME}_enhanced_scores.csv \
        --checkpoint "$ENHANCED_CKPT" \
        --model-type ligand_mpnn \
        --design-chain B --batch-size 100
done
```

See `scripts/run_refine_and_score.sh` for a combined generation + scoring script that automates both phases with model-matched scoring.

#### Output

Per backbone per model: a CSV with columns `design_id, nll_score, sequence_recovery, sequence`, sorted by NLL ascending (best first).

---

### Step 3: Select Top 1,000 Sequences Per Backbone

After downloading the NLL score CSVs:

1. For each backbone, concatenate scores across all 3 MPNN methods (30,000 total sequences)
2. Sort by `nll_score` ascending (lower = better)
3. Select the top 1,000 sequences

```python
import pandas as pd
from pathlib import Path

# For each backbone, merge scores from all methods
for backbone_id in backbone_ids:
    dfs = []
    for method in ["proteinmpnn", "solublempnn", "enhanced"]:
        score_file = scores_dir / f"{backbone_id}_{method}_scores.csv"
        if score_file.exists():
            df = pd.read_csv(score_file)
            df["mpnn_method"] = method
            dfs.append(df)

    combined = pd.concat(dfs).sort_values("nll_score")
    selected = combined.head(1000)
    selected.to_csv(f"{backbone_id}_selected.csv", index=False)
```

**Key insight from Campaign 5**: MPNN NLL does not predict binding within a scaffold. The top 100 vs top 1,000 by NLL perform similarly in binding metrics. The NLL cutoff primarily eliminates poor-quality sequences, but among reasonable sequences the correlation with ipSAE is near zero. Select broadly (1,000) rather than narrowly (100).

---

### Step 4: Generate Boltz-2 Refolding YAMLs

Generate one YAML per selected sequence using `scripts/generate_boltz_yamls.py` or a custom script.

#### YAML Template

```yaml
sequences:
- protein:
    id: A
    sequence: <IL-13 target, 97 residues>
    msa: empty
- protein:
    id: B
    sequence: <designed binder>
    msa: empty
templates:
- cif: /root/4i77.cif
  chain_id: A
  template_id: C
```

- **Chain A** = IL-13 target (templated on 4i77, `label_asym_id: C`)
- **Chain B** = designed binder (NO template — independent prediction)
- `msa: empty` for both chains

#### Naming Convention

`{loop_prefix}_{backbone_num}_{mpnn_method}_{batch_id}.yaml`

For refinement batches with large numbers, the batch_id typically encodes the original MPNN batch and design indices: `b{batch}_d{design}`.

#### Output

For N backbones × 1,000 selected sequences = N,000 YAML files.
Also produces `mpnn_scores.csv` with design IDs, sequences, and MPNN scores.

---

### Step 5: Boltz-2 Independent Refolding

Refold all selected sequences using Boltz-2 with 3 diffusion samples each. See `REFOLDING.md` for the full procedure.

#### Instance Setup

```bash
vastai create instance <offer_id> \
  --template_hash adf40d9e3ce6d08240402e23f0e9c274 \
  --disk 60
```

Use 4–8× RTX 3090 GPUs depending on the number of designs.

#### Upload and Run

```bash
# Upload target CIF
scp -i ~/.ssh/id_vastai -P <port> targets/4i77.cif root@<host>:/root/

# Upload Boltz YAMLs (tar for speed)
tar czf boltz_inputs.tar.gz boltz_inputs/
scp -i ~/.ssh/id_vastai -P <port> boltz_inputs.tar.gz root@<host>:/root/
ssh -i ~/.ssh/id_vastai -p <port> root@<host> 'cd /root && tar xzf boltz_inputs.tar.gz'

# Launch Boltz-2
ssh -i ~/.ssh/id_vastai -p <port> root@<host> \
  'nohup boltz predict /root/boltz_inputs/ \
    --diffusion_samples 3 \
    --devices <N_GPUS> \
    --out_dir /root/boltz_outputs \
    > /root/boltz_run.log 2>&1 &'
```

#### Performance Estimate

| N backbones | Designs | Batches (4 GPUs) | Time (~23s/batch) | Cost (4×3090 @ ~$0.50/hr) |
|---|---|---|---|---|
| 1 | 1,000 | 250 | ~1.5 hours | ~$0.75 |
| 2 | 2,000 | 500 | ~3 hours | ~$1.50 |
| 5 | 5,000 | 1,250 | ~8 hours | ~$4.00 |

#### Monitoring

```bash
# Count completed predictions
ssh -i ~/.ssh/id_vastai -p <port> root@<host> \
  'ls /root/boltz_outputs/boltz_results_boltz_inputs/predictions/ | wc -l'

# Check if still running
ssh -i ~/.ssh/id_vastai -p <port> root@<host> \
  'ps aux | grep "boltz predict" | grep -v grep | wc -l'
```

---

### Step 6: Download Results

```bash
# Tar on remote
ssh -i ~/.ssh/id_vastai -p <port> root@<host> \
  'cd /root && tar czf boltz_outputs.tar.gz boltz_outputs/'

# Download
scp -i ~/.ssh/id_vastai -P <port> root@<host>:/root/boltz_outputs.tar.gz \
  <REFINEMENT_DIR>/boltz_outputs.tar.gz

# Extract locally
cd <REFINEMENT_DIR> && tar xzf boltz_outputs.tar.gz

# Verify count matches
ls boltz_outputs/boltz_results_boltz_inputs/predictions/ | wc -l

# Destroy instance
vastai destroy instance <instance_id>
```

If SCP drops on large files, use the split-download fallback from `REFOLDING.md`.

---

### Step 7: REFOLDING_ANALYSIS Filtering

Apply the same 4-criteria filtering from `REFOLDING_ANALYSIS.md` to remove designs that fail structural quality thresholds.

#### Extract Per-Sample Metrics

```bash
cd <CWD>
python scripts/extract_all_metrics.py \
  --predictions-dir <REFINEMENT_DIR>/boltz_outputs/boltz_results_boltz_inputs/predictions \
  --output <REFINEMENT_DIR>/all_confidence_metrics.csv \
  --scaffolds-dir <REFINEMENT_DIR>/backbones \
  --scaffold-prefix "<prefix>" \
  --bb-binder-chain <BB_BINDER> --bb-target-chain <BB_TARGET> \
  --ref-binder-chain B --ref-target-chain A \
  --design-id-parts <N> \
  --n-models 3
```

**Chain mapping note**: The `--bb-binder-chain` and `--bb-target-chain` flags depend on which CIF files are used as backbone references in `<REFINEMENT_DIR>/backbones/`:

- If using original BoltzGen CIFs: `--bb-binder-chain A --bb-target-chain B`
- If using refolded CIFs (Boltz-2 model_0): `--bb-binder-chain B --bb-target-chain A`

Refolded CIFs always output: `--ref-binder-chain B --ref-target-chain A`.

The `--design-id-parts` depends on the naming convention. For refinement designs like `loop60_88348_protmpnn_03_b31_d5`, use `--design-id-parts 4` to extract backbone_id as `loop60_88348_protmpnn_03`.

#### Filter Sequences

Apply the success criteria from `REFOLDING_ANALYSIS.md`:

```python
import pandas as pd

df = pd.read_csv("<REFINEMENT_DIR>/all_confidence_metrics.csv")

passing = df[
    (df["complex_rmsd_max"] < 4.0) &
    (df["iptm"] > 0.75) &
    (df["nc_distance_max"] < 6.0) &
    (df["internal_rmsd_max"] <= 1.5)
]

print(f"Passing: {len(passing)}/{len(df)} ({100*len(passing)/len(df):.1f}%)")
```

Only the passing designs proceed to ipSAE scoring.

---

### Step 8: ipSAE Scoring

Calculate ipSAE for all designs that pass the REFOLDING_ANALYSIS thresholds. This is the gold-standard binding confidence metric.

**Script**: `scripts/run_ipsae.py`

For refinement, modify the script to run on the passing designs (not top-N by ipTM):

```bash
cd <CWD>
python scripts/run_ipsae.py \
  --length-dir <REFINEMENT_DIR> \
  --top <N_PASSING>
```

Or run ipSAE directly on each passing design:

```python
# For each passing design:
python ~/Repos/IPSAE/ipsae.py \
  <predictions_dir>/<design_id>/pae_<design_id>_model_0.npz \
  <predictions_dir>/<design_id>/<design_id>_model_0.cif \
  10 10
```

ipSAE is run on all 3 diffusion samples per design, and the **median** across samples is reported.

#### ipSAE Thresholds

| ipSAE | Interpretation |
|---|---|
| > 0.7 | High confidence — strong binding signal |
| 0.4–0.7 | Moderate — worth investigating |
| < 0.1 | No binding signal |

---

### Step 9: Compile Final Metrics

Merge all metrics into a single `all_metrics.csv` using `scripts/compile_metrics.py`:

```bash
cd <CWD>
python scripts/compile_metrics.py --length-dir <REFINEMENT_DIR>
```

This script merges:
- Boltz-2 confidence metrics (`all_confidence_metrics.csv`)
- MPNN scores (`mpnn_scores.csv`)
- ipSAE results (`ipsae_results.csv`)
- Computed amino acid fractions and sequence properties

#### Final CSV Columns

The output `all_metrics.csv` contains these columns:

| Category | Columns |
|---|---|
| **Identity** | `design_id`, `backbone_id`, `mpnn_method`, `seq_idx` |
| **Boltz-2 confidence** | `n_models`, `confidence_score`, `ptm`, `iptm`, `protein_iptm`, `complex_plddt`, `complex_iplddt`, `complex_pde`, `complex_ipde`, `target_ptm`, `binder_ptm`, `binder_to_target_iptm` |
| **Structural metrics** | `nc_distance`, `complex_rmsd`, `internal_rmsd` |
| **Sequence** | `sequence`, `mpnn_score`, `seq_length` |
| **AA composition** | `ALA_fraction` through `TYR_fraction` (20 columns) |
| **Sequence flags** | `has_cysteine`, `glu_fraction`, `nc_closure_good`, `nc_closure_moderate` |
| **ipSAE** | `ipSAE`, `ipSAE_d0chn`, `ipSAE_d0dom`, `ipTM_af`, `ipTM_d0chn`, `pDockQ`, `pDockQ2`, `LIS` |

---

### Expected Pass Rates

From Campaign 5 experience:

| Stage | Typical yield |
|---|---|
| MPNN generation | 30,000 sequences per backbone (10k × 3 methods) |
| NLL selection | 1,000 per backbone (top 3.3%) |
| REFOLDING_ANALYSIS pass | ~0.1% of refolded designs pass all 4 criteria |
| ipSAE > 0.7 | Rare — roughly 1 in 1,000 refolded designs |

**Example from Campaign 5**: Backbone `loop60_88348` went from 0/30 sequences with ipSAE > 0.7 in the initial screen to 1/741 in refinement — only possible by sampling 10,000× more sequences.

---

### Quick Reference: End-to-End Commands

```bash
# Variables
CWD="/Users/lior/Projects/IL13/Campaign5_Cyclic_looped"
REFINE_DIR="$CWD/Refinement_<name>"
VENV="$CWD/../.venv/bin/python"

# Step 1-2: MPNN generation + model-matched scoring (on Vast.ai)
# See scripts/run_refine_and_score.sh template

# Step 3: Select top 1000 (local)
# Custom Python script or notebook

# Step 4: Generate Boltz YAMLs (local)
$VENV scripts/generate_boltz_yamls.py \
  --length-dir $REFINE_DIR \
  --loop-prefix <prefix> \
  --template-cif /root/4i77.cif

# Step 5-6: Boltz-2 refolding + download (Vast.ai)
# See REFOLDING.md

# Step 7: Extract metrics (local)
$VENV scripts/extract_all_metrics.py \
  --predictions-dir $REFINE_DIR/boltz_outputs/boltz_results_boltz_inputs/predictions \
  --output $REFINE_DIR/all_confidence_metrics.csv \
  --scaffolds-dir $REFINE_DIR/backbones \
  --scaffold-prefix "<prefix>" \
  --bb-binder-chain <X> --bb-target-chain <Y> \
  --ref-binder-chain B --ref-target-chain A \
  --design-id-parts <N> --n-models 3

# Step 8: ipSAE on passing designs (local)
$VENV scripts/run_ipsae.py \
  --length-dir $REFINE_DIR \
  --top <N_PASSING>

# Step 9: Compile final metrics (local)
$VENV scripts/compile_metrics.py \
  --length-dir $REFINE_DIR
```

---

### Key Lessons from Campaign 5 Refinement

1. **MPNN NLL does not predict binding within a scaffold**: Within-scaffold correlation between MPNN score and ipSAE is near zero. MPNN NLL is useful for filtering out poor sequences, but the top 100 vs top 1,000 by NLL perform similarly. Select broadly.

2. **Complex RMSD remains the bottleneck**: Even in refinement, 99%+ of designs fail complex_rmsd < 4 Å. The rare designs that pass are valuable.

3. **ipTM ≥ 0.75 reliably approximates ipSAE > 0.4**: Pearson r = 0.91 between independent ipTM and ipSAE. Use ipTM for the filtering step (Step 7) to avoid computing ipSAE on all designs.

4. **Use all 3 MPNN methods**: Different methods produce different sequence characteristics. In Campaign 5, SolubleMPNN and ProteinMPNN produced the majority of ipSAE > 0.7 hits. Enhanced MPNN contributed fewer hits but added diversity.

5. **Destroy instances promptly**: MPNN + scoring + refolding can span multiple Vast.ai instances over several hours. Destroy each instance immediately after downloading its outputs to minimize costs.

6. **Model-matched scoring**: Each sequence is scored by the model that generated it (ProteinMPNN→ProteinMPNN, SolubleMPNN→SolubleMPNN, Enhanced→Enhanced). This ensures NLL reflects each model's own assessment of sequence quality for the backbone.

---

### What Comes Next

Designs with ipSAE > 0.7 are candidates for:

1. **Experimental validation** — order synthetic genes, express, and test binding
2. **Further refinement** — repeat this process with the best backbone + best sequence as a new starting point
3. **Sequence optimization** — targeted mutations at interface positions using saturated mutagenesis or computational scanning
