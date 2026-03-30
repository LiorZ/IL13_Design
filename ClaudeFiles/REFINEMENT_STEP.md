## Refinement Step — Expanding Sequence Diversity for Passing Backbones

This document describes the refinement pipeline that follows `REFOLDING_ANALYSIS.md`. It covers two phases:

1. **Round 1 (Initial Refinement)**: Starts from passing backbones — scaffolds where at least one MPNN sequence survived all four structural filters. Expands sequence diversity by 10,000x per backbone.
2. **Round 2 (Iterative Refinement)**: Takes the top designs from Round 1 by ipSAE, uses their refolded CIFs as new backbone templates, and repeats the pipeline. This dramatically improves pass rates and binding confidence.

**Key finding**: Iterative refinement is extremely effective. In this campaign, Round 1 achieved 2.2% pass rate (best ipSAE 0.665), while Round 2 achieved **39.2% pass rate** (best ipSAE 0.800, 716 designs with ipSAE >= 0.7).

---

### Overview

```
                     ┌─────────────────────────────┐
                     │   ROUND 1: Initial Refine    │
                     └─────────────┬───────────────┘
                                   │
passing backbones (from REFOLDING_ANALYSIS)
    │
    ▼
[Step 1] MPNN sequence generation (10,000 seqs × 3 methods × N backbones)
    │
    ▼
[Step 2] NLL scoring (optional — balanced random selection works equally well)
    │
    ▼
[Step 3] Select top 1,000 sequences per backbone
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
    │
    ▼
                     ┌─────────────────────────────┐
                     │  ROUND 2: Iterative Refine   │
                     └─────────────┬───────────────┘
                                   │
[Step 10] Select top 10 backbone templates from Round 1 by ipSAE
          (diversified across original backbones)
    │
    ▼
[Steps 1–9 repeated with refolded CIFs as backbones]
    │
    ▼
Final ranked candidates
```

---

## Round 1: Initial Refinement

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
| `--omit` | `'["CYS"]'` | Prevent cysteine at any designed position (only the fixed leading Cys is allowed) |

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
scp -i ~/.ssh/id_vastai -P <port> targets/IL13_AF3.cif root@<host>:/workspace/backbones/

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

    # ProteinMPNN sequences -> ProteinMPNN checkpoint
    python /workspace/score_sequences.py \
        --backbone "$BACKBONE" \
        --fasta /workspace/mpnn_outputs/proteinmpnn/${BASENAME}.fa \
        --output /workspace/scores/${BASENAME}_proteinmpnn_scores.csv \
        --checkpoint "$PROTEINMPNN_CKPT" \
        --model-type protein_mpnn \
        --design-chain B --batch-size 100

    # SolubleMPNN sequences -> SolubleMPNN checkpoint
    python /workspace/score_sequences.py \
        --backbone "$BACKBONE" \
        --fasta /workspace/mpnn_outputs/solublempnn/${BASENAME}.fa \
        --output /workspace/scores/${BASENAME}_solublempnn_scores.csv \
        --checkpoint "$SOLUBLEMPNN_CKPT" \
        --model-type protein_mpnn \
        --design-chain B --batch-size 100

    # Enhanced MPNN sequences -> Enhanced MPNN checkpoint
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

**Note**: NLL scoring is optional. Balanced random selection (equal numbers from each MPNN method) works equally well for downstream binding metrics. See "Key Lessons" section.

---

### Step 3: Select Top 1,000 Sequences Per Backbone

After MPNN generation (and optionally NLL scoring):

**Option A — NLL-based selection** (if NLL scoring was performed):
1. For each backbone, concatenate scores across all 3 MPNN methods (30,000 total sequences)
2. Sort by `nll_score` ascending (lower = better)
3. Select the top 1,000 sequences

**Option B — Balanced random selection** (recommended, simpler):
1. For each backbone, randomly sample ~334 sequences from each of the 3 MPNN methods
2. Total: ~1,000 per backbone, balanced across methods

```python
import pandas as pd
from pathlib import Path

# Option B: Balanced random selection
for backbone_id in backbone_ids:
    dfs = []
    for method in ["protmpnn", "solmpnn", "enhmpnn"]:
        fasta_file = mpnn_outputs_dir / method / f"{backbone_id}.fa"
        # Parse FASTA, sample 334 sequences
        seqs = parse_fasta(fasta_file)
        sampled = seqs.sample(n=min(334, len(seqs)), random_state=42)
        sampled["mpnn_method"] = method
        dfs.append(sampled)

    selected = pd.concat(dfs)  # ~1000 per backbone
    selected.to_csv(f"{backbone_id}_selected.csv", index=False)
```

**Key insight**: MPNN NLL does not predict binding within a scaffold. The top 100 vs top 1,000 by NLL perform similarly in binding metrics. The NLL cutoff primarily eliminates poor-quality sequences, but among reasonable sequences the correlation with ipSAE is near zero. Select broadly (1,000) rather than narrowly (100). Balanced random selection across methods ensures diversity.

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
- cif: /root/IL13_AF3.cif
  chain_id: A
  template_id: A
```

- **Chain A** = IL-13 target (templated on IL13_AF3.cif)
- **Chain B** = designed binder (NO template — independent prediction)
- `msa: empty` for both chains

#### Naming Convention

`{loop_prefix}_{backbone_num}_{mpnn_method}_{batch_id}.yaml`

For refinement batches with large numbers, the batch_id typically encodes the original MPNN batch and design indices: `b{batch}_d{design}`.

#### Output

For N backbones x 1,000 selected sequences = N,000 YAML files.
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

Use 4-8x RTX 3090/4090 GPUs depending on the number of designs.

#### Upload and Run

```bash
# Upload target CIF
scp -i ~/.ssh/id_vastai -P <port> targets/IL13_AF3.cif root@<host>:/root/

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

For large jobs (>5,000 designs), split across 2 instances (e.g., 5,000 each) and run in parallel.

#### Performance Estimate

| N backbones | Designs | Batches (4 GPUs) | Time (~20-28s/batch) | Cost (4x4090 @ ~$0.80/hr) |
|---|---|---|---|---|
| 1 | 1,000 | 250 | ~1.5 hours | ~$1.20 |
| 5 | 5,000 | 1,250 | ~7-10 hours | ~$6-8 |
| 10 | 10,000 | 2,500 | ~14-20 hours (use 2 instances) | ~$12-16 |

#### Monitoring

```bash
# Count completed predictions
ssh -i ~/.ssh/id_vastai -p <port> root@<host> \
  'ls /root/boltz_outputs/boltz_results_boltz_inputs/predictions/ | wc -l'

# Check progress bar
ssh -i ~/.ssh/id_vastai -p <port> root@<host> \
  'grep -oP "\d+/\d+" /root/boltz_run.log | tail -1'

# Check if still running
ssh -i ~/.ssh/id_vastai -p <port> root@<host> \
  'pgrep -f "boltz predict" | wc -l'
```

---

### Step 6: Download Results

```bash
# Tar on remote
ssh -i ~/.ssh/id_vastai -p <port> root@<host> \
  'cd /root && tar czf boltz_outputs.tar.gz boltz_outputs/'

# For large files (>2 GB), split into chunks
ssh -i ~/.ssh/id_vastai -p <port> root@<host> \
  'cd /root && split -b 500M boltz_outputs.tar.gz boltz_outputs.tar.gz.part_'

# Download chunks in parallel
for part in aa ab ac ad ae af; do
  scp -i ~/.ssh/id_vastai -P <port> root@<host>:/root/boltz_outputs.tar.gz.part_${part} \
    <REFINEMENT_DIR>/parts/ &
done
wait

# Reassemble and extract
cat <REFINEMENT_DIR>/parts/boltz_outputs.tar.gz.part_* > <REFINEMENT_DIR>/boltz_outputs.tar.gz
tar xzf <REFINEMENT_DIR>/boltz_outputs.tar.gz -C <REFINEMENT_DIR>/

# Verify count matches
ls <REFINEMENT_DIR>/boltz_outputs/boltz_results_boltz_inputs/predictions/ | wc -l

# Destroy instance
vastai destroy instance <instance_id>
```

If using 2 instances, download from both and merge predictions into a single directory:
```bash
mkdir -p <REFINEMENT_DIR>/boltz_predictions_merged/predictions/
# Move predictions from both batches into the merged directory
```

---

### Step 7: REFOLDING_ANALYSIS Filtering

Apply the same 4-criteria filtering from `REFOLDING_ANALYSIS.md` to remove designs that fail structural quality thresholds.

#### Extract Per-Sample Metrics

```bash
cd <CWD>
python scripts/extract_all_metrics.py \
  --predictions-dir <REFINEMENT_DIR>/boltz_predictions_merged/predictions \
  --output <REFINEMENT_DIR>/all_confidence_metrics.csv \
  --scaffolds-dir <REFINEMENT_DIR>/backbones \
  --bb-binder-chain <BB_BINDER> --bb-target-chain <BB_TARGET> \
  --ref-binder-chain B --ref-target-chain A \
  --design-id-parts <N> \
  --n-models 3
```

**Chain mapping note**: The `--bb-binder-chain` and `--bb-target-chain` flags depend on which CIF files are used as backbone references in `<REFINEMENT_DIR>/backbones/`:

- If using original BoltzGen CIFs: `--bb-binder-chain A --bb-target-chain B`
- If using refolded CIFs (Boltz-2 model_0): `--bb-binder-chain B --bb-target-chain A`

Refolded CIFs always output: `--ref-binder-chain B --ref-target-chain A`.

The `--design-id-parts` depends on the naming convention:
- Round 1 designs like `loop62_b2_07531_protmpnn_0003`: use `--design-id-parts 3` (backbone = `loop62_b2_07531`)
- Round 2 designs like `loop62_b2_07531_solmpnn_0380_protmpnn_0003`: use `--design-id-parts 5` (backbone = `loop62_b2_07531_solmpnn_0380`)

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

passing.to_csv("<REFINEMENT_DIR>/passing_designs.csv", index=False)
print(f"Passing: {len(passing)}/{len(df)} ({100*len(passing)/len(df):.1f}%)")
```

Only the passing designs proceed to ipSAE scoring.

---

### Step 8: ipSAE Scoring

Calculate ipSAE for all designs that pass the REFOLDING_ANALYSIS thresholds. This is the gold-standard binding confidence metric.

**Script**: `scripts/run_ipsae.py`

**Important**: The `run_ipsae.py` script reads from `all_confidence_metrics.csv` and sorts by ipTM to select top-N designs. To run on only passing designs:

1. Back up the original CSV: `cp all_confidence_metrics.csv all_confidence_metrics_full.csv`
2. Replace it with passing designs: `cp passing_designs.csv all_confidence_metrics.csv`
3. Run ipSAE with `--top <N_PASSING>`
4. Restore original: `cp all_confidence_metrics_full.csv all_confidence_metrics.csv`

The script also requires predictions to be accessible at `<REFINEMENT_DIR>/boltz_outputs/boltz_results_boltz_inputs/predictions/`. If predictions are in a different location (e.g., `boltz_predictions_merged/predictions/`), create a symlink:
```bash
mkdir -p <REFINEMENT_DIR>/boltz_outputs/boltz_results_boltz_inputs/
ln -sf <REFINEMENT_DIR>/boltz_predictions_merged/predictions \
       <REFINEMENT_DIR>/boltz_outputs/boltz_results_boltz_inputs/predictions
```

```bash
cd <CWD>
python -u scripts/run_ipsae.py \
  --length-dir <REFINEMENT_DIR> \
  --top <N_PASSING>
```

Note: Use `python -u` for unbuffered output so progress is visible in log files.

#### ipSAE Thresholds

| ipSAE | Interpretation |
|---|---|
| > 0.7 | High confidence — strong binding signal |
| 0.4-0.7 | Moderate — worth investigating |
| < 0.1 | No binding signal |

---

### Step 9: Compile Final Metrics

Merge all metrics into a single `all_metrics_merged.csv`:

```python
import pandas as pd

metrics = pd.read_csv("<REFINEMENT_DIR>/all_confidence_metrics.csv")
ipsae = pd.read_csv("<REFINEMENT_DIR>/ipsae_results.csv")
mpnn = pd.read_csv("<REFINEMENT_DIR>/mpnn_scores.csv")

# Merge ipSAE scores
ipsae_cols = ['design_id', 'ipSAE', 'ipSAE_d0chn', 'ipSAE_d0dom',
              'ipTM_af', 'ipTM_d0chn', 'pDockQ', 'pDockQ2', 'LIS']
merged = metrics.merge(ipsae[ipsae_cols], on='design_id', how='left')

# Merge MPNN scores and sequences
mpnn_cols = ['design_id', 'sequence', 'mpnn_score']
merged = merged.merge(mpnn[mpnn_cols], on='design_id', how='left')

merged.to_csv("<REFINEMENT_DIR>/all_metrics_merged.csv", index=False)
```

---

## Round 2: Iterative Refinement

### Rationale

Round 2 uses the **best refolded structures from Round 1** as new backbone templates. This is highly effective because:

1. **Refolded CIFs are higher quality** than original BoltzGen backbones — they represent Boltz-2's best prediction of the bound complex
2. **MPNN designs based on refolded structures** are more likely to refold back to the same geometry
3. **Empirical results**: Round 1 pass rate 2.2% -> Round 2 pass rate **39.2%** (18x improvement)

### Step 10: Select Backbone Templates for Round 2

Select the top designs from Round 1 by ipSAE score to use as backbone templates. The selection should be **diversified across original backbone scaffolds** to maintain structural diversity.

#### Selection Algorithm

```python
import pandas as pd

# Load Round 1 ipSAE results
ipsae_r1 = pd.read_csv("refinement/ipsae_results.csv")

# Extract the original backbone from the design ID
# e.g., "loop62_b2_07531_solmpnn_0380" -> original backbone "loop62_b2_07531"
# The original backbone is the first 3 parts of the design_id
ipsae_r1['original_backbone'] = ipsae_r1['backbone_id'].apply(
    lambda x: '_'.join(x.split('_')[:3])
)

# --- Diversified top-10 selection ---
# Goal: maximize backbone diversity while keeping only strong designs (ipSAE >= 0.5)
# 1. Filter to ipSAE >= 0.5 (moderate-to-strong signal)
# 2. Group by original backbone
# 3. Take the top design from each backbone group
# 4. Fill remaining slots with next-best designs globally

MIN_IPSAE = 0.5
N_TOTAL = 10

strong = ipsae_r1[ipsae_r1['ipSAE'] >= MIN_IPSAE].sort_values('ipSAE', ascending=False)

# Step 1: One representative per original backbone (best ipSAE from each)
selected = []
seen_backbones = set()
for _, row in strong.iterrows():
    orig_bb = row['original_backbone']
    if orig_bb not in seen_backbones:
        selected.append(row)
        seen_backbones.add(orig_bb)
    if len(selected) >= N_TOTAL:
        break

# Step 2: If fewer than N_TOTAL backbones have ipSAE >= 0.6,
# fill remaining slots with next-best designs from any backbone
if len(selected) < N_TOTAL:
    selected_ids = {r['design_id'] for r in selected}
    for _, row in strong.iterrows():
        if row['design_id'] not in selected_ids:
            selected.append(row)
            selected_ids.add(row['design_id'])
        if len(selected) >= N_TOTAL:
            break

top10 = pd.DataFrame(selected)
print(f"Selected {len(top10)} designs from {top10['original_backbone'].nunique()} unique backbones")
print(top10[['design_id', 'original_backbone', 'ipSAE']].to_string())
```

**Why diversify?** If you pick the global top 10, they may all come from the same backbone scaffold. Including representatives from multiple original backbones preserves structural diversity, which increases the chance that at least one scaffold will succeed experimentally.

**Fallback**: If fewer than 10 designs have ipSAE >= 0.5, take the global top 10 regardless.

#### Extract Backbone CIFs

For each selected design, extract its best refolded CIF (model_0) from Round 1's Boltz-2 predictions:

```bash
ROUND2_DIR="refinement_round2"
mkdir -p $ROUND2_DIR/backbones

# For each selected design_id:
for DESIGN_ID in <list of selected design_ids>; do
    cp refinement/boltz_predictions_merged/predictions/${DESIGN_ID}/${DESIGN_ID}_model_0.cif \
       $ROUND2_DIR/backbones/${DESIGN_ID}.cif
done
```

Verify chain mapping (refolded CIFs from Boltz-2):
- Chain A = target (101 residues for IL-13)
- Chain B = binder (62 residues)

```python
from gemmi import cif
import gemmi

for cif_path in Path("refinement_round2/backbones").glob("*.cif"):
    st = gemmi.read_structure(str(cif_path))
    model = st[0]
    for chain in model:
        residues = [r for r in chain if r.name != "UNK"]
        print(f"  {cif_path.stem}: chain {chain.name} = {len(residues)} residues")
```

---

### Round 2 MPNN: Adjusted Chain Mapping

Since Round 2 backbones are refolded CIFs (chain A = target, chain B = binder), the MPNN fixed residues must be adjusted:

```bash
# For Round 2 backbones (chain A = target with N_TARGET residues, chain B = binder)
# Fix B1 (binder leading Cys) + all of chain A (entire target)
N_TARGET=101  # IL-13 has 101 residues in this project
FIXED_RES="B1"
for i in $(seq 1 $N_TARGET); do
    FIXED_RES="$FIXED_RES,A$i"
done
```

The rest of the MPNN generation is identical to Round 1: 10,000 sequences x 3 methods x N backbones.

### Round 2 Sequence Selection

Same as Round 1 Step 3: select 1,000 per backbone (balanced ~334 per MPNN method).

### Round 2 YAML Generation

Same as Round 1 Step 4. Design IDs become longer to preserve lineage:
- Round 1: `{backbone_id}_{method}_{idx:04d}` e.g., `loop62_b2_07531_solmpnn_0380`
- Round 2: `{round1_design_id}_{method}_{idx:04d}` e.g., `loop62_b2_07531_solmpnn_0380_protmpnn_0359`

### Round 2 Metrics Extraction

Use `--design-id-parts 5` to correctly extract the Round 2 backbone ID (which is the Round 1 design ID):

```bash
python scripts/extract_all_metrics.py \
  --predictions-dir refinement_round2/boltz_predictions_merged/predictions \
  --output refinement_round2/all_confidence_metrics.csv \
  --scaffolds-dir refinement_round2/backbones \
  --bb-binder-chain B --bb-target-chain A \
  --ref-binder-chain B --ref-target-chain A \
  --n-models 3 --design-id-parts 5
```

### Round 2 Filtering and ipSAE

Identical to Round 1 Steps 7-9. Same 4-criteria filter, same ipSAE scoring.

---

## Expected Pass Rates

| Stage | Round 1 (Initial) | Round 2 (Iterative) |
|---|---|---|
| MPNN generation | 30,000 per backbone | 30,000 per backbone |
| Selection | 1,000 per backbone | 1,000 per backbone |
| 4-criteria filter pass rate | **~2%** | **~39%** |
| ipSAE >= 0.7 | Rare (0 in this campaign) | **~7% of tested** (716/10,000) |
| ipSAE >= 0.6 | ~0.07% (6/9,000) | **~23%** (2,314/10,000) |

The dramatic improvement in Round 2 is the key finding: **iterative refinement using refolded CIFs as backbone templates is the single most effective step in the pipeline**.

---

## Quick Reference: End-to-End Commands

### Round 1

```bash
# Variables
CWD="/Users/lior/Projects/exp3_interface_expand_l61"
REFINE_DIR="$CWD/refinement"

# Step 1: MPNN generation (on Vast.ai Foundry instance)
# See scripts/run_refine_mpnn.sh or scripts/run_refine_and_score.sh

# Step 3: Select top 1000 per backbone (local)
# Balanced random selection across 3 methods

# Step 4: Generate Boltz YAMLs (local)
python scripts/generate_boltz_yamls.py \
  --length-dir $REFINE_DIR \
  --loop-prefix <prefix> \
  --template-cif /root/IL13_AF3.cif

# Step 5-6: Boltz-2 refolding + download (Vast.ai)
# See REFOLDING.md

# Step 7: Extract metrics (local)
python scripts/extract_all_metrics.py \
  --predictions-dir $REFINE_DIR/boltz_predictions_merged/predictions \
  --output $REFINE_DIR/all_confidence_metrics.csv \
  --scaffolds-dir $REFINE_DIR/backbones \
  --bb-binder-chain <X> --bb-target-chain <Y> \
  --ref-binder-chain B --ref-target-chain A \
  --design-id-parts <N> --n-models 3

# Step 8: ipSAE on passing designs (local)
cp $REFINE_DIR/all_confidence_metrics.csv $REFINE_DIR/all_confidence_metrics_full.csv
cp $REFINE_DIR/passing_designs.csv $REFINE_DIR/all_confidence_metrics.csv
python -u scripts/run_ipsae.py --length-dir $REFINE_DIR --top <N_PASSING>
cp $REFINE_DIR/all_confidence_metrics_full.csv $REFINE_DIR/all_confidence_metrics.csv
```

### Round 2

```bash
REFINE2_DIR="$CWD/refinement_round2"

# Step 10: Select top 10 by ipSAE (diversified across backbones)
# Python script — see Step 10 above

# Extract backbone CIFs from Round 1 predictions
mkdir -p $REFINE2_DIR/backbones
for DESIGN_ID in <selected_ids>; do
  cp $REFINE_DIR/boltz_predictions_merged/predictions/${DESIGN_ID}/${DESIGN_ID}_model_0.cif \
     $REFINE2_DIR/backbones/
done

# Steps 1-9: Identical to Round 1, but with:
#   - backbones from $REFINE2_DIR/backbones/
#   - --bb-binder-chain B --bb-target-chain A (refolded CIFs)
#   - --design-id-parts 5 (longer design IDs)
#   - Fixed residues: B1 + A1-A<N_TARGET>

# MPNN generation (on Vast.ai Foundry instance)
# See scripts/run_refine_round2.sh

# Generate Boltz YAMLs (local)
python scripts/generate_boltz_yamls.py \
  --length-dir $REFINE2_DIR \
  --loop-prefix <prefix> \
  --template-cif /root/IL13_AF3.cif

# Boltz-2 refolding (Vast.ai, split across 2 instances for 10k designs)
# See REFOLDING.md

# Extract metrics (local)
python scripts/extract_all_metrics.py \
  --predictions-dir $REFINE2_DIR/boltz_predictions_merged/predictions \
  --output $REFINE2_DIR/all_confidence_metrics.csv \
  --scaffolds-dir $REFINE2_DIR/backbones \
  --bb-binder-chain B --bb-target-chain A \
  --ref-binder-chain B --ref-target-chain A \
  --n-models 3 --design-id-parts 5

# ipSAE on passing designs (local)
cp $REFINE2_DIR/all_confidence_metrics.csv $REFINE2_DIR/all_confidence_metrics_full.csv
cp $REFINE2_DIR/passing_designs.csv $REFINE2_DIR/all_confidence_metrics.csv
ln -sf $REFINE2_DIR/boltz_predictions_merged/predictions \
       $REFINE2_DIR/boltz_outputs/boltz_results_boltz_inputs/predictions
python -u scripts/run_ipsae.py --length-dir $REFINE2_DIR --top <N_PASSING>
cp $REFINE2_DIR/all_confidence_metrics_full.csv $REFINE2_DIR/all_confidence_metrics.csv
```

---

## Key Lessons

1. **Iterative refinement is the most impactful step**: Round 2 improved pass rate from 2.2% to 39.2% and best ipSAE from 0.665 to 0.800. Always run at least 2 rounds of refinement.

2. **MPNN NLL does not predict binding within a scaffold**: Within-scaffold correlation between MPNN score and ipSAE is near zero. Balanced random selection across methods works as well as NLL-ranked selection. Select broadly (1,000) rather than narrowly (100).

3. **Complex RMSD is the bottleneck in Round 1, not in Round 2**: In Round 1, only ~14% pass complex_rmsd < 4 A. In Round 2 (with refolded backbones), ~47% pass. The refolded backbone provides a much better starting geometry.

4. **ipTM >= 0.75 reliably approximates ipSAE > 0.4**: Pearson r = 0.91 between independent ipTM and ipSAE. Use ipTM for the filtering step (Step 7) to avoid computing ipSAE on all designs.

5. **Diversify backbone selection for Round 2**: If all Round 1 top designs come from the same original scaffold, include representatives from other scaffolds with ipSAE >= 0.5 to maintain structural diversity.

6. **Use all 3 MPNN methods**: Different methods produce different sequence characteristics. In this campaign, SolubleMPNN dominated (48.7% of strong binders), followed by Enhanced MPNN (26.4%) and ProteinMPNN (24.9%). All three contribute unique hits.

7. **Destroy instances promptly**: MPNN + scoring + refolding can span multiple Vast.ai instances over several hours. Destroy each instance immediately after downloading its outputs to minimize costs.

8. **Use split-download for large results**: Boltz-2 outputs for 5,000 designs produce ~3 GB tar files. Split into 500 MB chunks and download in parallel for reliability.

---

## What Comes Next

Designs with ipSAE > 0.7 are candidates for:

1. **Experimental validation** — order synthetic genes, express, and test binding (SPR/BLI)
2. **Further iterative refinement** — repeat Round 2 with the new top designs for even higher ipSAE
3. **Sequence optimization** — targeted mutations at interface positions using saturated mutagenesis or computational scanning
4. **Sequence liability screening** — check for deamidation motifs (NG, NS), polybasic clusters, aggregation propensity
