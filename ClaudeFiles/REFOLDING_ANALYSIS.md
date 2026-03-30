## Refolding Analysis & Backbone Selection

This document describes how to analyze Boltz-2 refolding predictions to identify **backbones** suitable for refinement runs — where many MPNN variants are generated for each selected backbone.

This step follows `REFOLDING.md`. At this point you have Boltz-2 predictions (N diffusion samples per design) and source backbone CIF files.

---

### Definitions

| Term | Description | Example |
|------|-------------|---------|
| **Backbone** | A designed scaffold from the generative model (BoltzGen). Identified by `backbone_id`. | `loop55_01905` |
| **Sequence** | An MPNN-designed sequence for a specific backbone. Identified by `design_id`. Each backbone has multiple sequences (typically 10 per MPNN method, 30 total across proteinmpnn/solublempnn/enhancedmpnn). | `loop55_01905_solmpnn_07` |
| **Sample** | One Boltz-2 diffusion sample for a sequence. Each sequence is refolded N times (typically N=3). | `loop55_01905_solmpnn_07_model_0` |

Hierarchy: **Backbone** → many **Sequences** → each with N **Samples**

---

### Sequence Success Criteria

A sequence is **successful** if ALL of the following hold:

| # | Metric | Aggregation | Threshold | Rationale |
|---|--------|-------------|-----------|-----------|
| 1 | Complex RMSD | **max** across samples | < 4 Å | Binding pose must be maintained in every sample — not just the best one |
| 2 | ipTM | **median** across samples | > 0.75 | Interface confidence should be consistently high. Median tolerates one bad sample |
| 3 | N-C terminal distance | **max** across samples | < 6 Å | Cyclic closure must hold in every sample |
| 4 | Internal RMSD | **max** across samples | ≤ 1.5 Å | Binder fold must be conserved in every sample |

**Why max for structural metrics**: A sequence that maintains binding pose in 2/3 samples but collapses in the third is unreliable. Using max ensures structural quality across all samples.

**Why median for ipTM**: ipTM is a global confidence score that can fluctuate between samples. Median gives a robust central estimate.

---

### Backbone Success Criteria

A backbone is **successful** if:

```
(number of successful sequences) / (total sequences) >= success_threshold
```

The default `success_threshold` is **25%** (i.e., at least 1 in 4 MPNN sequences must pass). This threshold is adjustable per project — stricter campaigns may use 50%, exploratory campaigns may use 10%.

---

### How Each Metric Is Computed

#### 1. Complex RMSD (binding pose fidelity)

**Script**: `scripts/extract_all_metrics.py` → `compute_complex_rmsd()`

**What it measures**: "Given the target is fixed in place, how far did the binder move from its designed position?"

**Calculation**:
1. Extract CA coordinates of the **target chain** from both backbone CIF and refolded CIF
2. Kabsch superimpose: align backbone target CAs onto refolded target CAs (SVD-based optimal rotation)
3. Apply the same rotation/translation to the **binder chain** CAs from the backbone CIF
4. Compute RMSD between the transformed backbone binder CAs and the refolded binder CAs

**Inputs**:
- Source backbone CIF from `<SCAFFOLDS_DIR>/` (BoltzGen output: chain A = binder, chain B = target)
- Refolded CIF from `<PREDICTIONS_DIR>/<design_id>/` (Boltz-2 output: chain A = target, chain B = binder)

**Chain mapping** (Campaign 5):
- Backbone: `--bb-binder-chain A --bb-target-chain B`
- Refolded: `--ref-binder-chain B --ref-target-chain A`

Always verify chain mapping by checking CA counts per chain — the chain with ~97 CAs is IL-13 (target), the other is the binder.

#### 2. ipTM (interface predicted TM-score)

**Script**: `scripts/extract_all_metrics.py` → parsed from `confidence_<design_id>_model_N.json`

**What it measures**: Boltz-2's confidence that the predicted interface is correct. This is the **independent** ipTM (predicted from sequence alone, not conditioned on the designed backbone).

**Calculation**: Read directly from the `"iptm"` field in the Boltz-2 confidence JSON. No additional computation needed.

**Note on correlation with ipSAE**: Independent ipTM and ipSAE are strongly correlated (Pearson r = 0.91 across 3,000 designs in Campaign 5). ipTM ≥ 0.75 captures ~90% of designs with ipSAE > 0.4, making it a reliable proxy for this filtering step without needing to run ipSAE.

#### 3. N-C Terminal Distance (cyclic closure)

**Script**: `scripts/extract_all_metrics.py` → `parse_nc_distance()`

**What it measures**: Distance between the first and last CA atoms of the binder chain. For cyclic designs, this must be small enough for cyclization chemistry.

**Calculation**:
1. Extract all atoms from the binder chain in the refolded CIF
2. Find the CA atom of the first residue and the CA atom of the last residue
3. Compute Euclidean distance: `sqrt((x1-x2)² + (y1-y2)² + (z1-z2)²)`

#### 4. Internal RMSD (fold conservation)

**Script**: `scripts/extract_all_metrics.py` → `compute_internal_rmsd()`

**What it measures**: "Does the binder fold into the same 3D shape as designed, regardless of where it sits relative to the target?"

**Calculation**:
1. Extract CA coordinates of the **binder chain** from both backbone CIF and refolded CIF
2. Kabsch superimpose: align backbone binder CAs onto refolded binder CAs
3. Extract all backbone atoms (N, CA, C, O — 4 per residue) from both CIFs
4. Apply the same rotation/translation to backbone atoms from the backbone CIF
5. Compute RMSD over all backbone atoms

**Why backbone atoms, not just CA**: Using N, CA, C, O (4 atoms/residue) provides higher sensitivity to local backbone distortions than CA alone.

---

### Prerequisites

- Boltz-2 refolding outputs at `<PREDICTIONS_DIR>/` — one subdirectory per design, each containing:
  - `confidence_<design_id>_model_{0..N-1}.json`
  - `<design_id>_model_{0..N-1}.cif`
- Source backbone CIF files at `<SCAFFOLDS_DIR>/`
- Python with `pandas`, `numpy`, `Bio.SVDSuperimposer`

---

### Step 1: Extract Per-Sample Metrics

Extract the 4 metrics for every sample of every sequence. The output must include **per-sample values** (not just median), so that max and median aggregations can be applied separately per metric.

**Script**: `scripts/extract_all_metrics.py`

This script currently outputs **median** across samples. For this analysis, we need the script to also output max-across-samples values. The `scripts/compare_lengths.py` script demonstrates per-sample extraction with max aggregation — its `process_design()` function computes per-model metrics and returns the max.

**Run**:
```bash
cd <CWD>
python scripts/extract_all_metrics.py \
  --predictions-dir <PREDICTIONS_DIR> \
  --output all_confidence_metrics.csv \
  --scaffolds-dir <SCAFFOLDS_DIR> \
  --scaffold-prefix "<prefix>" \
  --bb-binder-chain A --bb-target-chain B \
  --ref-binder-chain B --ref-target-chain A \
  --design-id-parts 2 \
  --n-models 3
```

For per-sample max/median aggregation, use `scripts/compare_lengths.py` or extend `extract_all_metrics.py` to output both aggregations.

**CLI arguments**:

| Argument | Required | Default | Description |
|----------|----------|---------|-------------|
| `--predictions-dir` | Yes | — | Directory containing per-design prediction subdirectories |
| `--output` | Yes | — | Output CSV path |
| `--scaffolds-dir` | No | — | Directory with source backbone CIF files (enables RMSD) |
| `--scaffold-prefix` | No | `""` | Filename prefix for scaffold CIFs (e.g. `design_def_loop_defined_55aa_`) |
| `--bb-binder-chain` | No | `A` | Binder chain ID in backbone CIF |
| `--bb-target-chain` | No | `B` | Target chain ID in backbone CIF |
| `--ref-binder-chain` | No | `B` | Binder chain ID in refolded CIF |
| `--ref-target-chain` | No | `A` | Target chain ID in refolded CIF |
| `--n-models` | No | `3` | Number of diffusion samples per design |
| `--design-id-parts` | No | `2` | Underscore-separated parts in backbone_id (e.g. 2 for `loop55_00562`) |

**Scaffold file matching**: With `--scaffold-prefix`, backbone_id `loop55_00562` → file `<prefix>00562.cif`. Without a prefix, matches by trailing number in any CIF in the scaffolds directory.

**Chain mapping note**: BoltzGen backbone CIFs and Boltz-2 refolded CIFs typically have **swapped chain assignments**. Always verify by counting CA atoms per chain:
```bash
# Backbone CIF
grep "^ATOM" <backbone.cif> | awk '$4=="CA"' | awk '{print $7}' | sort | uniq -c
# Refolded CIF
grep "^ATOM" <refolded.cif> | awk '$4=="CA"' | awk '{print $10}' | sort | uniq -c
```

---

### Step 2: Filter Sequences

Apply the success criteria to each sequence. A sequence passes iff ALL four thresholds are met simultaneously.

Using the metrics CSV from Step 1 (which contains `complex_rmsd_max`, `internal_rmsd_max`, `nc_distance_max` as max-across-samples, and `iptm` as median-across-samples):

```python
passing = df[
    (df["complex_rmsd_max"] < 4.0) &
    (df["iptm"] > 0.75) &
    (df["nc_distance_max"] < 6.0) &
    (df["internal_rmsd_max"] <= 1.5)
]
```

**Expected pass rates** (from Campaign 5 Length_55 data):
- Complex RMSD < 4: ~0.8% of designs
- ipTM > 0.75: ~1.2% of designs
- N-C distance < 6: ~37% of designs
- Internal RMSD ≤ 1.5: ~63% of designs
- **All combined**: ~0.1% of designs

Complex RMSD is the dominant filter — most designs fail to maintain their designed binding pose under independent refolding.

---

### Step 3: Identify Passing Backbones

Group passing sequences by `backbone_id` and compute the pass rate:

```python
total_per_backbone = df.groupby("backbone_id").size()
passing_per_backbone = passing.groupby("backbone_id").size()
pass_rate = passing_per_backbone / total_per_backbone

successful_backbones = pass_rate[pass_rate >= success_threshold].index
```

Where `success_threshold` defaults to 0.25 (25%).

For each passing backbone, record:
- Total sequences and number passing
- Pass rate (%)
- Breakdown by MPNN method (proteinmpnn / solublempnn / enhancedmpnn)
- Best sequence metrics (lowest complex_rmsd, highest ipTM)

---

### Step 4: Collect Passing Backbones into Output Directory

Create a `passing_N/` directory (where N = success_threshold as percentage, e.g., `passing_25/`) and populate it with:

1. **Backbone CIF** — the original BoltzGen-designed scaffold from `<SCAFFOLDS_DIR>/`
2. **Best-sample CIF per passing sequence** — for each passing sequence, copy the best diffusion sample (lowest complex_rmsd) from `<PREDICTIONS_DIR>/<design_id>/`

**Directory structure**:
```
passing_25/
├── backbone_loop55_01905.cif                      # original scaffold
├── loop55_01905_solmpnn_07_model_1.cif            # best sample of passing seq 1
├── loop55_01905_protmpnn_02_model_0.cif           # best sample of passing seq 2
├── backbone_loop55_35543.cif                      # original scaffold
├── loop55_35543_protmpnn_07_model_2.cif           # best sample of passing seq 1
├── ...
└── filter_results.csv                              # summary of all backbones + pass rates
```

**Selecting the best sample**: For each passing sequence, the "best" diffusion sample is the one with the **lowest complex_rmsd**. This sample most faithfully reproduces the designed binding pose and is the most informative structure for downstream analysis.

**filter_results.csv columns**:

| Column | Description |
|--------|-------------|
| `backbone_id` | Backbone identifier |
| `total_sequences` | Total MPNN sequences for this backbone |
| `passing_sequences` | Number of sequences passing all 4 criteria |
| `pass_rate` | passing_sequences / total_sequences |
| `best_complex_rmsd` | Lowest complex_rmsd among passing sequences |
| `best_iptm` | Highest ipTM among passing sequences |
| `methods_passing` | MPNN methods that produced passing sequences (e.g., "solmpnn,protmpnn") |

---

### What Comes Next

Backbones collected in `passing_N/` are candidates for **refinement runs** (see `REFOLDING.md`):

1. For each passing backbone, generate many MPNN variants (e.g., 10,000 sequences via SolubleMPNN)
2. Score with MPNN NLL (teacher-forcing log probability)
3. Select the top-scoring sequences (e.g., top 100–1,000 by NLL)
4. Refold with Boltz-2 (3 diffusion samples each)
5. Re-apply this analysis to find the best refined sequences
6. Optionally score top candidates with ipSAE for final validation

The refinement step dramatically expands sequence diversity for productive backbones. In Campaign 5, backbone `loop60_88348` went from 0/30 sequences with ipSAE > 0.7 in the initial screen to 1/741 in the refinement — only possible by sampling 10,000× more sequences.

---

### Key Lessons from Campaign 5

1. **Complex RMSD is the bottleneck**: 99%+ of designs fail complex_rmsd < 4 Å. A backbone that produces even one sequence passing this threshold is rare and valuable.

2. **ipTM ≥ 0.75 reliably approximates ipSAE > 0.4**: Pearson r = 0.91 between independent ipTM and ipSAE across 3,000 designs. This eliminates the need for ipSAE computation during backbone selection.

3. **Length 55 is the sweet spot** (for IL-13 cyclic binders): 7.3% of Length_55 backbones produced ipSAE > 0.5 hits, vs 2.7% for Length_60 and 1.1% for Length_50. Length_55 balances fold stability (low internal RMSD) with cyclic closure (low N-C distance).

4. **Max-across-samples, not median**: Using max ensures the design is robust across all diffusion samples. A design that fails in 1/3 samples is structurally unreliable, even if the median looks good.

5. **MPNN NLL does not predict binding within a scaffold**: Within-scaffold correlation between MPNN score and ipSAE is near zero. MPNN NLL is useful for filtering out poor sequences, but the top 100 vs top 1,000 by NLL perform similarly in terms of binding metrics. Select broadly.
