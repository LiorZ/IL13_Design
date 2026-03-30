# Backbone Filter Pipeline — Documentation for Future AI Agents

This document describes how to filter BoltzGen-generated cyclic backbone scaffolds to identify candidates suitable for downstream sequence design (MPNN) and structure validation (Boltz-2 refolding). The pipeline applies three sequential structural filters to multi-chain CIF files and produces a filtered set of passing scaffolds.

## Prerequisites

### Python Environment

The filter scripts require:
- **biotite** (>= 1.0) — for DSSP secondary structure annotation
- **BioPython** (>= 1.80) — for SASA computation via Shrake-Rupley
- **pandas** — for DataFrame operations and CSV I/O
- **numpy** — for coordinate math

Install if needed:
```bash
pip install biotite biopython pandas numpy
```

### Input Data

- A directory of CIF files, each containing a **two-chain complex** (binder + target)
- The CIF files come from BoltzGen's `intermediate_designs/` directory
- Typical count: 10,000–100,000 backbone scaffolds per length variant

### Directory Layout (Expected)

```
<CWD>/
├── <LENGTH_DIR>/
│   ├── intermediate_designs/     # Raw BoltzGen CIF outputs
│   ├── filter_results.csv        # Output: per-backbone filter metrics
│   ├── passing_scaffolds/        # Output: CIFs that pass all filters
│   └── filter_run.log            # Runtime log from nohup
├── scripts/
│   ├── filter_backbones.py       # CLI entry point
│   ├── extract_passing_scaffolds.py  # Post-filter extraction
│   └── filters/
│       ├── __init__.py
│       ├── base.py               # FilterResult + BaseFilter ABC
│       ├── pipeline.py           # FilterPipeline orchestrator
│       ├── terminal_ss.py        # Filter 1: Terminal SS (DSSP)
│       ├── orientation.py        # Filter 2: Orientation (ray + distance)
│       └── sasa.py               # Filter 3: Solvent exposure (rSASA)
└── reports/
    └── FILTER_REPORT_*.md        # Generated analysis reports
```

---

## The Three Filters

All three filters must pass for a backbone to be selected. They target the cyclization junction — the N- and C-terminal loop regions where the binder will be cyclized via a disulfide bond or other chemistry.

### Filter 1: Terminal Secondary Structure (DSSP)

**Purpose**: Verify that binder terminal residues are in loop/coil conformation, not helix or strand. Helical or strand terminals would resist cyclization.

**Algorithm**:
1. Parse the CIF file using biotite
2. Extract the binder chain
3. Run `biotite.structure.annotate_sse()` (DSSP-based) to assign per-residue secondary structure: `'c'` (coil), `'a'` (helix), `'b'` (strand)
4. Check the first N and last N residues of the binder
5. Count how many are coil at each terminus
6. Pass if both termini have >= `min_coil_count` coil residues

**Default Parameters**:
| Parameter | Default | Description |
|-----------|---------|-------------|
| `--ss-n-terminal` | 4 | Number of residues to check at each terminus |
| `--ss-min-coil` | 3 | Minimum coil residues required per terminus |

**Typical Pass Rate**: 60–70%

**Output Metrics**:
- `terminal_ss_n_term_coil_count` — coil residues at N-terminus (0–4)
- `terminal_ss_c_term_coil_count` — coil residues at C-terminus (0–4)
- `terminal_ss_n_term_helix_count`, `terminal_ss_n_term_strand_count` — non-coil counts
- Same for C-terminus

### Filter 2: Cyclization Site Orientation

**Purpose**: Reject scaffolds where the cyclization junction faces the target protein. The junction must point away from the binding interface so cyclization chemistry doesn't interfere with binding.

**Algorithm — Two Sub-checks**:

#### Sub-check A: CA→CB Ray Test
1. For the first and last binder residue, compute the CA→CB direction vector
2. Extend this vector as an infinite ray (forward direction only, t > 0)
3. For each target atom, compute the closest approach distance to this ray:
   - Project the CA→target_atom vector onto the ray unit vector
   - Only consider forward projections (proj > 0)
   - Compute perpendicular distance = ||target_atom - projection||
   - Take the minimum across all target atoms
4. If the minimum approach distance < `ray_radius` for either terminus → the junction faces the target → FAIL

#### Sub-check B: Distance to Binding Hotspot
1. Identify target binding hotspot CA atoms (by residue number)
2. For the first and last N binder residues, compute CA-CA distances to all hotspot residues
3. Take the overall minimum distance
4. If minimum distance < `min_distance` → the junction is too close to the binding site → FAIL

Both sub-checks must pass.

**Default Parameters**:
| Parameter | Default | Description |
|-----------|---------|-------------|
| `--binding-residues` | `14,104,107` | Target hotspot residue numbers (IL-13 specific) |
| `--ray-radius` | 8.0 | CA→CB ray proximity threshold (Angstroms) |
| `--min-distance` | 10.0 | Minimum terminal-to-hotspot CA distance (Angstroms) |
| `--orient-n-terminal` | 4 | Number of terminal residues for distance check |

**Note on `--binding-residues`**: These are target-specific. For IL-13 (IL13_AF3), residues 14, 104, 107 define the binding hotspot. For a different target, you must update these to reflect the relevant interface residues.

**Typical Pass Rate**: 20–27%

**Output Metrics**:
- `orientation_nterm_ray_min_dist` — closest approach of N-term CA→CB ray to target (Angstroms, `inf` if ray misses)
- `orientation_cterm_ray_min_dist` — same for C-terminus
- `orientation_ray_hits_target` — 1.0 if either ray is within `ray_radius`, else 0.0
- `orientation_min_term_to_binding` — minimum CA-CA distance from any terminal residue to any hotspot residue

### Filter 3: Solvent Exposure (rSASA)

**Purpose**: Verify that the cyclization site terminal loops are solvent-exposed (accessible for chemical modification). Buried terminals cannot be cyclized.

**Algorithm**:
1. Parse the CIF with BioPython's `MMCIFParser`
2. Compute SASA using Shrake-Rupley algorithm at residue level
3. Compute relative SASA (rSASA) = SASA / max_SASA, using Tien et al. 2013 Gly-X-Gly reference values
4. **N-terminal loop**: Check residues 2 through 2+N (skip residue 1 = Cys, which forms the disulfide)
5. **C-terminal loop**: Check the last N residues
6. Count how many residues at each terminus have rSASA >= threshold
7. Pass if both termini have >= `min_exposed_count` exposed residues

**Default Parameters**:
| Parameter | Default | Description |
|-----------|---------|-------------|
| `--rsasa-threshold` | 0.5 | Minimum rSASA to count as exposed |
| `--sasa-n-loop` | 3 | Number of loop residues to check per terminus |
| `--sasa-min-exposed` | 2 | Minimum exposed residues per terminus |

**Why this is the bottleneck**: The cyclic constraint pulls the C-terminus back toward the protein core, burying it. Only ~1% of backbones have sufficient C-terminal exposure. This filter alone cuts ~99% of candidates.

**Typical Pass Rate**: ~1% (the universal bottleneck across all length variants)

**Output Metrics**:
- `sasa_nterm_loop_mean_rsasa` — mean rSASA of N-terminal loop residues
- `sasa_cterm_loop_mean_rsasa` — mean rSASA of C-terminal loop residues
- `sasa_nterm_exposed_count` — number of N-terminal residues with rSASA >= threshold
- `sasa_cterm_exposed_count` — same for C-terminus

---

## Step-by-Step Procedure

### Step 1: Run the Backbone Filter

The filter takes a long time on large datasets (~12 struct/s, ~2 hours for 90k backbones). Use `nohup` to run it in the background.

```bash
cd <CWD>

nohup python scripts/filter_backbones.py \
    --input-dir <LENGTH_DIR>/intermediate_designs \
    --output-csv <LENGTH_DIR>/filter_results.csv \
    > <LENGTH_DIR>/filter_run.log 2>&1 &
```

**Monitor progress**:
```bash
tail -f <LENGTH_DIR>/filter_run.log
```

Progress is printed every 100 structures:
```
[   800/92800] 64s elapsed, 7392s remaining, 12.4 struct/s | 2 passing all filters
```

**Incremental safety**: The CSV is written incrementally (flushed after each row), so partial results are available if the process is interrupted.

**Chain ID configuration**: The default chain mapping is binder=A, target=B. If your backbone CIFs use different chain assignments, specify:
```bash
--binder-chain A --target-chain B
```

**Full CLI reference**:
```
python scripts/filter_backbones.py --help

Required:
  --input-dir PATH          Directory containing CIF files to filter
  --output-csv PATH         Path for output CSV with filter results

Optional:
  --glob-pattern "*.cif"    Glob pattern to match CIF files
  --binder-chain A          Binder chain ID in CIF
  --target-chain B          Target chain ID in CIF
  --ss-n-terminal 4         Terminal residues to check (DSSP)
  --ss-min-coil 3           Minimum coil count per terminus
  --binding-residues 14,104,107  Target hotspot residues
  --ray-radius 8.0          CA→CB ray threshold (Angstroms)
  --min-distance 10.0       Min terminal-to-hotspot distance (Angstroms)
  --orient-n-terminal 4     Terminal residues for distance check
  --rsasa-threshold 0.5     Minimum rSASA for exposure
  --sasa-n-loop 3           Loop residues to check per terminus
  --sasa-min-exposed 2      Min exposed residues per terminus
```

### Step 2: Extract Passing Scaffolds

After the filter completes, extract the passing CIF files:

```bash
python scripts/extract_passing_scaffolds.py \
    --filter-csv <LENGTH_DIR>/filter_results.csv \
    --input-dir <LENGTH_DIR>/intermediate_designs \
    --output-dir <LENGTH_DIR>/passing_scaffolds
```

This copies all CIF files where `all_pass == True` to the output directory.

**Expected output**:
```
Filter results: 185/92802 passing (0.20%)
Copied 185 passing scaffolds to <LENGTH_DIR>/passing_scaffolds

Per-filter pass rates:
  terminal_ss_pass:         65789/92802 (70.9%)
  orientation_pass:         24519/92802 (26.4%)
  sasa_pass:                   928/92802 (1.0%)
  all_pass:                    185/92802 (0.20%)
```

### Step 3: Verify Results

Check the output:
```bash
# Count passing scaffolds
ls <LENGTH_DIR>/passing_scaffolds/*.cif | wc -l

# Spot-check a passing scaffold
head -20 <LENGTH_DIR>/passing_scaffolds/<any_file>.cif

# Check filter_results.csv
python -c "
import pandas as pd
df = pd.read_csv('<LENGTH_DIR>/filter_results.csv')
print(f'Total: {len(df)}')
print(f'All pass: {df[\"all_pass\"].sum()}')
print(f'Pass rate: {100 * df[\"all_pass\"].mean():.2f}%')
"
```

---

## Expected Pass Rates by Length Variant

From Campaign 5 comparative analysis (10k subsets):

| Variant | Terminal SS | Orientation | SASA | **All Three** |
|---------|-----------|-------------|------|--------------|
| 50aa | 70.8% | 26.4% | 1.0% | **0.20%** |
| 45aa | 42.7% | 14.1% | 1.1% | **0.10%** |
| 55aa | 58.1% | 26.1% | 1.2% | **0.16%** |

**Key observations**:
1. 50aa is the best variant — highest combined pass rate
2. 45aa struggles with C-terminal loop compliance and ray clearance
3. SASA is the universal bottleneck (~1%) across all lengths
4. The C-terminal loop burial is intrinsic to the cyclic constraint

## Scaling Expectations

| Input Size | Expected Passing (at 0.20%) | Estimated Time (12 struct/s) |
|------------|----------------------------|------------------------------|
| 10,000 | ~20 | ~14 min |
| 50,000 | ~100 | ~70 min |
| 100,000 | ~200 | ~2.3 hours |

---

## Architecture Notes

### Module Structure

The filter system uses a clean abstract pattern:

```
BaseFilter (ABC)
  ├── name: str (property)
  └── run(cif_path) → FilterResult(passed, metrics, details)

FilterPipeline
  ├── filters: list[BaseFilter]
  ├── run_single(cif_path) → dict
  └── run_directory(input_dir, output_csv) → DataFrame
```

Each filter is stateless and independently testable. The pipeline orchestrator handles:
- Directory traversal and glob matching
- Incremental CSV writing for crash safety
- Progress reporting (every 100 structures)
- Summary statistics printing

### Adding a New Filter

To add a 4th filter:
1. Create `scripts/filters/my_filter.py` with a class extending `BaseFilter`
2. Implement the `name` property and `run()` method
3. Add to `scripts/filters/__init__.py`
4. Register in `filter_backbones.py` by adding CLI args and instantiating in the `filters` list

### CIF Parsing

The filters use two different CIF parsers:
- **Terminal SS**: biotite (`pdbx.CIFFile.read` + `pdbx.get_structure`) — needed for `annotate_sse()`
- **Orientation**: Custom lightweight parser (reads ATOM lines, splits by column index) — faster, no dependencies
- **SASA**: BioPython (`MMCIFParser` + `ShrakeRupley`) — needed for SASA computation

**Important**: The custom parser in `orientation.py` (`_parse_cif_atoms`) uses hardcoded column indices (`parts[6]` for chain, `parts[8]` for resnum, etc.). This works for BoltzGen backbone CIFs but may break on CIFs with different `_atom_site.` column orderings (e.g., Boltz-2 refolded outputs). If adapting this for different CIF formats, consider using the dynamic column parser from `extract_all_metrics.py` (see IPSAE_FILTER.md).

---

## Critical Know-How

### Chain Assignment in Backbone CIFs

BoltzGen backbone CIFs use:
- **Chain A** = Binder (designed protein)
- **Chain B** = Target (IL-13)

This is the **opposite** of Boltz-2 refolded outputs (where A=target, B=binder). The filter scripts default to binder=A, target=B matching the backbone format.

### Cys-1 Skipping in SASA

The first residue of the binder (Cys) forms a disulfide in BoltzGen output, so its SASA is artificially low. The SASA filter skips it when computing N-terminal loop exposure (checks residues 2 through N+1 instead of 1 through N).

### rSASA Reference Values

Relative SASA is computed using Tien et al. 2013 maximum SASA values (Gly-X-Gly tripeptide reference):

| Residue | Max SASA (A^2) | Residue | Max SASA (A^2) |
|---------|---------------|---------|---------------|
| ALA | 129 | LEU | 201 |
| ARG | 274 | LYS | 236 |
| ASN | 195 | MET | 224 |
| ASP | 193 | PHE | 240 |
| CYS | 167 | PRO | 159 |
| GLN | 225 | SER | 155 |
| GLU | 223 | THR | 172 |
| GLY | 104 | TRP | 285 |
| HIS | 224 | TYR | 263 |
| ILE | 197 | VAL | 174 |

### Ray Test Geometry

The CA→CB ray test projects a ray from the alpha carbon through the beta carbon of the terminal residue, extending to infinity. If this ray passes within 8 Angstroms of any target atom, the terminal is considered to face the target. This is a geometric proxy for "the cyclization chemistry would clash with the target."

Glycine has no CB atom, so the ray test is skipped for glycine terminals (returns `inf` distance, i.e., passes).

### Binding Hotspot Residues

The `--binding-residues` parameter defines which target residues constitute the binding interface. These are target-specific:
- **IL-13 (IL13_AF3)**: residues 14, 104, 107 (key contact residues for binder design)
- For other targets: identify interface residues from co-crystal structures or computational analysis

---

## What Comes After Filtering

The passing scaffolds feed into the downstream pipeline:

1. **MPNN Sequence Design** → see `MPNN_STEP.md`
   - Run ProteinMPNN, SolubleMPNN, Enhanced MPNN on passing scaffolds
   - 10 sequences per backbone per method = 30 designs per backbone

2. **Boltz-2 Independent Refolding** → see `REFOLDING.md`
   - Generate YAML inputs for Boltz-2
   - Run on Vast.ai GPU instances
   - 3 diffusion samples per design

3. **Metric Extraction and ipSAE Scoring** → see `IPSAE_FILTER.md`
   - Extract confidence metrics (ipTM, pLDDT, PDE, RMSD)
   - Run ipSAE for independent binding assessment
   - Compile all_metrics.csv for final ranking
