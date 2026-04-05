## Boltz-2 Independent Refolding

This document covers the Boltz-2 refolding step that follows MPNN inverse folding (see `MPNN_STEP.md`). The goal is to independently predict the structure of each designed binder-target complex using Boltz-2, producing confidence metrics (ipTM, pLDDT, PAE) that reflect genuine binding signal rather than template-biased self-confirmation.

---

### Prerequisites

- MPNN outputs (fasta, \*.fa, \*.fasta) extracted locally at 
- Boltz YAML files generated at `boltz_inputs/` (via `scripts/generate_boltz_yamls.py`)
- Target CIF: `targets/4i77.cif` (IL-13 receptor complex, PDB 4I77)
- Vast.ai account with SSH key at `~/.ssh/id_vastai`

---

### Part 1: YAML Generation (Local)

This was the final step of `MPNN_STEP.md` — run `scripts/generate_boltz_yamls.py` to produce one YAML per design. Recap of the critical details:

#### YAML Template

```yaml
sequences:
- protein:
    id: A
    sequence: <IL-13 target, 97 residues>
    msa: empty
- protein:
    id: B
    sequence: <designed binder, ~55-70 residues>
    msa: empty
templates:
- cif: /root/4i77.cif
  chain_id: A
  template_id: C
```

#### Critical: Boltz Template Chain Mapping

The `templates:` section maps a CIF file chain onto a YAML-defined protein chain. The two fields are:

| Field | Meaning | Value | Why |
|---|---|---|---|
| `chain_id` | Which **YAML** protein chain receives the template | `A` | The IL-13 target (chain A in our YAML) gets the structural template |
| `template_id` | Which chain **in the CIF file** to extract as template | `C` | In 4i77.cif, IL-13 is `label_asym_id: C` (PDB `auth_asym_id: Z`) |

**Common mistakes to avoid:**
- `chain_id` is NOT a CIF chain — it refers to the `id:` field in the `sequences:` section of the YAML
- `template_id` is NOT a YAML chain — it refers to the `label_asym_id` in the CIF file
- Boltz uses `label_asym_id` (A, B, C), NOT `auth_asym_id` (H, L, Z). In 4i77.cif: A=heavy chain (221 res), B=light chain (221 res), C=IL-13 (97 res)
- Do NOT template the binder — only the target gets a template. The binder must be predicted from sequence alone for genuine confidence metrics

#### CIF Path

The YAML hardcodes `cif: /root/4i77.cif`. This is the path on the Vast.ai instance where 4i77.cif must be uploaded. Adjust if using a different compute environment.

#### Output

- `<TARGET_DIR>/boltz_inputs/` — one YAML per design (e.g., `loop55_00562_protmpnn_00.yaml`)
- `<TARGET_DIR>/mpnn_scores.csv` — design IDs, binder sequences, MPNN scores
- For example, For 155 backbones x 3 methods x 10 sequences = **4,650 YAMLs**

---

### Part 2: Vast.ai Instance Setup

#### Instance Requirements

| Parameter | Value | Notes |
|---|---|---|
| Template hash | `adf40d9e3ce6d08240402e23f0e9c274` | `liorz/boltz-vast-ai:cuda-12.4.1-auto` — Boltz pre-installed |
| GPUs | 8x RTX 3090 | For `--devices 8` parallel prediction |
| Min VRAM per GPU | 16 GB | 3090 (24GB) or 4090 (24GB) work well |
| Disk | 60 GB | 4,650 YAMLs input (~500KB) + outputs (~4.6GB uncompressed) |
| Internet DL speed | > 1000 Mbps | Filter with `vastai search offers` to avoid slow image pulls |

#### Create Instance

```bash
# Search for 8x3090 offers
vastai search offers 'gpu_name=RTX_3090 num_gpus=8 inet_down>1000 reliability>0.95' \
  --order 'dph_total'

# Create instance
vastai create instance <offer_id> \
  --template_hash adf40d9e3ce6d08240402e23f0e9c274 \
  --disk 60
```

Wait for the instance to reach "running" status (can take 5-15 minutes for image pull):
```bash
vastai show instances --raw | jq '.[] | {id, actual_status, ssh_host, ssh_port}'
```

#### SSH Connection

```bash
# Get connection details
vastai ssh-url <instance_id>
# Returns: ssh://root@<host>:<port>

# Connect
ssh -i ~/.ssh/id_vastai -p <port> root@<host>
```

**Important**: Always use `-i ~/.ssh/id_vastai` explicitly for both SSH and SCP.

---

### Part 3: Upload Inputs

#### Upload Target CIF

```bash
scp -i ~/.ssh/id_vastai -P <port> targets/4i77.cif root@<host>:/root/4i77.cif
```

**Verify the upload** — truncated transfers are common over Vast.ai SSH:
```bash
ssh -i ~/.ssh/id_vastai -p <port> root@<host> 'wc -c /root/4i77.cif'
# Expected: ~850KB (850xxx bytes). If much smaller, re-upload.
```

#### Upload Boltz Input YAMLs

Archive and upload (4,650 individual SCPs would be too slow):
```bash
cd Length_55
tar czf boltz_inputs.tar.gz boltz_inputs/
scp -i ~/.ssh/id_vastai -P <port> boltz_inputs.tar.gz root@<host>:/root/

# Extract on remote
ssh -i ~/.ssh/id_vastai -p <port> root@<host> \
  'cd /root && tar xzf boltz_inputs.tar.gz && ls boltz_inputs/ | wc -l'
# Should print: 4650
```

---

### Part 4: Run Boltz-2 Predictions

#### Command

```bash
ssh -i ~/.ssh/id_vastai -p <port> root@<host> \
  'nohup boltz predict /root/boltz_inputs/ \
    --diffusion_samples 3 \
    --devices 8 \
    --out_dir /root/boltz_outputs \
    > /root/boltz_run.log 2>&1 &'
```

| Parameter | Value | Rationale |
|---|---|---|
| `--diffusion_samples 3` | 3 models per design | Enables median-based scoring across models; balances cost vs statistical robustness |
| `--devices 8` | Use all 8 GPUs | Parallelizes across GPUs; each batch processes 8 designs simultaneously |
| `--out_dir` | `/root/boltz_outputs` | Outputs land in `boltz_outputs/boltz_results_boltz_inputs/predictions/` |

#### Monitoring Progress

```bash
# Check batch progress (582 batches = ceil(4650/8))
ssh -i ~/.ssh/id_vastai -p <port> root@<host> \
  'grep "Predicting DataLoader" /root/boltz_run.log | tail -1'

# Count completed prediction directories
ssh -i ~/.ssh/id_vastai -p <port> root@<host> \
  'ls /root/boltz_outputs/boltz_results_boltz_inputs/predictions/ | wc -l'

# Check if process is still running
ssh -i ~/.ssh/id_vastai -p <port> root@<host> \
  'ps aux | grep "boltz predict" | grep -v grep | wc -l'
# 0 = finished, >0 = still running
```

#### Expected Performance

| Metric | Value |
|---|---|
| Batches | ceil(4650 / 8) = 582 |
| Time per batch | ~23 seconds |
| Total runtime | ~3.5-4 hours |
| Cost (8x3090 @ $1.39/hr) | ~$5-6 |

#### Batch Calculation

Boltz distributes inputs across `--devices N` GPUs. With 4,650 inputs and 8 devices: ceil(4650/8) = 582 batches. Each batch processes 8 YAMLs in parallel, one per GPU. With `--diffusion_samples 3`, each YAML produces 3 model outputs.

---

### Part 5: Download Results

#### Tar and Download

Once the process count drops to 0 and the prediction directory count matches the input count:

```bash
# Create archive on remote (~3 min for 4.6GB)
ssh -i ~/.ssh/id_vastai -p <port> root@<host> \
  'cd /root && tar czf boltz_outputs.tar.gz boltz_outputs/'

# Check archive size
ssh -i ~/.ssh/id_vastai -p <port> root@<host> \
  'ls -lh /root/boltz_outputs.tar.gz'
# Expected: ~3.2 GB

# Download
scp -i ~/.ssh/id_vastai -P <port> root@<host>:/root/boltz_outputs.tar.gz \
  Length_55/boltz_outputs.tar.gz
```

#### Fallback: Split Download

If SCP drops on large transfers (common on Vast.ai):

```bash
# Split into 50MB chunks on remote
ssh -i ~/.ssh/id_vastai -p <port> root@<host> \
  'cd /root && split -b 50m boltz_outputs.tar.gz boltz_part_'

# Download each part
for part in $(ssh -i ~/.ssh/id_vastai -p <port> root@<host> 'ls /root/boltz_part_*'); do
  scp -i ~/.ssh/id_vastai -P <port> root@<host>:$part Length_55/$(basename $part)
done

# Reassemble locally
cat Length_55/boltz_part_* > Length_55/boltz_outputs.tar.gz
rm Length_55/boltz_part_*
```

#### Extract and Verify

```bash
cd Length_55
tar xzf boltz_outputs.tar.gz
ls boltz_outputs/boltz_results_boltz_inputs/predictions/ | wc -l
# Should print: 4650
```

#### Destroy Instance

**Only after verifying the download is complete and correct:**
```bash
vastai destroy instance <instance_id>
```

---

### Part 6: Output Structure

```
Length_55/boltz_outputs/
└── boltz_results_boltz_inputs/
    └── predictions/
        ├── loop55_00562_protmpnn_00/
        │   ├── loop55_00562_protmpnn_00_model_0.cif      # Structure model 0
        │   ├── loop55_00562_protmpnn_00_model_1.cif      # Structure model 1
        │   ├── loop55_00562_protmpnn_00_model_2.cif      # Structure model 2
        │   ├── confidence_loop55_00562_protmpnn_00_model_0.json
        │   ├── confidence_loop55_00562_protmpnn_00_model_1.json
        │   ├── confidence_loop55_00562_protmpnn_00_model_2.json
        │   ├── pae_loop55_00562_protmpnn_00_model_0.npz  # PAE matrix (N×N)
        │   ├── pae_loop55_00562_protmpnn_00_model_1.npz
        │   ├── pae_loop55_00562_protmpnn_00_model_2.npz
        │   ├── plddt_loop55_00562_protmpnn_00_model_0.npz  # Per-residue pLDDT (N,)
        │   ├── plddt_loop55_00562_protmpnn_00_model_1.npz
        │   ├── plddt_loop55_00562_protmpnn_00_model_2.npz
        │   ├── pde_loop55_00562_protmpnn_00_model_0.npz  # Pairwise distance error
        │   ├── pde_loop55_00562_protmpnn_00_model_1.npz
        │   └── pde_loop55_00562_protmpnn_00_model_2.npz
        ├── loop55_00562_protmpnn_01/
        │   └── ... (same 15 files)
        └── ... (4,650 directories total)
```

**15 files per design** (5 file types x 3 models), **69,750 files total**.

~876 KB per design directory, ~4.6 GB total uncompressed, ~3.2 GB compressed.

#### Confidence JSON Fields

```json
{
  "confidence_score": 0.7132,
  "ptm": 0.5915,
  "iptm": 0.1629,
  "ligand_iptm": 0.0,
  "protein_iptm": 0.1629,
  "complex_plddt": 0.8507,
  "complex_iplddt": 0.797,
  "complex_pde": 1.1267,
  "complex_ipde": 8.7431,
  "chains_ptm": {"0": 0.8925, "1": 0.9492},
  "pair_chains_iptm": {
    "0": {"0": 0.8925, "1": 0.1460},
    "1": {"0": 0.1629, "1": 0.9492}
  }
}
```

Key metrics for binder evaluation:
- **`iptm`** (or `protein_iptm`): Interface pTM — primary Boltz confidence for binding. Higher = more confident binding prediction. > 0.5 is promising, > 0.7 is strong.
- **`complex_plddt`**: Overall per-residue confidence. > 0.7 is good.
- **`complex_iplddt`**: Interface-only pLDDT. > 0.7 is good.
- **`chains_ptm`**: Per-chain structural confidence. Chain 0 = target (A), Chain 1 = binder (B).
- **`pair_chains_iptm`**: Asymmetric interface confidence matrix between chain pairs.

#### NPZ File Contents

| File | Key | Shape | Description |
|---|---|---|---|
| `pae_*.npz` | `pae` | (N, N) | Predicted Aligned Error matrix. N = total residues (target + binder). Used by ipSAE. |
| `plddt_*.npz` | `plddt` | (N,) | Per-residue pLDDT scores |
| `pde_*.npz` | `pde` | (N, N) | Pairwise Distance Error |

For a 97-residue target + 65-residue binder: N = 162. The PAE matrix is 162x162.

---

### Part 7: Next Steps

After refolding, the typical pipeline continues with analysis. see REFOLDING_ANALYSIS.md for more details

---

### Lessons Learned and Pitfalls

1. **Boltz template `chain_id` vs `template_id` confusion**: These fields are unintuitive. `chain_id` = YAML chain, `template_id` = CIF chain. Getting them backwards causes either "chain not found" errors or silent misalignment. Read Boltz source `schema.py` lines 1640-1700 if in doubt.

2. **4i77.cif chain naming**: PDB `auth_asym_id` (H, L, Z) differs from mmCIF `label_asym_id` (A, B, C). Boltz uses `label_asym_id`. IL-13 is chain C (label) / chain Z (auth).

3. **CIF upload truncation**: SCP over Vast.ai can silently truncate files. Always verify file size after upload. 4i77.cif should be ~850KB. A 261KB file means truncated transfer.

4. **Instance reliability**: Vast.ai instances can die mid-run. The first attempt crashed at 250/582 batches. Solutions:
   - Monitor periodically (check process count + prediction count)
   - Boltz does NOT resume — a crashed run must restart from scratch
   - Filter for machines with `reliability > 0.95` and `inet_down > 1000`
   - Prefer machines that load the image quickly (some take 30+ min)

5. **SSH drops on large downloads**: The 3.2GB archive may fail on a single SCP. Use the split-download fallback documented above.

6. **Cost awareness**: 8x3090 instances cost $1.39-$2.50/hr. Destroy immediately after downloading results. A forgotten instance burns ~$33/day.

7. **`--devices` must match GPU count**: Using `--devices 8` on a 4-GPU machine will cause errors. Match to the actual GPU count of the instance.
