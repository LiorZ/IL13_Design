## Sequence Design (Inverse Folding) + Boltz Refolding YAML Generation

This document covers the full pipeline from filtered backbone scaffolds to Boltz-2 refolding inputs:
1. MPNN inverse folding (3 models) on a Vast.ai GPU instance
2. Boltz-2 YAML generation from MPNN outputs (local)

---

### Prerequisites

- Passing backbone CIFs from the filtering step (e.g. `Length_55/passing/*.cif`)
- Target structure: `IL13_AF3.cif` (IL-13, AlphaFold3 predicted structure)
- Enhanced MPNN weights: `models/enhanced_mpnn_step_80000.pt` (local, checked into repo)
- Vast.ai account with SSH key at `~/.ssh/id_vastai`

---

### Part 1: MPNN Inverse Folding

#### Models

| Model | Foundry model_type | Checkpoint | Install method |
|---|---|---|---|
| ProteinMPNN (Vanilla) | `protein_mpnn` | `proteinmpnn_v_48_020.pt` | `foundry install proteinmpnn` |
| SolubleMPNN | `protein_mpnn` | `solublempnn_v_48_020.pt` | `foundry install solublempnn` |
| Enhanced MPNN | `ligand_mpnn` | `enhanced_mpnn_step_80000.pt` | Manual upload (finetuned LigandMPNN via ResiDPO) |

All three models use `--is_legacy_weights True`. The `_020` suffix means the 0.2 gaussian noise model version.

#### Run Parameters

| Parameter | Value | Notes |
|---|---|---|
| `--number_of_batches` | 10 | 10 sequence variants per backbone per model |
| `--structure_noise` | 0.15 | Gaussian noise level |
| `--temperature` | 0.1 | Sampling temperature |
| `--fixed_chains` | B | Keep IL-13 target fixed, design only chain A (binder) |
| `--fixed_residues` | `"A1"` | Fix leading Cysteine on chain A (cyclic disulfide constraint) |
| `--omit` | `'["CYS"]'` | Prevent cysteine at any designed position (only the fixed A1 Cys is allowed) |

**Important**: Do NOT use `--designed_chains` and `--fixed_chains` together — they conflict. Use only `--fixed_chains B` and Foundry will automatically design all non-fixed chains.

#### Chain Assignment

- **Chain A** = designed binder (cyclic, ~55-70 residues). Position 1 must be Cysteine (cyclic disulfide constraint).
- **Chain B** = IL-13 target (parsed from target CIF, always fixed)

#### Vast.ai Instance Setup

1. **Create instance** using the Foundry image:
   ```
   vastai create instance <offer_id> --template_hash 60b96e98f7f54c103e01b73ce9bb3055 --disk 40
   ```

   GPU: RTX 3090 or 4090, min 24 GB VRAM.

2. **Get SSH connection details**:
   ```
   vastai ssh-url <instance_id>
   ```
   This returns `ssh://root@<ip>:<port>`. Always use direct IP — the `ssh3.vast.ai` relay is unreliable. Always pass `-i ~/.ssh/id_vastai` explicitly.

3. **Install Foundry and checkpoints** on the instance:
   ```bash
   source /venv/main/bin/activate
   uv pip install "rc-foundry[all]"
   foundry install proteinmpnn
   foundry install solublempnn
   ```
   This downloads checkpoints to `/root/.foundry/checkpoints/`.

4. **Upload files to instance**:
   ```bash
   # Upload passing backbones
   scp -i ~/.ssh/id_vastai -P <port> Length_55/passing/*.cif root@<ip>:/workspace/backbones/

   # Upload target structure
   scp -i ~/.ssh/id_vastai -P <port> targets/IL13_AF3.cif root@<ip>:/workspace/backbones/

   # Upload Enhanced MPNN weights
   scp -i ~/.ssh/id_vastai -P <port> ../models/enhanced_mpnn_step_80000.pt root@<ip>:/workspace/checkpoints/
   ```

5. **Use `uv` for any pip installs** — the Foundry image uses uv, not pip. The active environment is `/venv/main`.

#### Checkpoint Paths on Instance

```
/root/.foundry/checkpoints/proteinmpnn_v_48_020.pt
/root/.foundry/checkpoints/solublempnn_v_48_020.pt
/workspace/checkpoints/enhanced_mpnn_step_80000.pt
```

#### Running

Upload and execute the batch script `scripts/run_mpnn_batch.sh`:
```bash
scp -i ~/.ssh/id_vastai -P <port> scripts/run_mpnn_batch.sh root@<ip>:/workspace/
ssh -i ~/.ssh/id_vastai -p <port> root@<ip> \
  "source /venv/main/bin/activate && nohup bash /workspace/run_mpnn_batch.sh > /workspace/mpnn_batch.log 2>&1 &"
```

Monitor progress:
```bash
ssh -i ~/.ssh/id_vastai -p <port> root@<ip> "tail -10 /workspace/mpnn_batch.log"
```

Typical runtime: ~45-55 minutes for 155 backbones x 3 models on a single RTX 3090.

#### Output Structure

```
/workspace/mpnn_outputs/
├── proteinmpnn/     # 155 .fa + 1550 .cif (10 per backbone)
├── solublempnn/     # 155 .fa + 1550 .cif
└── enhanced/        # 155 .fa + 1550 .cif
```

Each `.fa` file contains 10 sequences. FASTA headers include `sequence_recovery=` scores (and `ligand_interface_sequence_recovery=` for Enhanced MPNN). The sequences are concatenated chain A + chain B without separator — the script splits them using the first 11 residues of the target sequence parsed from the CIF file.

#### Downloading Results

```bash
ssh -i ~/.ssh/id_vastai -p <port> root@<ip> "cd /workspace && tar czf mpnn_outputs.tar.gz mpnn_outputs/"
scp -i ~/.ssh/id_vastai -P <port> root@<ip>:/workspace/mpnn_outputs.tar.gz .
vastai destroy instance <instance_id>
```

Always destroy the instance immediately after downloading to stop charges.

---

### Part 2: Boltz-2 Refolding YAML Generation

After downloading and extracting the MPNN outputs locally, generate Boltz-2 prediction YAMLs using `scripts/generate_boltz_yamls.py`.

#### What the Script Does

1. Parses the target sequence from the CIF file specified by `--target-cif` (default: `targets/IL13_AF3.cif`)
2. Reads all `.fa` files from `mpnn_outputs/{proteinmpnn,solublempnn,enhanced}/`
3. For each sequence, splits the concatenated FASTA into binder + target using the first 11 residues of the parsed target sequence as a marker
4. Verify binder position 1 to Cysteine (cyclic disulfide constraint)
5. Writes a Boltz-2 YAML per sequence with the IL-13 target templated on IL13_AF3.cif
6. Outputs `mpnn_scores.csv` with all design IDs, sequences, and recovery scores

#### YAML Format

```yaml
sequences:
- protein:
    id: A
    sequence: <IL-13 target, parsed from target CIF>
    msa: empty
- protein:
    id: B
    sequence: <designed binder, ~64-70 residues>
    msa: empty
templates:
- cif: /root/IL13_AF3.cif
  chain_id: A
  template_id: A
```

Key design choices:
- **Chain A = target** (IL-13) with structural template from IL13_AF3.cif mapped to it
- **Chain B = binder** with NO template — Boltz-2 must predict the complex from sequence alone
- `msa: empty` for both chains — no MSA search, pure sequence-based prediction
- This is the "independent refolding" approach: the binder has no structural prior, so confidence metrics (ipTM, ipSAE) reflect genuine predicted binding, not self-fulfilling template bias

#### Naming Convention

use the loop length, for example if the length is 55:
`loop55_{backbone_num}_{method}_{batch_num}.yaml`

- `backbone_num`: 5-digit zero-padded number from the original BoltzGen backbone filename
- `method`: `protmpnn`, `solmpnn`, or `enhmpnn`
- `batch_num`: 2-digit zero-padded (00-09), from the MPNN batch index `_bN_d0` in the FASTA header

#### Running

```bash
python scripts/generate_boltz_yamls.py
```

Outputs:
- `boltz_inputs/` — 4,650 YAML files (155 backbones x 3 methods x 10 sequences)
- `mpnn_scores.csv` — design metadata and binder sequences

#### Template CIF Path

The YAML hardcodes `cif: /root/IL13_AF3.cif` — this is the path on the Vast.ai Boltz instance where the target CIF must be uploaded before running predictions. Adjust if using a different compute environment.

---

### Known Issues and Lessons Learned
3. **`--is_legacy_weights` must be True**: All three checkpoint formats (ProteinMPNN, SolubleMPNN, Enhanced MPNN) require `--is_legacy_weights True`. Using `False` causes `TypeError: Expected checkpoint to be a dict with a 'model' key`.

4. **Leading Cysteine**: The binder's first residue must be Cysteine for the cyclic disulfide. MPNN does not always preserve it. Use `--fixed_residues "A1"` during MPNN runs, or enforce it post-hoc by replacing position 1 with C in `generate_boltz_yamls.py`.
