# IL-13 Mini Protein Binder Campaign — 80aa Cyclic Binders

## Overview

This campaign designed cyclic mini protein binders targeting IL-13 (PDB: 4I77) for Eosinophilic Esophagitis (EoE). The binders are 84 residues (80aa loop + terminal Cys pair for cyclization) targeting IL-13 residues 6-21 and 91-110 to inhibit IL-13R1 binding and prevent IL-4R recruitment.

## Pipeline Summary

| Step | Input | Output | Key Metric |
|------|-------|--------|------------|
| 1. Backbone Generation (BoltzGen) | IL-13 target CIF | 100,000 cyclic scaffolds | — |
| 2. Backbone Filtering | 100,000 scaffolds | 419 passing (0.42%) | Terminal SS, cyclization, solvent exposure |
| 3. MPNN Inverse Folding | 419 backbones | 12,570 designs (3 methods x 10 seqs) | — |
| 4. Boltz-2 Refolding | 12,570 YAMLs | 12,570 predictions (3 diffusion samples) | — |
| 5. Refolding Analysis | 12,570 predictions | 9 passing designs (0.07%) | 4-criteria filter |
| 6. Refinement MPNN | 5 backbones | 150,000 sequences (3 methods x 10k) | — |
| 7. Refinement Selection | 150,000 sequences | 5,000 (top 1,000/backbone) | Sequence recovery ranking |
| 8. Refinement Boltz-2 | 5,000 YAMLs | 5,000 predictions (3 diffusion samples) | — |
| 9. Refinement Analysis | 5,000 predictions | **154 passing (3.08%)** | 4-criteria filter |
| 10. ipSAE Scoring | 154 passing designs | **3 with ipSAE > 0.7** | Gold-standard binding metric |

## Structural Quality Filters

All designs were filtered using 4 criteria (applied across all 3 diffusion samples):

| Criterion | Threshold | Initial Pass Rate | Refinement Pass Rate |
|-----------|-----------|-------------------|---------------------|
| Complex RMSD | < 4.0 A | 0.46% | 10.98% |
| ipTM | > 0.75 | 0.87% | 9.88% |
| N-C distance | < 6.0 A | 36.40% | 56.46% |
| Internal RMSD | <= 1.5 A | 57.91% | 73.68% |
| **All combined** | — | **0.07%** | **3.08%** |

## Top Candidates

### High Confidence (ipSAE > 0.7)

| Rank | Design ID | Backbone | Method | ipSAE | ipTM | cRMSD (A) | pDockQ |
|------|-----------|----------|--------|-------|------|-----------|--------|
| 1 | loop80_b2_13010_protmpnn_b76_d95 | loop80_b2_13010 | ProteinMPNN | **0.745** | 0.886 | 3.34 | 0.285 |
| 2 | loop80_b2_14368_protmpnn_b0_d58 | loop80_b2_14368 | ProteinMPNN | **0.727** | 0.891 | 3.86 | 0.349 |
| 3 | loop80_b2_13010_protmpnn_b15_d96 | loop80_b2_13010 | ProteinMPNN | **0.705** | 0.881 | 3.55 | 0.206 |

### Moderate Confidence (ipSAE 0.6-0.7)

| Rank | Design ID | Backbone | Method | ipSAE | ipTM | cRMSD (A) | pDockQ |
|------|-----------|----------|--------|-------|------|-----------|--------|
| 4 | loop80_b2_14368_protmpnn_b15_d47 | loop80_b2_14368 | ProteinMPNN | 0.681 | 0.890 | 2.52 | 0.297 |
| 5 | loop80_b2_14368_solmpnn_b97_d93 | loop80_b2_14368 | SolubleMPNN | 0.674 | 0.864 | 2.66 | 0.288 |
| 6 | loop80_b2_14368_solmpnn_b85_d91 | loop80_b2_14368 | SolubleMPNN | 0.673 | 0.876 | 2.27 | 0.310 |
| 7 | loop80_b2_14368_protmpnn_b58_d41 | loop80_b2_14368 | ProteinMPNN | 0.669 | 0.874 | 2.67 | 0.340 |
| 8 | loop80_b2_14368_solmpnn_b24_d79 | loop80_b2_14368 | SolubleMPNN | 0.646 | 0.866 | 2.83 | 0.285 |
| 9 | loop80_b2_14368_protmpnn_b90_d3 | loop80_b2_14368 | ProteinMPNN | 0.642 | 0.866 | 2.25 | 0.331 |
| 10 | loop80_b2_14368_solmpnn_b7_d12 | loop80_b2_14368 | SolubleMPNN | 0.639 | 0.869 | 2.11 | 0.322 |

## Backbone Performance

| Backbone | Initial Pass | Refinement Pass | Best ipSAE | Best ipTM | Notes |
|----------|-------------|-----------------|------------|-----------|-------|
| loop80_b2_14368 | 3/30 (10.0%) | 82/1000 (8.2%) | 0.727 | 0.891 | Top performer: 7 of top 10 designs |
| loop80_b2_13010 | 1/30 (3.3%) | 14/1000 (1.4%) | **0.745** | 0.886 | Highest ipSAE overall |
| loop80_b2_06204 | 3/30 (10.0%) | 34/1000 (3.4%) | 0.571 | 0.870 | Strong initial but moderate ipSAE |
| loop80_b1_17434 | 1/30 (3.3%) | 24/1000 (2.4%) | 0.553 | 0.853 | Consistent moderate performer |
| loop80_b4_19426 | 1/30 (3.3%) | 0/1000 (0.0%) | — | — | Failed in refinement |

## MPNN Method Contribution

Among 154 passing refinement designs:
- **ProteinMPNN**: 117 (76.0%) — dominant, produced all top 3 ipSAE designs
- **SolubleMPNN**: 37 (24.0%) — contributed 3 of top 10
- **Enhanced MPNN**: 0 (0%) — did not contribute to passing designs in refinement

## Key Data Files

| File | Description |
|------|-------------|
| `Length_80/all_metrics.csv` | Initial screen: 12,570 rows x 49 columns |
| `Length_80/all_confidence_metrics.csv` | Initial screen Boltz-2 confidence metrics |
| `Length_80/passing_3/filter_results.csv` | 5 passing backbones from initial screen |
| `Length_80/refinement_refolding/all_metrics.csv` | Refinement: 5,000 rows x 32 columns |
| `Length_80/refinement_refolding/all_confidence_metrics.csv` | Refinement Boltz-2 metrics |
| `Length_80/refinement_refolding/ipsae_results.csv` | ipSAE scores for 154 passing designs |
| `Length_80/refinement_refolding/mpnn_scores.csv` | 5,000 selected MPNN sequences |
| `Length_80/refinement_refolding/boltz_outputs/predictions/` | 5,000 Boltz-2 predictions |
| `Length_80/passing_3/backbone_*.cif` | 5 backbone scaffold CIF files |
| `Length_80/refinement_scores/mpnn_outputs/` | 150,000 MPNN-designed FASTA files |

## Methodology Notes

- **Backbone generation**: BoltzGen with cyclic constraints, 80aa loop length
- **Backbone filtering**: 3-stage filter (terminal SS, cyclization orientation, solvent exposure)
- **Inverse folding**: 3 MPNN variants (ProteinMPNN, SolubleMPNN, Enhanced MPNN via ResiDPO)
- **Refolding**: Boltz-2 independent structure prediction with 3 diffusion samples, no MSA, template on target chain only
- **Chain convention**: Backbone CIFs: A=binder, B=target; Refolded CIFs: A=target, B=binder
- **Refinement selection**: Top 1,000/backbone by sequence recovery (NLL scoring unavailable via Foundry CLI); per REFINEMENT_STEP.md, NLL does not predict binding within a scaffold
- **ipSAE**: Computed on all 3 diffusion models per design, median reported; PAE cutoff=10, distance cutoff=10

## Compute Costs

| Step | Instance Type | Duration | Approx. Cost |
|------|--------------|----------|-------------- |
| Backbone Generation | BoltzGen (3x instances) | ~4 hours | ~$3 |
| Initial Refolding | Boltz (3x 4-8 GPU) | ~3 hours | ~$5 |
| Refinement MPNN | Foundry (1x RTX 3090) | ~2 hours | ~$0.30 |
| Refinement Refolding | Boltz (3x 4-6 GPU) | ~1.5 hours | ~$3 |
| **Total** | | | **~$11** |
