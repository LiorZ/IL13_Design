#!/bin/bash
# Run 3 MPNN variants on all passing backbones
# Each model: 10 sequences per backbone, noise 0.15, chain B fixed (IL-13 target)
#
# Models:
#   1. ProteinMPNN   (protein_mpnn, legacy weights)
#   2. SolubleMPNN   (protein_mpnn, legacy weights)
#   3. Enhanced MPNN (ligand_mpnn, legacy weights)
#
# Output naming: {backbone_id}_{algorithm}_{seqN}.fa / .cif

set -euo pipefail

BACKBONE_DIR="/workspace/backbones"
OUTPUT_DIR="/workspace/mpnn_outputs"
mkdir -p "$OUTPUT_DIR"

# Checkpoint paths
PROTEINMPNN_CKPT="/root/.foundry/checkpoints/proteinmpnn_v_48_020.pt"
SOLUBLEMPNN_CKPT="/root/.foundry/checkpoints/solublempnn_v_48_020.pt"
ENHANCED_CKPT="/workspace/checkpoints/enhanced_mpnn_step_80000.pt"

# Common parameters
NOISE=0.15
N_BATCHES=10
TEMPERATURE=0.1

# Build fixed residues string: A1 (leading Cys) + all of chain B (IL-13 target)
# Note: BoltzGen CIF uses residues 1-N for chain B; verify with:
#   grep "^ATOM" <backbone.cif> | awk '$4=="CA" && $7=="B" {print $9}' | sort -n | tail -1
FIXED_RES="A1"
for i in $(seq 1 101); do
    FIXED_RES="$FIXED_RES,B$i"
done

# Model configs: name model_type checkpoint
declare -a MODELS=(
    "proteinmpnn|protein_mpnn|${PROTEINMPNN_CKPT}"
    "solublempnn|protein_mpnn|${SOLUBLEMPNN_CKPT}"
    "enhanced|ligand_mpnn|${ENHANCED_CKPT}"
)

# Get all backbone CIFs (exclude the target IL13_AF3.cif)
BACKBONES=($(ls "$BACKBONE_DIR"/design_*.cif 2>/dev/null | sort))
TOTAL=${#BACKBONES[@]}
echo "Found $TOTAL backbones to process"
echo "Running 3 MPNN models x $N_BATCHES sequences each = $(( TOTAL * 3 * N_BATCHES )) total sequences"
echo ""

for model_config in "${MODELS[@]}"; do
    IFS='|' read -r MODEL_NAME MODEL_TYPE CKPT <<< "$model_config"

    MODEL_OUT="$OUTPUT_DIR/$MODEL_NAME"
    mkdir -p "$MODEL_OUT"

    echo "=========================================="
    echo "Running $MODEL_NAME ($MODEL_TYPE)"
    echo "Checkpoint: $CKPT"
    echo "Output: $MODEL_OUT"
    echo "=========================================="

    COUNT=0
    for backbone in "${BACKBONES[@]}"; do
        COUNT=$((COUNT + 1))
        BASENAME=$(basename "$backbone" .cif)

        echo "[$COUNT/$TOTAL] $MODEL_NAME: $BASENAME"

        mpnn \
            --model_type "$MODEL_TYPE" \
            --checkpoint_path "$CKPT" \
            --is_legacy_weights True \
            --structure_path "$backbone" \
            --out_directory "$MODEL_OUT" \
            --fixed_residues "$FIXED_RES" \
            --omit '["CYS"]' \
            --number_of_batches "$N_BATCHES" \
            --temperature "$TEMPERATURE" \
            --structure_noise "$NOISE" \
            2>&1 | grep -v "Environment variable\|set it in\|add the line\|write it to" || true
    done

    echo ""
    echo "$MODEL_NAME complete: $(ls "$MODEL_OUT"/*.fa 2>/dev/null | wc -l) FASTA files generated"
    echo ""
done

echo "=========================================="
echo "ALL MODELS COMPLETE"
echo "=========================================="
echo ""

# Summary
for model_config in "${MODELS[@]}"; do
    IFS='|' read -r MODEL_NAME MODEL_TYPE CKPT <<< "$model_config"
    FA_COUNT=$(ls "$OUTPUT_DIR/$MODEL_NAME"/*.fa 2>/dev/null | wc -l)
    CIF_COUNT=$(ls "$OUTPUT_DIR/$MODEL_NAME"/*.cif 2>/dev/null | wc -l)
    echo "$MODEL_NAME: $FA_COUNT FASTA files, $CIF_COUNT CIF structures"
done
