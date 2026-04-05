#!/bin/bash
# Refinement MPNN: 10,000 sequences per backbone × 3 models
# Then model-matched NLL scoring
#
# Uses original BoltzGen CIFs: chain A = binder, chain B = target
# Fixed residues: A1 (leading Cys) + all of chain B (IL-13 target, residues 7-107)

set -euo pipefail

BACKBONE_DIR="/workspace/backbones"
OUTPUT_DIR="/workspace/mpnn_outputs"
SCORES_DIR="/workspace/scores"
mkdir -p "$OUTPUT_DIR" "$SCORES_DIR"

# Checkpoint paths
PROTEINMPNN_CKPT="/root/.foundry/checkpoints/proteinmpnn_v_48_020.pt"
SOLUBLEMPNN_CKPT="/root/.foundry/checkpoints/solublempnn_v_48_020.pt"
ENHANCED_CKPT="/workspace/checkpoints/enhanced_mpnn_step_80000.pt"

# Refinement parameters: 100 batches × 100 batch_size = 10,000 sequences
NOISE=0.15
N_BATCHES=100
BATCH_SIZE=100
TEMPERATURE=0.1

# Build fixed residues string: A1 (leading Cys) + all of chain B (IL-13 target, residues 7-107)
FIXED_RES="A1"
for i in $(seq 7 107); do
    FIXED_RES="$FIXED_RES,B$i"
done

# Model configs: name model_type checkpoint
declare -a MODELS=(
    "proteinmpnn|protein_mpnn|${PROTEINMPNN_CKPT}"
    "solublempnn|protein_mpnn|${SOLUBLEMPNN_CKPT}"
    "enhanced|ligand_mpnn|${ENHANCED_CKPT}"
)

# Get all backbone CIFs
BACKBONES=($(ls "$BACKBONE_DIR"/*.cif 2>/dev/null | sort))
TOTAL=${#BACKBONES[@]}
echo "Found $TOTAL backbones to process"
echo "Running 3 MPNN models x $N_BATCHES batches x $BATCH_SIZE = $(( TOTAL * 3 * N_BATCHES * BATCH_SIZE )) total sequences"
echo ""

# Phase 1: MPNN generation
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
            --number_of_batches "$N_BATCHES" \
            --batch_size "$BATCH_SIZE" \
            --temperature "$TEMPERATURE" \
            --structure_noise "$NOISE" \
            2>&1 | grep -v "Environment variable\|set it in\|add the line\|write it to" || true
    done

    echo ""
    echo "$MODEL_NAME complete: $(ls "$MODEL_OUT"/*.fa 2>/dev/null | wc -l) FASTA files generated"
    echo ""
done

echo "=========================================="
echo "Phase 1 COMPLETE: MPNN Generation"
echo "=========================================="
echo ""

# Phase 2: Model-matched NLL scoring
echo "=========================================="
echo "Phase 2: NLL Scoring"
echo "=========================================="

for backbone in "${BACKBONES[@]}"; do
    BASENAME=$(basename "$backbone" .cif)
    echo "Scoring $BASENAME..."

    # ProteinMPNN sequences -> ProteinMPNN checkpoint
    if [ -f "$OUTPUT_DIR/proteinmpnn/${BASENAME}.fa" ]; then
        echo "  proteinmpnn..."
        python /workspace/score_sequences.py \
            --backbone "$backbone" \
            --fasta "$OUTPUT_DIR/proteinmpnn/${BASENAME}.fa" \
            --output "$SCORES_DIR/proteinmpnn/${BASENAME}_scores.csv" \
            --checkpoint "$PROTEINMPNN_CKPT" \
            --model-type protein_mpnn \
            --design-chain B --batch-size 100
    fi

    # SolubleMPNN sequences -> SolubleMPNN checkpoint
    if [ -f "$OUTPUT_DIR/solublempnn/${BASENAME}.fa" ]; then
        echo "  solublempnn..."
        python /workspace/score_sequences.py \
            --backbone "$backbone" \
            --fasta "$OUTPUT_DIR/solublempnn/${BASENAME}.fa" \
            --output "$SCORES_DIR/solublempnn/${BASENAME}_scores.csv" \
            --checkpoint "$SOLUBLEMPNN_CKPT" \
            --model-type protein_mpnn \
            --design-chain B --batch-size 100
    fi

    # Enhanced MPNN sequences -> Enhanced MPNN checkpoint
    if [ -f "$OUTPUT_DIR/enhanced/${BASENAME}.fa" ]; then
        echo "  enhanced..."
        python /workspace/score_sequences.py \
            --backbone "$backbone" \
            --fasta "$OUTPUT_DIR/enhanced/${BASENAME}.fa" \
            --output "$SCORES_DIR/enhanced/${BASENAME}_scores.csv" \
            --checkpoint "$ENHANCED_CKPT" \
            --model-type ligand_mpnn \
            --design-chain B --batch-size 100
    fi
done

echo ""
echo "=========================================="
echo "ALL PHASES COMPLETE"
echo "=========================================="

# Summary
for model_config in "${MODELS[@]}"; do
    IFS='|' read -r MODEL_NAME MODEL_TYPE CKPT <<< "$model_config"
    FA_COUNT=$(ls "$OUTPUT_DIR/$MODEL_NAME"/*.fa 2>/dev/null | wc -l)
    SCORE_COUNT=$(ls "$SCORES_DIR/$MODEL_NAME"/*_scores.csv 2>/dev/null | wc -l)
    echo "$MODEL_NAME: $FA_COUNT FASTA files, $SCORE_COUNT score files"
done
