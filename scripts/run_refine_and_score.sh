#!/bin/bash
# Refinement: Generate 10,000 sequences per backbone per model, then score
# each method's sequences with that method's checkpoint (model-matched NLL).
#
# Phase 1: MPNN sequence generation (100 batches × 100 per batch = 10,000 per model)
# Phase 2: NLL scoring — each model scores its own sequences
#
# Models:
#   1. ProteinMPNN   (protein_mpnn)  → scored by proteinmpnn_v_48_020.pt
#   2. SolubleMPNN   (protein_mpnn)  → scored by solublempnn_v_48_020.pt
#   3. Enhanced MPNN (ligand_mpnn)   → scored by enhanced_mpnn_step_80000.pt
#
# Usage:
#   Adjust BACKBONE_DIR, FIXED_RES, and checkpoint paths as needed, then:
#   source /venv/main/bin/activate && bash run_refine_and_score.sh

set -euo pipefail

BACKBONE_DIR="/workspace/backbones"
OUTPUT_DIR="/workspace/mpnn_outputs"
SCORE_DIR="/workspace/scores"
mkdir -p "$OUTPUT_DIR" "$SCORE_DIR"

# Checkpoint paths
PROTEINMPNN_CKPT="/root/.foundry/checkpoints/proteinmpnn_v_48_020.pt"
SOLUBLEMPNN_CKPT="/root/.foundry/checkpoints/solublempnn_v_48_020.pt"
ENHANCED_CKPT="/workspace/checkpoints/enhanced_mpnn_step_80000.pt"

# Refinement parameters (10,000 sequences per backbone per model)
NOISE=0.15
BATCH_SIZE=100
N_BATCHES=100
TEMPERATURE=0.1

# Build fixed residues string for original backbone CIFs:
# Chain A = binder, Chain B = target (IL-13, residues 7-107)
# Fix A1 (leading Cys for cyclic) + all of chain B (target)
FIXED_RES="A1"
for i in $(seq 7 107); do
    FIXED_RES="$FIXED_RES,B$i"
done

# Model configs: name|model_type|checkpoint
declare -a MODELS=(
    "proteinmpnn|protein_mpnn|${PROTEINMPNN_CKPT}"
    "solublempnn|protein_mpnn|${SOLUBLEMPNN_CKPT}"
    "enhanced|ligand_mpnn|${ENHANCED_CKPT}"
)

# Get all backbone CIFs (exclude the target IL13_AF3.cif)
BACKBONES=($(ls "$BACKBONE_DIR"/*.cif 2>/dev/null | grep -v "IL13_AF3" | sort))
TOTAL=${#BACKBONES[@]}
echo "Found $TOTAL backbones to process"
echo "Generating $BATCH_SIZE x $N_BATCHES = $((BATCH_SIZE * N_BATCHES)) seqs per backbone per model"
echo ""

# ============================================================
# Phase 1: MPNN Sequence Generation
# ============================================================
echo "=========================================="
echo "PHASE 1: SEQUENCE GENERATION"
echo "=========================================="

for model_config in "${MODELS[@]}"; do
    IFS='|' read -r MODEL_NAME MODEL_TYPE CKPT <<< "$model_config"

    MODEL_OUT="$OUTPUT_DIR/$MODEL_NAME"
    mkdir -p "$MODEL_OUT"

    echo "=========================================="
    echo "Generating with $MODEL_NAME ($MODEL_TYPE)"
    echo "Checkpoint: $CKPT"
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
            --batch_size "$BATCH_SIZE" \
            --number_of_batches "$N_BATCHES" \
            --temperature "$TEMPERATURE" \
            --structure_noise "$NOISE" \
            2>&1 | grep -v "Environment variable\|set it in\|add the line\|write it to" || true
    done

    echo "$MODEL_NAME generation complete: $(ls "$MODEL_OUT"/*.fa 2>/dev/null | wc -l) FASTA files"
    echo ""
done

echo ""
echo "=========================================="
echo "PHASE 1 COMPLETE — ALL MODELS GENERATED"
echo "=========================================="
echo ""

# ============================================================
# Phase 2: Model-Matched NLL Scoring
# ============================================================
echo "=========================================="
echo "PHASE 2: MODEL-MATCHED NLL SCORING"
echo "=========================================="
echo "Each method's sequences scored by the same model that generated them."
echo ""

for model_config in "${MODELS[@]}"; do
    IFS='|' read -r MODEL_NAME MODEL_TYPE CKPT <<< "$model_config"

    MODEL_OUT="$OUTPUT_DIR/$MODEL_NAME"
    MODEL_SCORES="$SCORE_DIR/$MODEL_NAME"
    mkdir -p "$MODEL_SCORES"

    echo "=========================================="
    echo "Scoring $MODEL_NAME sequences with $MODEL_NAME checkpoint"
    echo "Checkpoint: $CKPT"
    echo "=========================================="

    COUNT=0
    for backbone in "${BACKBONES[@]}"; do
        COUNT=$((COUNT + 1))
        BASENAME=$(basename "$backbone" .cif)
        FASTA="$MODEL_OUT/${BASENAME}.fa"

        if [ ! -f "$FASTA" ]; then
            echo "[$COUNT/$TOTAL] SKIP (no FASTA): $BASENAME"
            continue
        fi

        echo "[$COUNT/$TOTAL] Scoring $MODEL_NAME: $BASENAME"

        python /workspace/score_sequences.py \
            --backbone "$backbone" \
            --fasta "$FASTA" \
            --output "$MODEL_SCORES/${BASENAME}_scores.csv" \
            --checkpoint "$CKPT" \
            --model-type "$MODEL_TYPE" \
            --design-chain A \
            --batch-size "$BATCH_SIZE"
    done

    echo "$MODEL_NAME scoring complete: $(ls "$MODEL_SCORES"/*_scores.csv 2>/dev/null | wc -l) score files"
    echo ""
done

echo ""
echo "=========================================="
echo "ALL PHASES COMPLETE"
echo "=========================================="
echo ""

# Summary
for model_config in "${MODELS[@]}"; do
    IFS='|' read -r MODEL_NAME MODEL_TYPE CKPT <<< "$model_config"
    FA_COUNT=$(ls "$OUTPUT_DIR/$MODEL_NAME"/*.fa 2>/dev/null | wc -l)
    SCORE_COUNT=$(ls "$SCORE_DIR/$MODEL_NAME"/*_scores.csv 2>/dev/null | wc -l)
    echo "$MODEL_NAME: $FA_COUNT FASTA files, $SCORE_COUNT score files"
done
