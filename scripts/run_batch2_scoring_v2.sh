#!/bin/bash
# NLL scoring for batch2 — model-matched scoring
# Uses batch_score_mpnn.py which loads LigandMPNN internals directly

set -e

BACKBONE_DIR="/workspace/backbones"
OUTPUT_DIR="/workspace/mpnn_outputs"
SCORE_DIR="/workspace/scores"
SCORE_SCRIPT="/workspace/batch_score_mpnn.py"

PROTEINMPNN_CKPT="/root/.foundry/checkpoints/proteinmpnn_v_48_020.pt"
SOLUBLEMPNN_CKPT="/root/.foundry/checkpoints/solublempnn_v_48_020.pt"
ENHANCED_CKPT="/workspace/checkpoints/enhanced_mpnn_step_80000.pt"

METHODS=("proteinmpnn" "solublempnn" "enhanced")
CKPTS=("${PROTEINMPNN_CKPT}" "${SOLUBLEMPNN_CKPT}" "${ENHANCED_CKPT}")
MODEL_TYPES=("protein_mpnn" "protein_mpnn" "ligand_mpnn")

mkdir -p ${SCORE_DIR}/{proteinmpnn,solublempnn,enhanced}

cd /workspace/LigandMPNN

for CIF in ${BACKBONE_DIR}/design_*.cif; do
    BASENAME=$(basename "$CIF" .cif)
    echo "========================================"
    echo "Scoring backbone: ${BASENAME} at $(date)"
    echo "========================================"

    for idx in 0 1 2; do
        METHOD=${METHODS[$idx]}
        CKPT=${CKPTS[$idx]}
        MTYPE=${MODEL_TYPES[$idx]}
        FA="${OUTPUT_DIR}/${METHOD}/${BASENAME}.fa"
        OUT="${SCORE_DIR}/${METHOD}/${BASENAME}_scores.csv"

        if [ -f "$OUT" ] && [ -s "$OUT" ]; then
            echo "  [${METHOD}] ${BASENAME}_scores.csv exists, skipping"
            continue
        fi

        if [ ! -f "$FA" ]; then
            echo "  [${METHOD}] No FASTA found for ${BASENAME}, skipping"
            continue
        fi

        SEQ_COUNT=$(grep -c '^>' "$FA")
        echo "  [${METHOD}] Scoring ${SEQ_COUNT} sequences..."
        python ${SCORE_SCRIPT} \
            --pdb_path "$CIF" \
            --fasta "$FA" \
            --output "$OUT" \
            --model_type "$MTYPE" \
            --checkpoint "$CKPT" \
            --chains_to_design A \
            --batch_size 64
        echo "  [${METHOD}] Done — $(wc -l < "$OUT") rows"
    done
done

echo ""
echo "========================================"
echo "NLL SCORING COMPLETE at $(date)"
echo "========================================"
for m in proteinmpnn solublempnn enhanced; do
    echo "  ${m}: $(ls ${SCORE_DIR}/${m}/*.csv 2>/dev/null | wc -l) files"
done
