#!/bin/bash
# MPNN generation (10k seqs × 3 methods) for 16 remaining backbones
# Run on Vast.ai Foundry instance

set -e

VENV="source /venv/main/bin/activate"
BACKBONE_DIR="/workspace/backbones"
OUTPUT_DIR="/workspace/mpnn_outputs"
CHECKPOINTS_DIR="/root/.foundry/checkpoints"
ENHANCED_CKPT="/workspace/checkpoints/enhanced_mpnn_step_80000.pt"

PROTEINMPNN_CKPT="${CHECKPOINTS_DIR}/proteinmpnn_v_48_020.pt"
SOLUBLEMPNN_CKPT="${CHECKPOINTS_DIR}/solublempnn_v_48_020.pt"

# Fixed residues: A1 (binder leading Cys) + all of chain B (target, 97 residues)
FIXED_RES="A1"
for i in $(seq 1 97); do
    FIXED_RES="${FIXED_RES},B${i}"
done

METHODS=("proteinmpnn" "solublempnn" "enhanced")
CKPTS=("${PROTEINMPNN_CKPT}" "${SOLUBLEMPNN_CKPT}" "${ENHANCED_CKPT}")
MODEL_TYPES=("protein_mpnn" "protein_mpnn" "ligand_mpnn")

mkdir -p ${OUTPUT_DIR}/{proteinmpnn,solublempnn,enhanced}

for CIF in ${BACKBONE_DIR}/design_*.cif; do
    BASENAME=$(basename "$CIF" .cif)
    echo "========================================"
    echo "Processing backbone: ${BASENAME}"
    echo "========================================"

    for idx in 0 1 2; do
        METHOD=${METHODS[$idx]}
        CKPT=${CKPTS[$idx]}
        MTYPE=${MODEL_TYPES[$idx]}
        OUTDIR="${OUTPUT_DIR}/${METHOD}"
        FA="${OUTDIR}/${BASENAME}.fa"

        if [ -f "$FA" ] && [ -s "$FA" ]; then
            echo "  [${METHOD}] ${BASENAME}.fa exists, skipping generation"
            continue
        fi

        echo "  [${METHOD}] Generating 10,000 sequences..."
        cd /workspace/LigandMPNN
        python run.py \
            --pdb_path "$CIF" \
            --out_folder "$OUTDIR" \
            --model_type "$MTYPE" \
            --checkpoint_path "$CKPT" \
            --is_legacy_weights True \
            --batch_size 100 \
            --number_of_batches 100 \
            --temperature 0.1 \
            --structure_noise 0.15 \
            --fixed_residues "$FIXED_RES" \
            --seed 37 \
            --write_structures False
        cd /workspace

        # Move the FA from nested output to flat location
        NESTED_FA="${OUTDIR}/seqs/${BASENAME}.fa"
        if [ -f "$NESTED_FA" ]; then
            mv "$NESTED_FA" "$FA"
            rm -rf "${OUTDIR}/seqs" "${OUTDIR}/backbones" "${OUTDIR}/assigned_pdbs" 2>/dev/null
        fi
        echo "  [${METHOD}] Done — $(grep -c '^>' "$FA" 2>/dev/null || echo 0) sequences"
    done
done

echo ""
echo "========================================"
echo "MPNN GENERATION COMPLETE"
echo "========================================"
echo "Proteinmpnn: $(ls ${OUTPUT_DIR}/proteinmpnn/*.fa 2>/dev/null | wc -l) files"
echo "Solublempnn: $(ls ${OUTPUT_DIR}/solublempnn/*.fa 2>/dev/null | wc -l) files"
echo "Enhanced:    $(ls ${OUTPUT_DIR}/enhanced/*.fa 2>/dev/null | wc -l) files"
