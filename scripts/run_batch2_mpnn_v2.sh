#!/bin/bash
# MPNN generation (10k seqs × 3 methods) for 16 remaining backbones
# Using vanilla LigandMPNN syntax (not Foundry-modified)

set -e

BACKBONE_DIR="/workspace/backbones"
OUTPUT_DIR="/workspace/mpnn_outputs"

PROTEINMPNN_CKPT="/root/.foundry/checkpoints/proteinmpnn_v_48_020.pt"
SOLUBLEMPNN_CKPT="/root/.foundry/checkpoints/solublempnn_v_48_020.pt"
ENHANCED_CKPT="/workspace/checkpoints/enhanced_mpnn_step_80000.pt"

# Fixed residues: A1 (binder leading Cys) + all of chain B (target, up to residue 107)
FIXED_RES="A1"
for i in $(seq 1 110); do
    FIXED_RES="${FIXED_RES} B${i}"
done

mkdir -p ${OUTPUT_DIR}/{proteinmpnn,solublempnn,enhanced}

for CIF in ${BACKBONE_DIR}/design_*.cif; do
    BASENAME=$(basename "$CIF" .cif)
    echo "========================================"
    echo "Processing backbone: ${BASENAME} at $(date)"
    echo "========================================"

    # ProteinMPNN
    FA="${OUTPUT_DIR}/proteinmpnn/${BASENAME}.fa"
    if [ -f "$FA" ] && [ -s "$FA" ]; then
        echo "  [proteinmpnn] ${BASENAME}.fa exists, skipping"
    else
        echo "  [proteinmpnn] Generating 10,000 sequences..."
        cd /workspace/LigandMPNN
        python run.py \
            --pdb_path "$CIF" \
            --out_folder "${OUTPUT_DIR}/proteinmpnn/tmp_${BASENAME}" \
            --model_type protein_mpnn \
            --checkpoint_protein_mpnn "$PROTEINMPNN_CKPT" \
            --batch_size 100 \
            --number_of_batches 100 \
            --temperature 0.1 \
            --fixed_residues "$FIXED_RES" \
            --seed 37
        # Move FA to flat location (vanilla names it <basename>.cif.fa)
        mv "${OUTPUT_DIR}/proteinmpnn/tmp_${BASENAME}/seqs/${BASENAME}.cif.fa" "$FA" 2>/dev/null || true
        rm -rf "${OUTPUT_DIR}/proteinmpnn/tmp_${BASENAME}" 2>/dev/null
        echo "  [proteinmpnn] Done — $(grep -c '^>' "$FA" 2>/dev/null || echo 0) sequences"
    fi

    # SolubleMPNN
    FA="${OUTPUT_DIR}/solublempnn/${BASENAME}.fa"
    if [ -f "$FA" ] && [ -s "$FA" ]; then
        echo "  [solublempnn] ${BASENAME}.fa exists, skipping"
    else
        echo "  [solublempnn] Generating 10,000 sequences..."
        cd /workspace/LigandMPNN
        python run.py \
            --pdb_path "$CIF" \
            --out_folder "${OUTPUT_DIR}/solublempnn/tmp_${BASENAME}" \
            --model_type soluble_mpnn \
            --checkpoint_soluble_mpnn "$SOLUBLEMPNN_CKPT" \
            --batch_size 100 \
            --number_of_batches 100 \
            --temperature 0.1 \
            --fixed_residues "$FIXED_RES" \
            --seed 37
        mv "${OUTPUT_DIR}/solublempnn/tmp_${BASENAME}/seqs/${BASENAME}.cif.fa" "$FA" 2>/dev/null || true
        rm -rf "${OUTPUT_DIR}/solublempnn/tmp_${BASENAME}" 2>/dev/null
        echo "  [solublempnn] Done — $(grep -c '^>' "$FA" 2>/dev/null || echo 0) sequences"
    fi

    # Enhanced MPNN (LigandMPNN model type)
    FA="${OUTPUT_DIR}/enhanced/${BASENAME}.fa"
    if [ -f "$FA" ] && [ -s "$FA" ]; then
        echo "  [enhanced] ${BASENAME}.fa exists, skipping"
    else
        echo "  [enhanced] Generating 10,000 sequences..."
        cd /workspace/LigandMPNN
        python run.py \
            --pdb_path "$CIF" \
            --out_folder "${OUTPUT_DIR}/enhanced/tmp_${BASENAME}" \
            --model_type ligand_mpnn \
            --checkpoint_ligand_mpnn "$ENHANCED_CKPT" \
            --batch_size 100 \
            --number_of_batches 100 \
            --temperature 0.1 \
            --fixed_residues "$FIXED_RES" \
            --seed 37
        mv "${OUTPUT_DIR}/enhanced/tmp_${BASENAME}/seqs/${BASENAME}.cif.fa" "$FA" 2>/dev/null || true
        rm -rf "${OUTPUT_DIR}/enhanced/tmp_${BASENAME}" 2>/dev/null
        echo "  [enhanced] Done — $(grep -c '^>' "$FA" 2>/dev/null || echo 0) sequences"
    fi
done

echo ""
echo "========================================"
echo "MPNN GENERATION COMPLETE at $(date)"
echo "========================================"
echo "Proteinmpnn: $(ls ${OUTPUT_DIR}/proteinmpnn/*.fa 2>/dev/null | wc -l) files"
echo "Solublempnn: $(ls ${OUTPUT_DIR}/solublempnn/*.fa 2>/dev/null | wc -l) files"
echo "Enhanced:    $(ls ${OUTPUT_DIR}/enhanced/*.fa 2>/dev/null | wc -l) files"
