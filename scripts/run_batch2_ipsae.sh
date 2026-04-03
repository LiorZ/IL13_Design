#!/bin/bash
# Run ipSAE on batch2 candidate designs
# Usage: bash run_batch2_ipsae.sh

PREDICTIONS_DIR="/root/boltz_outputs/boltz_results_boltz_inputs/predictions"
IPSAE_SCRIPT="/root/ipsae.py"
CANDIDATES="/root/ipsae_candidates.txt"
OUTPUT_CSV="/root/batch2_ipsae_results.csv"
NUM_MODELS=3
PAE_CUTOFF=10
DIST_CUTOFF=10

# Write CSV header
echo "design_id,ipSAE,ipSAE_d0chn,ipSAE_d0dom,ipTM_af,ipTM_d0chn,pDockQ,pDockQ2,LIS,ipSAE_model_0,ipSAE_model_1,ipSAE_model_2" > "$OUTPUT_CSV"

TOTAL=$(wc -l < "$CANDIDATES")
COUNT=0
SCORED=0
FAILED=0

while read -r DESIGN_ID; do
    COUNT=$((COUNT + 1))

    DDIR="$PREDICTIONS_DIR/$DESIGN_ID"
    if [ ! -d "$DDIR" ]; then
        echo "SKIP: $DESIGN_ID (dir not found)"
        FAILED=$((FAILED + 1))
        continue
    fi

    # Run ipSAE on each model
    MODEL_IPSAE=()
    ALL_METRICS=()
    for MODEL_IDX in 0 1 2; do
        PAE_FILE="$DDIR/pae_${DESIGN_ID}_model_${MODEL_IDX}.npz"
        CIF_FILE="$DDIR/${DESIGN_ID}_model_${MODEL_IDX}.cif"

        if [ ! -f "$PAE_FILE" ] || [ ! -f "$CIF_FILE" ]; then
            MODEL_IPSAE+=("")
            continue
        fi

        # Run ipsae.py
        python3 "$IPSAE_SCRIPT" "$PAE_FILE" "$CIF_FILE" "$PAE_CUTOFF" "$DIST_CUTOFF" 2>/dev/null

        # Parse output
        OUTPUT_FILE="$DDIR/${DESIGN_ID}_model_${MODEL_IDX}_${PAE_CUTOFF}_${DIST_CUTOFF}.txt"
        if [ -f "$OUTPUT_FILE" ]; then
            # Extract "max" row metrics
            METRICS=$(python3 -c "
import sys
lines = open('$OUTPUT_FILE').readlines()
header = None
for i, line in enumerate(lines):
    if line.strip().startswith('Chn1'):
        header = line.strip().split()
        for j in range(i+1, len(lines)):
            parts = lines[j].strip().split()
            if len(parts) == len(header):
                row = dict(zip(header, parts))
                if row.get('Type') == 'max':
                    print(row.get('ipSAE',''),row.get('ipSAE_d0chn',''),row.get('ipSAE_d0dom',''),row.get('ipTM_af',''),row.get('ipTM_d0chn',''),row.get('pDockQ',''),row.get('pDockQ2',''),row.get('LIS',''), sep=',')
                    sys.exit(0)
print(',,,,,,,,')
" 2>/dev/null)
            MODEL_IPSAE+=("$(echo "$METRICS" | cut -d, -f1)")
            if [ ${#ALL_METRICS[@]} -eq 0 ]; then
                ALL_METRICS=("$METRICS")
            else
                ALL_METRICS+=("$METRICS")
            fi
        else
            MODEL_IPSAE+=("")
        fi
    done

    # Compute median of valid ipSAE values across models
    if [ ${#ALL_METRICS[@]} -gt 0 ]; then
        MEDIAN_LINE=$(python3 -c "
import numpy as np
metrics_lines = '''$(printf '%s\n' "${ALL_METRICS[@]}")'''.strip().split('\n')
all_vals = []
for line in metrics_lines:
    parts = line.split(',')
    if len(parts) >= 8 and parts[0]:
        all_vals.append([float(x) if x else float('nan') for x in parts])
if all_vals:
    arr = np.array(all_vals)
    medians = np.nanmedian(arr, axis=0)
    print(','.join([f'{v:.6f}' for v in medians]))
else:
    print(',,,,,,,,')
" 2>/dev/null)
        echo "${DESIGN_ID},${MEDIAN_LINE},${MODEL_IPSAE[0]},${MODEL_IPSAE[1]},${MODEL_IPSAE[2]}" >> "$OUTPUT_CSV"
        SCORED=$((SCORED + 1))
    else
        echo "${DESIGN_ID},,,,,,,,,,," >> "$OUTPUT_CSV"
        FAILED=$((FAILED + 1))
    fi

    if [ $((COUNT % 50)) -eq 0 ]; then
        echo "Progress: $COUNT/$TOTAL (scored=$SCORED, failed=$FAILED)"
    fi
done < "$CANDIDATES"

echo ""
echo "Done: $SCORED scored, $FAILED failed out of $TOTAL"
echo "Results saved to $OUTPUT_CSV"
