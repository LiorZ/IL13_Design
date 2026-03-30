 boltzgen run il13_cyclic.yaml \
     --output output/il13_cyclic \
     --cache /cache \
     --protocol protein-anything \
     --num_designs 100000 \
     --inverse_fold_num_sequences 10 \
     --inverse_fold_avoid "C" \
     --budget 100 \
     --refolding_rmsd_threshold 2.5 \
     --additional_filters \
       "bb_target_aligned_rmsd_design<4" \
       "design_to_target_iptm>0.5" \
     --config backbone_filtering \
       orientation_enabled=true \
       sasa_enabled=true \
       terminal_ss_enabled=true \
     --config filtering \
       filter_cysteine=true \
       peptide_type=cyclic \
     --config analysis \
       liability_analysis=true \
       liability_peptide_type=cyclic \
       compute_lddts=true \
       --devices 8 
