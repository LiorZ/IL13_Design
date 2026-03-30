This repository is a computational protein design project for a IL13 mini protein binder. 
The goal is to develop a mini protein that would bind IL-13 and inhibit it's interaction with IL13-R1 and prevent the recruitment of IL-4R.
The primary indication we would like to develop this binder for is Eosinophilic Esophagitis (EoE)
The binder should be thermally stable and pH stable. 

## Infrastructure
The infrastructure you should use is vastai (Vast.AI) to run GPU related tasks.
Use the vastai skill you have installed for this purpose

There are dedicated images to the protein design tools that we work with:

| Image | Template Hash | Application | GPUs recommended | Min GPU VRAM | Usage Example |
| :---- | :---- | :---- | :---- | :---- | :---- |
| liorz/boltz-vast-ai  | ce916495043672537e916510649cd912 | Boltz | 3090,4090 | 16 Gb | boltz predict \<yaml dir\> \--diffusion\_samples N \--devices N\_GPUs  |
| liorz/boltzgen-vast-ai:cuda-12.4.1 | be73827f43f3afcf7d82922601da55dd | BoltzGen | 3090,4090 | 24 Gb | boltzgen run example/vanilla\_protein/1g13prot.yaml \\   \--output workbench/test\_run \\   \--protocol protein-anything \\   \--num\_designs 10 \\   \--budget 2 \# \--num\_designs is the number of intermediate designs. In practice you will want between 10,000 \- 60,000 \# \--budget is how many designs should be in the final diversity optimized set  |
| liorz/mosaic | 0c448569c1d9937d061d0243fa0ab7ed | Mosaic | RTX PRO 6000 WS | 48 Gb |  |
| Foundry | 60b96e98f7f54c103e01b73ce9bb3055 | ProteinMPNN, SolubleMPNN, Enhanced MPNN (inverse folding) | 3090,4090 | 24 Gb | source /venv/main/bin/activate && uv pip install "rc-foundry[all]" && foundry install proteinmpnn && foundry install solublempnn. Enhanced MPNN (finetuned LigandMPNN via ResiDPO) requires manual upload: scp models/enhanced\_mpnn\_step\_80000.pt to /workspace/checkpoints/ on the instance. It uses model\_type `ligand_mpnn` with \--is\_legacy\_weights True. |


### Notes:

    - For the purpose of this project, all code should run with the environment set up at the .venv folder (uv mediated)
    - If an instance takes more than 15 minutes to load, destroy it and launch a new, different one
    - When writing code never hard code indices, chains, amino acid sequences or anything that might create bugs if any of the components slightly change. Rather, enable each of those to be passed via the CLI

## Design and Analysis Steps

This folder contains several files that describe in detail each of the steps involved in the design and analysis of IL13 protein binders. Those files can be found in the ClaudeFiles directory:
- `ClaudeFiles/BACKBONE_FILTER.md` — Filtering BoltzGen-generated cyclic backbone scaffolds using three sequential structural filters (terminal SS, cyclization orientation, solvent exposure) to identify candidates for downstream sequence design.
- `ClaudeFiles/MPNN_STEP.md` — Running inverse folding (ProteinMPNN, SolubleMPNN, Enhanced MPNN) on passing scaffolds via Vast.ai, and generating Boltz-2 refolding YAML inputs from the designed sequences.
- `ClaudeFiles/REFOLDING.md` — Running Boltz-2 independent structure predictions on Vast.ai to produce confidence metrics (ipTM, pLDDT, PAE) that assess genuine binding signal for each designed binder-target complex.
- `ClaudeFiles/IPSAE_FILTER.md` — Extracting confidence metrics and RMSD from Boltz-2 outputs, scoring top candidates with ipSAE, compiling a master metrics CSV, and applying tiered filtering to select the best binder candidates.


### Transitioning between design steps

Each of the steps should be ran on a dedicated instance according to its requirements as noted in the table above. On some occasions, there would be more than one instance handling the job, in case there is a need to break down a job to multiple sub jobs. Claude should monitor those jobs on a consistent basis (~10-30 minutes intervals) until the job(s) finishes. 
Once a job is finished, Claude should perform the following steps:
1. tar-gzip the file(s) generated during the run
2. download them to the project designated folder
3. Extract them in accordance with the need for the next steps.

Note that for space efficiency purposes, once an analysis was made on the files (mainly cif files) they should be gzipped.

### Typical project flow

A typical project flow follows the following stages:
1. Backbone Generation — see `ClaudeFiles/BOLTZGEN_BACKBONE.md`
2. Backbone Filtering — see `ClaudeFiles/BACKBONE_FILTER.md`
3. MPNN design of passing backbones — see `ClaudeFiles/MPNN_STEP.md`
4. Refolding with boltz — see `ClaudeFiles/REFOLDING.md`
5. Refolding analysis, picking up the optimal backbones — see `ClaudeFiles/REFOLDING_ANALYSIS.md` and `ClaudeFiles/IPSAE_FILTER.md`
6. Refinement run + Final Analysis and IPSAE calculation — see `ClaudeFiles/REFINEMENT_STEP.md`

### Summary

At the end of the analysis of the refinement step, you should write a file named SUMMARY.md with all the findings and metrics, and all the successful designs that were generated - with pointers to the data files in case further inspection will be needed.


### Important Files
    - Config and config files are usually located in config_files directory
    - target cif files - targets/IL13_AF3.cif
