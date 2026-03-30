# Introduction
Boltzgen is a protein backbone generation pipeline that can be customized as needed. 
The purpose of this step is to generate as many backbones as diversified as possible with some simple geometric requirements.The input to this step is a yaml file that defines the binding epitope, the target (path to cif), length and some other constraint. 
We typically use just the first step of the algorithm - the backbone design. The rest of the steps are defined in the other files in this directory.

# A run example

```
boltzgen run <PATH_TO_YAML> \
  --output <OUTPUT_DIR>
  --protocol protein-anything \
  --steps design \
  --num_designs <N>
```

the cif files of the backbones are saved in <OUTPUT_DIR>/intermediate_designs
