# SBProbMol3_1

Structure-based drug design (SBDD) research pipeline for generating ligands conditioned on protein binding pockets.

## Overview

SBProbMol3_1 combines three components:

- **Riemannian Conditional Flow Matching** for generative modeling of ligand geometry
- **Counterexample-Guided Conditional Entropic OT (CEG-CEOT)** coupling, which uses invalid structures as negative signal to sharpen the transport plan
- **Geometric Heterogeneous Graph Attention Transformer (GHAT)** for encoding protein-ligand interactions

## Data

| Role | Dataset | Notes |
|------|---------|-------|
| Training | SAIR | ~6M+ complexes with Boltz-1x predicted structures |
| Validation / Test | PLINDER | Experimental crystal structures, stratified into five difficulty tiers |

Training on synthetic structures and testing on experimental ones makes synthetic-to-experimental transfer the central evaluation question.

Counterexamples are mined from invalid SAIR structures in four pools: `CE-multi`, `CE-clash`, `CE-flatness`, `CE-energy`.

## Pipeline

Nine stages, from data curation to deployment:

1. Data curation and filtering (validity, drug-likeness, structural alerts, novelty/diversity, binding quality)
2. Multi-level deduplication (PDB ID, ligand InChIKey/Tanimoto, protein MMseqs2, pocket Foldseek)
3. Train/validation/test splitting (SAIR-OOD for fast iteration, PLINDER transfer-val)
4. Counterexample extraction
5. Oracle pre-training with contrastive objectives, calibrated on PLINDER
6. ...
9. Evaluation and deployment

## Requirements

- Python 3.x, PyTorch
- GPU recommended (developed on an RTX 5090)
- RDKit, MMseqs2, Foldseek

## Status

Research code under active development.
