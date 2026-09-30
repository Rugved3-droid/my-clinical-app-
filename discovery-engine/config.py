"""Shared configuration for Discovery Engine v0.1.

Single source of truth for paths, seeds, the experimental-unit definition,
and the protein->gene map that defines the shared feature space.

v0.1 scope: within-sample cross-modal concordance only. No foundation models,
no LLMs, no neural embeddings, no docking, no learned causal graphs.
"""
from __future__ import annotations

import os
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
OUT = ROOT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------- determinism
GLOBAL_SEED = 20250930

# ------------------------------------------------------------------- dataset
# scPerturb harmonisation of Frangieh & Izar et al. 2021 (Perturb-CITE-seq).
# RNA and protein are measured on the SAME physical cell (CITE-seq), which is
# the Stage 0 hard requirement. Provenance is recorded for Stage 7.
PRIMARY = {
    "name": "FrangiehIzar2021",
    "rna_h5ad": DATA / "FrangiehIzar2021_RNA.h5ad",
    "protein_h5ad": DATA / "FrangiehIzar2021_protein.h5ad",
    "source_registry_id": "zenodo:13350497/scPerturb",
    "upstream_deposit": "SCP1064 (Broad Single Cell Portal)",
    "upstream_study": "Frangieh CJ, Izar B, et al. Nat Genet 2021;53:332-341",
}

# --------------------------------------------------- obs column canonical map
# scPerturb column names are not self-describing; alias them explicitly so the
# rest of the codebase never guesses.
OBS = {
    "perturbation": "perturbation",      # 248 targeting genes + 'control'
    "condition": "perturbation_2",       # Control / Co-culture / IFNgamma
    "guide": "sgRNA",                    # single guide id (MOI==1 cells only)
    "moi": "MOI",
    "ncounts": "ncounts",
}

CONTROL_LABEL = "control"

# The experimental unit. Cells are NOT replicates: every cell sharing a guide
# shares one transduction/expansion history. A distinct sgRNA is an
# independent reagent, so the unit is one guide within one condition.
UNIT_KEYS = ("perturbation", "condition", "guide")

# Only MOI==1 cells give unambiguous single-perturbation attribution.
REQUIRE_MOI = 1

# ------------------------------------------------- shared feature space (A<->B)
# Each surface protein in the panel mapped to the gene(s) encoding it.
# HLA_A is a pan-class-I (HLA-A/B/C) antibody, so it maps to three genes and is
# flagged ambiguous; it is excluded from the shared space by default because a
# one-to-one RNA<->protein correspondence does not exist for it.
PROTEIN_TO_GENE = {
    "CD117": ["KIT"],
    "CD119": ["IFNGR1"],
    "CD140a": ["PDGFRA"],
    "CD140b": ["PDGFRB"],
    "CD172a": ["SIRPA"],
    "CD184": ["CXCR4"],
    "CD202b": ["TEK"],
    "CD274": ["CD274"],
    "CD29": ["ITGB1"],
    "CD309": ["KDR"],
    "CD44": ["CD44"],
    "CD47": ["CD47"],
    "CD49f": ["ITGA6"],
    "CD58": ["CD58"],
    "CD59": ["CD59"],
    "CD61": ["ITGB3"],
    "CD9": ["CD9"],
    "CD279": ["PDCD1"],
    "HLA_E": ["HLA-E"],
    "HLA_A": ["HLA-A", "HLA-B", "HLA-C"],   # ambiguous, excluded by default
}

AMBIGUOUS_PROTEINS = {"HLA_A"}

ISOTYPE_PROTEINS = ["Rat_IgG2a", "Mouse_IgG1", "Mouse_IgG2a", "Mouse_IgG2b"]

# ---------------------------------------------------------------- QC cutoffs
# A protein/gene pair only carries an RNA->protein relationship if the
# transcript is actually detected. Mean log1p(CPM-10k) RNA across units must
# reach this value. 0.1 sits inside a wide natural gap in the real data
# (unexpressed features cluster at 0.000-0.028, expressed at 0.151-1.838).
EXPRESSION_MIN = 0.1

# ------------------------------------------------------------ pre-registration
FDR_Q = 0.05
MULTIPLE_TESTING = "benjamini-hochberg"
N_PERMUTATIONS = 1000

# Minimum cells required for a unit to be retained.
MIN_CELLS_PER_UNIT = 10
# Minimum independent units a perturbation must have to be scored.
MIN_UNITS_PER_PERTURBATION = 3

# Power: an effect counts as "detectable" only at >=80% recovery at q < FDR_Q.
POWER_TARGET = 0.80
POWER_EFFECTS = (0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0)


def seeded(offset: int = 0) -> int:
    """Derive a stage-specific seed from the global seed."""
    return GLOBAL_SEED + offset
