# Discovery Engine v0.1

A scientific instrument for finding **violations of reproducible expectations**:

```
residual = observed − expected
```

v0.1 implements exactly one class of expectation: **within-sample cross-modal
concordance**. A single perturbation is measured two ways *in the same physical
cell*, and we ask which perturbations violate the empirical relationship between
those two measurements more than chance allows.

The instrument's most important property is that it must be able to conclude
**"no reproducible unexplained signal"** and stop.

## Status: halted at Stage 0 for human review

Stage 0 ran against the real deposit and returned **STOP**. See
[`stage0_dataset_audit.md`](stage0_dataset_audit.md).

Summary: Perturb-CITE-seq (Frangieh & Izar 2021) clears every *structural*
requirement — RNA and surface protein are measured in the same droplet, the
experimental unit is well defined (3 guides × 3 conditions = 9 independent units
per perturbation), there are 74 non-targeting control guides, and the instrument
recovers known biology (8/9 self-knockouts move both modalities down). But the
pooled global RNA→protein expectation explains **R² ≈ 0.02** of the variance, so
there is almost nothing for a residual to violate. The measured detection floor
is **8–16σ against a requirement of 1σ**. Per spec the threshold is not
loosened.

Stages 1–8 are deliberately **not built**. The order of work halts at Stage 0
until a reviewer either accepts the STOP or designates a dataset that clears the
power check.

## Hard exclusions

v0.1 does not import, call, or depend on: foundation/virtual-cell models, any
LLM in the analysis path, neural embeddings as a measurement or confirmatory
modality, docking/structure/generative-design tools, or learned causal graphs.
Neural embeddings are transformations, not independent biological information.

## Layout

| File | Purpose |
|---|---|
| `config.py` | Paths, seeds, unit definition, protein↔gene map, QC cutoffs |
| `io_h5.py` | Memory-frugal h5ad readers (CSC column extraction) |
| `fetch_data.py` | Downloads the primary dataset from Zenodo |
| `stage0_audit.py` | Dataset inspection + power check → `stage0_dataset_audit.md` |

Modules for stages 1–8 (`ingest.py`, `expectation.py`, `null.py`, `spikein.py`,
`prereg.py`, `blinding.py`, `replicate.py`, `verdict.py`) are specified but not
written, because Stage 0 halts first.

## Reproducing the audit

```bash
python3 -m venv .venv && . .venv/bin/activate
pip install -r requirements.txt
python fetch_data.py      # ~1.5 GB from Zenodo, CC-BY-4.0
python stage0_audit.py    # ~12 s; --quick for a faster pass
```

Every stage takes an explicit seed (`--seed`, default `config.GLOBAL_SEED`) and
logs it to the output. The audit never materialises the 218k × 23.7k RNA matrix:
it reads only the shared-feature columns straight out of the CSC arrays, so peak
memory stays well under the 12 GB budget.

## Engineering constraints

~12 GB RAM, GPU optional and unused. Pseudobulk / unit-collapsed matrices
throughout, never full single-cell in memory. Python + numpy/scipy/pandas/
statsmodels/anndata/h5py, pinned in `requirements.txt`.
