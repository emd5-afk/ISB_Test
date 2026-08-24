# Deviations Ledger

This document records all known deviations between the published analysis
and this replication, along with the reason for each deviation.

---

## D-001 — HVG / clustering parameters unknown

**Stage**: 5  
**Reason**: The paper does not report the HVG method, number of PCs, number of
KNN neighbors, distance metric, UMAP random seed, or Leiden resolution.  
**Mitigation**: A grid search over plausible values is implemented; the
configuration that best matches deposited UMAP coordinates / cluster labels is
chosen and labelled `inferred`.  
**Status**: Open — awaiting author response.

## D-002 — Hashtag margin interpretation ambiguous

**Stage**: 3  
**Reason**: "highest hashtag exceeds second-highest by 5 %" could mean
percentage points, relative abundance, or a ratio threshold.  
**Mitigation**: Three interpretations are implemented in `feature_barcodes.py`;
sensitivity analysis results are reported alongside the primary reconstruction.  
**Status**: Open — awaiting author response.

## D-003 — Immunogenicity adjustment rules not specified

**Stage**: 7  
**Reason**: The paper does not specify exact tie-breaking, binning boundaries,
or adjustment rules for the four immunogenicity components.  
**Mitigation**: Three variants are implemented (`published_reconstruction`,
`unadjusted`, `sensitivity`). The published-reconstruction variant uses the
closest interpretation of the Methods text.  
**Status**: Open — awaiting author response.

## D-004 — Primer notebook has no license

**Stage**: N/A  
**Reason**: The authors' primer-design notebook
(https://github.com/rzhang101/classII_sct_primer_auto_generation) does not
currently carry a software license.  
**Mitigation**: The notebook code is not redistributed here. Authors have been
contacted to add a license.  
**Status**: Open — awaiting author response.

## D-005 — Barcode dictionaries not public

**Stage**: 3  
**Reason**: The complete hashtag and dextramer barcode dictionaries are not
publicly deposited.  
**Mitigation**: `config/features.tsv` contains placeholder entries; exact
sequences must be obtained from the authors.  
**Status**: Open — awaiting author response.
