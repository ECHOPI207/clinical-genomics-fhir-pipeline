# ADR-0003: Variant QC gates run before decision support

**Status:** accepted · 2026-12-20

## Context
A CDS alert for a Pathogenic BRCA1 variant triggers referral and cascade testing. A low-coverage false call that reaches the alert step is a patient-safety problem, not a data-quality footnote.

## Decision
Every VCF call passes explicit, versioned gates before annotation matching and CDS: FILTER = PASS, DP ≥ 20, GQ ≥ 30, VAF ≥ 0.20 (het) or ≥ 0.80 (hom). Rejected calls and their reasons are written to `data/qc_report.json`. The demo VCF includes a Pathogenic BRCA1 call seen in 9 reads at 11% VAF to show the gate holding.

## Consequences
- No alert can come from a call that failed QC, and the reason is auditable.
- Thresholds are conservative germline defaults; a lab would set them per assay and validation study.
