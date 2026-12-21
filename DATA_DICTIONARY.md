# Data dictionary — Clinical Genomics FHIR Pipeline

## Inputs and provenance
| File | Content |
|---|---|
| data/clinvar_snapshot_<ts>.json | ClinVar E-utilities search cache + selected variants (accession, SPDI, review status) |
| data/selected_variants.json | 21 selected real variants |
| data/vep_snapshot_<ts>.json | Raw Ensembl VEP REST responses |
| data/annotated_variants.json | ClinVar + VEP merged (MANE transcript consequences) |
| demo_patient.vcf | 8 calls (GT:DP:GQ:AD, synthetic); 7 pass QC |
| data/qc_report.json | QC thresholds, rejected calls and reasons |

## FHIR bundle (fhir_bundle.json)
Patient (synthetic, DEMO-001) · Specimen (blood, SNOMED 119297000) ·
Organization (synthetic lab) · DiagnosticReport (Genomic Report profile, LOINC 51969-4,
category GE) · Variant Observation ×6 (LOINC 69548-6; components 48018-6 gene HGNC,
48004-6 c.HGVS and 48005-3 p.HGVS coded in varnomen.hgvs.org,
53034-5 allelic state LA6706-1/LA6705-3, 48013-7 RefSeq ID,
69547-8 ref allele, 69551-0 alt allele) · Diagnostic Implication Observation ×6
(53037-8 significance, answers LA6668-3/LA26332-9/LA26333-7/LA26334-5/LA6675-8;
derivedFrom its Variant) · DetectedIssue ×5 (CDS alerts).

## CDS rules (alerts.csv)
R1-BRCA1-PLP high · R2-TP53-PLP high · R3-VUS-REVIEW moderate ·
R4-BENIGN-NONE low (documented, no DetectedIssue emitted).

## summary.json
Panel/carried/alert counts and bundle validation result, recomputed each run.
