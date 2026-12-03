# Clinical Genomics FHIR Pipeline

[![CI](https://github.com/ECHOPI207/clinical-genomics-fhir-pipeline/actions/workflows/ci.yml/badge.svg)](https://github.com/ECHOPI207/clinical-genomics-fhir-pipeline/actions/workflows/ci.yml)

From variant to bedside alert: a VCF becomes a clinician-ready FHIR Genomics report with decision support.

## What it does
Fetches a real ClinVar variant panel, annotates every variant live with Ensembl VEP, builds a validated FHIR R4 Genomics bundle, and raises prioritized clinical decision-support alerts.

## Key results (executed)
- 21 real ClinVar variants, 21/21 annotated by Ensembl VEP (snapshot 2026-12-02).
- FHIR R4 bundle: 14 resources, local structural validator PASS (bundle is validated locally and never posted to a public server — rationale in `REPORT.md`).
- 3 high-priority CDS alerts (BRCA1 ×2, TP53 Li-Fraumeni).

## Reproduce
```bash
pip install -r requirements.txt
python fetch_clinvar.py     # ClinVar panel -> data/
python annotate_vep.py      # Ensembl VEP annotation
python build_report.py      # FHIR bundle + clinician report
python test_project.py      # verification checks
```

## Layout
- `fetch_clinvar.py`, `annotate_vep.py` — data acquisition and annotation
- `build_report.py` — FHIR bundle construction, validation, alerts, report
- `demo_patient.vcf` — demo input; `data/` — dated ClinVar/VEP snapshots
- `REPORT.md`, `DATA_DICTIONARY.md` — methods and field definitions

---

**Author:** Mohamed Mostafa Mohamed — Health & Biomedical Informatics
**Portfolio:** https://echopi207.github.io/biomedical-informatics-portfolio/
