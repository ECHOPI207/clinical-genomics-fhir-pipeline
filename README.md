# Clinical Genomics FHIR Pipeline

[![CI](https://github.com/ECHOPI207/clinical-genomics-fhir-pipeline/actions/workflows/ci.yml/badge.svg)](https://github.com/ECHOPI207/clinical-genomics-fhir-pipeline/actions/workflows/ci.yml) [![Official FHIR Validator](https://github.com/ECHOPI207/clinical-genomics-fhir-pipeline/actions/workflows/fhir-validator.yml/badge.svg)](https://github.com/ECHOPI207/clinical-genomics-fhir-pipeline/actions/workflows/fhir-validator.yml)

From variant to bedside alert: a VCF becomes a clinician-ready FHIR Genomics report with decision support.

## What it does
Fetches a 21-variant BRCA1/TP53 panel from ClinVar (real public variants, synthetic patient), annotates every variant with Ensembl VEP, builds a FHIR R4 genomics bundle modelled on the HL7 Genomics Reporting IG and checked by the official HL7 FHIR Validator in CI, and raises prioritized clinical decision-support alerts.

## Key results (executed)
- 21 real ClinVar variants, 21/21 annotated by Ensembl VEP (snapshot 2026-12-02).
- FHIR R4 bundle: 14 resources. Official HL7 FHIR Validator (CI, FHIR 4.0.1 with Genomics Reporting IG 3.0.0 loaded): **0 errors, 42 warnings**. The warnings are missing narratives and performers, and code systems the validator has no definition for (RefSeq, HGNC, the project's own CDS rule codes). The bundle is never posted to a public server — rationale in `REPORT.md`.
- All LOINC answer codes (allelic state, clinical significance) checked against loinc.org on 2026-12-20 and pinned by tests.
- 3 high-priority CDS alerts (BRCA1 ×2, TP53 Li-Fraumeni).

## Scope and limitations
- The demo patient and its genotypes are synthetic; the variants, coordinates and ClinVar classifications are real public data with dated snapshots.
- The bundle's resources do not yet declare Genomics Reporting IG profiles (`meta.profile`), so the validator checks them against base FHIR R4, not against the IG's profiles.
- Not for clinical use.

## Reproduce
```bash
pip install -r requirements.txt
python fetch_clinvar.py     # ClinVar panel -> data/
python annotate_vep.py      # Ensembl VEP annotation
python pipeline.py          # VCF, FHIR bundle, structural validation, CDS alerts
python build_report.py      # figures, clinician report, REPORT.md, case study PDF
python -m pytest tests/ -q  # verification tests
```

## Layout
- `fetch_clinvar.py`, `annotate_vep.py` — data acquisition and annotation
- `pipeline.py` — VCF, FHIR bundle construction, structural validation, CDS rules
- `build_report.py` — figures, clinician report, case study
- `demo_patient.vcf` — demo input; `data/` — dated ClinVar/VEP snapshots
- `REPORT.md`, `DATA_DICTIONARY.md` — methods and field definitions

---

**Author:** Mohamed Mostafa Mohamed — Health & Biomedical Informatics
**Portfolio:** https://echopi207.github.io/biomedical-informatics-portfolio/
