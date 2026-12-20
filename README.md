# Clinical Genomics FHIR Pipeline

[![CI](https://github.com/ECHOPI207/clinical-genomics-fhir-pipeline/actions/workflows/ci.yml/badge.svg)](https://github.com/ECHOPI207/clinical-genomics-fhir-pipeline/actions/workflows/ci.yml) [![Official FHIR Validator](https://github.com/ECHOPI207/clinical-genomics-fhir-pipeline/actions/workflows/fhir-validator.yml/badge.svg)](https://github.com/ECHOPI207/clinical-genomics-fhir-pipeline/actions/workflows/fhir-validator.yml)

From variant to bedside alert: a VCF becomes a clinician-ready FHIR Genomics report with decision support.

## What it does
Fetches a 21-variant BRCA1/TP53 panel from ClinVar (real public variants, synthetic patient), annotates every variant with Ensembl VEP, builds a FHIR R4 bundle on the HL7 Genomics Reporting IG STU3 profiles, checked by the official HL7 FHIR Validator in CI, and raises prioritized clinical decision-support alerts.

## Key results (executed)
- 21 real ClinVar variants, 21/21 annotated by Ensembl VEP (snapshot 2026-12-02).
- FHIR R4 bundle on the HL7 Genomics Reporting IG STU3 profiles: Genomic Report, 6 Variant and 6 Diagnostic Implication Observations, 5 DetectedIssue alerts and a Provenance (22 resources). Official HL7 FHIR Validator (CI, FHIR 4.0.1 + Genomics Reporting IG 3.0.0): **0 errors, 43 warnings** — missing narratives, and code systems the validator has no definition for (RefSeq, HGNC, the project's CDS rule codes). The bundle is never posted to a public server — rationale in `REPORT.md`.
- c.HGVS and p.HGVS are written on RefSeq accessions and checked by the HL7 terminology server's HGVS service; same inputs always give the same bundle (uuid5 fullUrls, snapshot timestamp).
- All LOINC answer codes (allelic state, clinical significance) checked against loinc.org on 2026-12-20 and pinned by tests.
- 3 high-priority CDS alerts (BRCA1 ×2, TP53 Li-Fraumeni).

## VCF input and QC
```bash
python pipeline.py --vcf patient.vcf.gz      # any single-sample GRCh38 VCF, plain or gzipped
```
Calls pass QC only with FILTER = PASS, DP ≥ 20, GQ ≥ 30 and VAF ≥ 0.20 (het) or ≥ 0.80 (hom); every rejected call and its reasons go to `data/qc_report.json`. The demo VCF has seven calls: six pass, and a Pathogenic BRCA1 call seen in only 9 reads at 11% VAF is rejected, so it raises no alert. A FHIR `Provenance` resource records the SHA-256 of the input VCF, the ClinVar snapshot and the VEP annotation.

## Scope and limitations
- The demo patient and its genotypes are synthetic; the variants, coordinates and ClinVar classifications are real public data with dated snapshots.
- The HGVS service does not accept the protein change of the two BRCA1 frameshifts (c.4328dup, c.3114del) in any notation tried, so their p.HGVS stays in the Observation note rather than as a coded component.
- Not for clinical use.

## Reproduce
```bash
pip install -r requirements.txt
python fetch_clinvar.py     # ClinVar panel -> data/
python annotate_vep.py      # Ensembl VEP annotation
python pipeline.py          # demo VCF, QC, FHIR bundle, structural checks, CDS alerts
python build_report.py      # figures, clinician report, REPORT.md, case study PDF
python -m pytest tests/ -q  # verification tests
```

## Development
```bash
pip install -r requirements.txt -r requirements-dev.txt
ruff check . && mypy && python -m pytest      # lint, type check, tests with coverage gate
docker build -t app . && docker run --rm app  # same run in a container
```
CI runs these on every push, plus the official HL7 FHIR Validator. Design decisions are recorded in `docs/adr/`.

## Layout
- `fetch_clinvar.py`, `annotate_vep.py` — data acquisition and annotation
- `pipeline.py` — VCF, FHIR bundle construction, structural validation, CDS rules
- `build_report.py` — figures, clinician report, case study
- `demo_patient.vcf` — demo input; `data/` — dated ClinVar/VEP snapshots
- `REPORT.md`, `DATA_DICTIONARY.md` — methods and field definitions

---

**Author:** Mohamed Mostafa Mohamed — Health & Biomedical Informatics
**Portfolio:** https://echopi207.github.io/biomedical-informatics-portfolio/
