# Clinical Genomics FHIR Pipeline

[![CI](https://github.com/ECHOPI207/clinical-genomics-fhir-pipeline/actions/workflows/ci.yml/badge.svg)](https://github.com/ECHOPI207/clinical-genomics-fhir-pipeline/actions/workflows/ci.yml) [![Official FHIR Validator](https://github.com/ECHOPI207/clinical-genomics-fhir-pipeline/actions/workflows/fhir-validator.yml/badge.svg)](https://github.com/ECHOPI207/clinical-genomics-fhir-pipeline/actions/workflows/fhir-validator.yml)

From variant to bedside alert: a VCF becomes a clinician-ready FHIR Genomics report with decision support.

```mermaid
flowchart LR
    VCF["Patient VCF<br/>(GRCh38)"] --> QC["VCF QC<br/>PASS, DP≥20, GQ≥30, VAF"]
    CV["ClinVar panel<br/>21 BRCA1/TP53 variants"] --> VEP["Ensembl VEP<br/>annotation"]
    QC --> M["Match calls<br/>to panel"]
    VEP --> M
    QC --> PGX["CYP2C19 caller<br/>*2 *3 *17"]
    M --> B["FHIR R4 bundle<br/>Genomics Reporting IG"]
    PGX --> B
    M --> R["CDS rules<br/>DetectedIssue alerts"]
    R --> B
    B --> V["Official HL7<br/>FHIR Validator (CI)"]
    B --> H["CDS Hooks service<br/>clopidogrel order-sign"]
```

![Demo patient's findings by ClinVar significance](figures/significance_donut.png)

*Demo patient after QC:* 6 panel variants carried, 3 pathogenic or likely
pathogenic (each raises a high-priority alert), 2 of uncertain significance
and 1 benign.

## What it does
Fetches a 21-variant BRCA1/TP53 panel from ClinVar (real public variants, synthetic patient), annotates every variant with Ensembl VEP, builds a FHIR R4 bundle on the HL7 Genomics Reporting IG STU3 profiles, checked by the official HL7 FHIR Validator in CI, and raises prioritized clinical decision-support alerts.

## Key results (executed)
- 21 real ClinVar variants, 21/21 annotated by Ensembl VEP (snapshot 2026-12-02).
- FHIR R4 bundle on the HL7 Genomics Reporting IG STU3 profiles: Genomic Report, 6 Variant and 6 Diagnostic Implication Observations, a CYP2C19 Genotype Observation, 5 DetectedIssue alerts and a Provenance (23 resources). Official HL7 FHIR Validator (CI, FHIR 4.0.1 + Genomics Reporting IG 3.0.0): **0 errors, 46 warnings** — missing narratives, and code systems the validator has no definition for (RefSeq, HGNC, the project's CDS rule codes). The bundle is never posted to a public server — rationale in `REPORT.md`.
- c.HGVS and p.HGVS are written on RefSeq accessions and checked by the HL7 terminology server's HGVS service; same inputs always give the same bundle (uuid5 fullUrls, snapshot timestamp).
- All LOINC answer codes (allelic state, clinical significance) checked against loinc.org on 2026-12-20 and pinned by tests.
- 3 high-priority CDS alerts (BRCA1 ×2, TP53 Li-Fraumeni).

## VCF input and QC
```bash
python pipeline.py --vcf patient.vcf.gz      # any single-sample GRCh38 VCF, plain or gzipped
```
Calls pass QC only with FILTER = PASS, DP ≥ 20, GQ ≥ 30 and VAF between 0.20 and 0.80 (het) or ≥ 0.80 (hom); a heterozygous call above 0.80 is treated as a likely genotyping artifact. Multi-allelic records are split into one call per ALT allele in GT, with VAF read from that allele's AD over all reads, so GT 0/2 with AD 30,0,25 counts as 25 of 55; every rejected call and its reasons go to `data/qc_report.json`. The demo VCF has eight calls (seven on the BRCA1/TP53 panel and CYP2C19*2): seven pass, and a Pathogenic BRCA1 call seen in only 9 reads at 11% VAF is rejected, so it raises no alert. A FHIR `Provenance` resource records the SHA-256 of the input VCF, the ClinVar snapshot and the VEP annotation.

## CDS Hooks: CYP2C19 and clopidogrel
```bash
uvicorn cds_hooks:app --port 8085
curl -s localhost:8085/cds-services
curl -s -X POST localhost:8085/cds-services/cyp2c19-clopidogrel \
  -H 'Content-Type: application/json' -d @cds/examples/order-sign-poor-metabolizer.json
```
A [CDS Hooks](https://cds-hooks.org/) service on the `order-sign` hook. When a draft clopidogrel order (RxNorm 32968, or the name in the order) is about to be signed, it reads the patient's newest final CYP2C19 genotype Observation (LOINC 84413-4, gene HGNC:2621) from prefetch and applies the CPIC 2022 guideline for ACS/PCI:
- **Poor metabolizer** (e.g. \*2/\*2): critical card, avoid clopidogrel if possible.
- **Intermediate metabolizer** (e.g. \*1/\*2, \*2/\*17): warning card, avoid standard-dose clopidogrel if possible.
- **Normal, rapid, ultrarapid**: no card. **No genotype on record**: info card.

The pipeline itself produces that Observation: `pgx.py` calls CYP2C19 \*2, \*3 and \*17 from their core defining variants (GRCh38 positions from the PharmCAT/ClinPGx allele definitions) in the QC-passed VCF calls, and writes a Genotype Observation on the Genomics Reporting IG profile into the bundle. The demo patient carries CYP2C19\*2 (rs4244285) heterozygous, so the bundle says CYP2C19 \*1/\*2, and `tests/test_pgx.py` sends that bundle's genotype through the service and gets the intermediate-metabolizer warning. Limits: only those three alleles, unphased (\*2 with \*17 reads as \*2/\*17), absent sites taken as reference, no copy-number calling.

Diplotypes may use legacy sub-allele letters (\*2A) or PharmVar sub-allele numbers (\*2.001); both are read as the core allele. Actionable cards suggest replacing the order with prasugrel (RxNorm 613391) or ticagrelor (RxNorm 1116632) and carry override reasons; the card also flags the alternatives' own contraindications (prasugrel after prior stroke or TIA, ticagrelor after intracranial hemorrhage). CORS is on for `https://sandbox.cds-hooks.org` by default (`CDS_ALLOWED_ORIGINS` to change), so the service can be registered in the public CDS Hooks sandbox.

**Client authentication.** Set `CDS_TRUSTED_ISSUERS` to a JSON map of trusted issuers to their JWKS URLs and every call must carry a CDS Hooks JWT (ES384 or RS384) from one of them: signature checked against that JWKS, `jku` (if present) must equal it, `aud` must be this service's URL (`CDS_SERVICE_BASE_URL` behind a proxy), `exp`/`iat`/`jti` required and a `jti` is accepted once. Unset, auth is off, for local development only.

**Try it in the sandbox.** Run `uvicorn cds_hooks:app --port 8085`, open https://sandbox.cds-hooks.org, add the discovery endpoint `http://localhost:8085/cds-services`, then write a clopidogrel order for a patient whose FHIR record has a CYP2C19 genotype Observation. The sandbox calls the service from your browser, which is why CORS is on for its origin. The rules, phenotype table and source are in `cds/cpic_cyp2c19_clopidogrel.json`, versioned apart from the code; see `docs/adr/0004-cds-hooks-rules-as-data.md`.

## Scope and limitations
- The demo patient and its genotypes are synthetic; the variants, coordinates and ClinVar classifications are real public data with dated snapshots.
- The HGVS service does not accept the protein change of the two BRCA1 frameshifts (c.4328dup, c.3114del) in any notation tried, so their p.HGVS stays in the Observation note rather than as a coded component.
- The CDS Hooks rule set covers the CPIC cardiovascular (ACS/PCI) recommendation and the \*1, \*2, \*3 and \*17 alleles only; other diplotypes get an info card.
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
- `cds_hooks.py`, `cds/` — CDS Hooks service, CPIC rule file and example request
- `demo_patient.vcf` — demo input; `data/` — dated ClinVar/VEP snapshots
- `REPORT.md`, `DATA_DICTIONARY.md` — methods and field definitions

---

**Author:** Mohamed Mostafa Mohamed — Health & Biomedical Informatics
**Portfolio:** https://echopi207.github.io/biomedical-informatics-portfolio/
