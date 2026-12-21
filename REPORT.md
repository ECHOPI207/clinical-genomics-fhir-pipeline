# Clinical Genomics FHIR Pipeline — report

## Question
How does a germline variant travel from a VCF to a standards-based genomic
report a clinician can act on — with annotation, provenance and decision
support, and without pretending a demo patient is real?

## Pipeline
1. **Variant selection (real data):** NCBI ClinVar via E-utilities —
   21 BRCA1/TP53 variants (pathogenic/likely-pathogenic,
   benign controls, VUS), alleles from canonical SPDI, GRCh38. Per-variant
   provenance: accession, review status, SPDI (`data/clinvar_snapshot_*.json`).
2. **Annotation:** Ensembl VEP REST (batched, HGVS on, MANE transcripts) —
   21/21 annotated; dated snapshot cached;
   the annotator falls back to cache and says so if the API fails.
3. **VCF and QC:** `demo_patient.vcf` — eight calls for a clearly labelled
   synthetic demo patient (genotypes, depths and qualities are demonstration
   assignments): seven on the BRCA1/TP53 panel and CYP2C19*2 (rs4244285). QC gates
   (FILTER = PASS, DP ≥ 20, GQ ≥ 30, VAF 0.20–0.80 het / ≥ 0.80 hom) keep seven;
   the eighth, a Pathogenic BRCA1 call seen in 9 reads at 11% VAF, is rejected and
   listed in `data/qc_report.json`, so it raises no alert.
4. **FHIR R4 bundle:** Genomics Reporting IG STU3 profiles — Patient, Organization
   (synthetic lab), Specimen, a Genomic Report, six Variant Observations (LOINC
   69548-6 with gene 48018-6, c.HGVS 48004-6, p.HGVS 48005-3, allelic state 53034-5,
   RefSeq 48013-7, ref/alt alleles), six Diagnostic Implication Observations
   (significance 53037-8, derived from their Variant), a Genotype Observation for
   CYP2C19 (84413-4, star alleles *2/*3/*17 from the PharmCAT definitions), and DetectedIssue CDS
   alerts. The official HL7 FHIR Validator runs in CI; a programmatic
   check in `pipeline.py` adds required fields, reference integrity and code systems:
   **valid = True** ({'Patient': 1, 'Organization': 1, 'Specimen': 1, 'Observation': 13, 'DiagnosticReport': 1, 'DetectedIssue': 5, 'Provenance': 1}).
5. **CDS rules:** BRCA1 P/LP → high alert (genetics referral, HBOC discussion,
   cascade testing); TP53 P/LP → high alert (Li-Fraumeni pathway); VUS →
   moderate review-queue alert with explicit no-action; benign → documented only.
   Result: 3 high, 2 moderate alerts.
6. **Reports:** clinician HTML report with a plain-language patient section,
   alerts CSV, this report and a printable case study.

## Carried findings (demo patient)
3 pathogenic/likely-pathogenic (BRCA1 c.4328dup frameshift, BRCA1 c.3114del,
TP53 p.Arg280Ter stop-gained), 2 VUS (BRCA1 c.*88C>T, TP53 p.Asp207Gly),
1 likely-benign (BRCA1 c.*1323A>G). VEP consequences across the panel:
frameshift-dominated P/LP set, missense VUS in TP53, 3′UTR benign/VUS in BRCA1 —
consistent with ClinVar classifications, an internal consistency check the
pipeline surfaces rather than hides.

## Safety and honesty
- The bundle is checked **locally only** (structural validator in `pipeline.py`). Even synthetic genomic reports are
  not posted to public FHIR servers: there is no need, and the habit of
  keeping genomic data local is the correct default.
- Demo patient and genotypes are synthetic and labelled in every output;
  variants, coordinates, consequences and classifications are real.
- ClinVar classifications change; snapshots are dated and accessions cited
  so every claim can be re-checked. Not for clinical use.

## Reproduce
```bash
python3 fetch_clinvar.py && python3 annotate_vep.py && python3 pipeline.py
python3 build_report.py && python3 -m pytest tests/ -q
```
