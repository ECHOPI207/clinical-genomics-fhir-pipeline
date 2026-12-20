# ADR-0002: Model findings on Genomics Reporting IG STU3; write HGVS on RefSeq

**Status:** accepted · 2026-12-20

## Context
Earlier versions put the clinical significance inside the variant Observation, which is an older pattern. STU3 separates what was found (Variant) from what it means (Diagnostic Implication). HGVS from VEP is on Ensembl accessions (ENST/ENSP), which the HL7 terminology server's HGVS check rejected.

## Decision
- Each carried variant is a **Variant** Observation (`meta.profile` set) and a **Diagnostic Implication** Observation `derivedFrom` it; the report is a **Genomic Report**.
- c.HGVS uses the ClinVar RefSeq transcript (NM_); p.HGVS uses the MANE Select protein (NP_). The Ensembl HGVS stays in the note.
- Where the HGVS service rejects a protein change in every notation tried (two BRCA1 frameshifts), it is kept in the note, not sent as a rejected coded value.

## Consequences
- The bundle validates against the IG with 0 errors; a reinterpretation of significance can be added later without touching the Variant.
- Two protein changes are documented as a known gap rather than hidden.
