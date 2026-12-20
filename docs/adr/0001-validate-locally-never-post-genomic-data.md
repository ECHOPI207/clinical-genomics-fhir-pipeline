# ADR-0001: Validate locally and in CI; never post genomic data to a public FHIR server

**Status:** accepted · 2026-12-20

## Context
The bundle must be checked against FHIR R4 and the HL7 Genomics Reporting IG. Public test servers (HAPI, Firely) will validate a posted bundle, but anything posted there is public and persists.

## Decision
Validation runs in two places that keep the data local: a structural check in `pipeline.py` on every run, and the official HL7 FHIR Validator (`validator_cli.jar`) in GitHub Actions on every push. Nothing is posted to a FHIR server. The CI job fails on any validator error.

## Consequences
- The README can quote the official validator's result (errors and warnings) with a badge, not a home-made "PASS".
- The validator downloads packages and calls the HL7 terminology server for code checks (LOINC, HGVS); only codes are sent, never the bundle.
- Even with a synthetic patient this is the habit a clinical lab needs.
