# ADR-0004: Pharmacogenomic CDS as a CDS Hooks service with rules as data

**Status:** accepted · 2026-12-20

## Context
The pipeline's DetectedIssue alerts are written into the report after the fact. A prescriber needs the warning at the moment of ordering, inside the EHR, and the evidence behind it changes on CPIC's schedule, not the code's.

## Decision
Expose the CYP2C19–clopidogrel check as a CDS Hooks service on `order-sign`. The diplotype-to-phenotype table, the recommendations, their strength and the guideline citation live in `cds/cpic_cyp2c19_clopidogrel.json` with a version field. The service only reads the draft order and a prefetched genotype Observation; it never queries the EHR on its own and stores nothing.

## Consequences
- Updating to a new CPIC version is a reviewed change to one JSON file, pinned by tests.
- Any EHR that speaks CDS Hooks can call the service; cards carry suggestions (replace with prasugrel or ticagrelor) and override reasons.
- Only final, amended or corrected results are used, and the newest wins; preliminary results give an info card, not a recommendation.
- Scope is deliberately narrow (ACS/PCI, \*1/\*2/\*3/\*17); anything else gets an info card instead of a guess.
