"""CYP2C19 star-allele call from QC-passed VCF calls, as a FHIR Genotype Observation.

Core defining variants, GRCh38 positions from the PharmCAT / ClinPGx allele
definition file for CYP2C19 (version 2026-12-16, NC_000010.11):

    *2   rs4244285   g.94781859G>A
    *3   rs4986893   g.94780653G>A
    *17  rs12248560  g.94761900C>T

Limits, stated in every result:
- Only *2, *3 and *17 are called; other alleles read as *1.
- Calls are unphased: one *2 and one *17 copy give *2/*17 (the usual trans
  configuration), not *1/*2+*17.
- A site absent from the VCF is taken as reference, so the input must cover
  these three positions (a gVCF or a panel that reports them).
- No copy-number or structural variants.
"""

from __future__ import annotations

from typing import Any

PHARMCAT_DEFINITION = "PharmCAT/ClinPGx CYP2C19 allele definition, version 2026-12-16 (GRCh38.p14)"
REFSEQ_CHR10 = "NC_000010.11"
CYP2C19_SITES = {
    ("10", 94781859, "G", "A"): ("*2", "rs4244285"),
    ("10", 94780653, "G", "A"): ("*3", "rs4986893"),
    ("10", 94761900, "C", "T"): ("*17", "rs12248560"),
}
LIMITATIONS = (
    "Called from the core defining variants of *2 (rs4244285), *3 (rs4986893) and *17 "
    "(rs12248560) only; other alleles read as *1. Unphased: *2 with *17 is reported as "
    "*2/*17. Sites absent from the VCF are taken as reference. No copy-number analysis."
)


def call_cyp2c19(passed_calls: list[dict[str, Any]]) -> dict[str, Any]:
    """Return the diplotype and the calls it rests on."""
    alleles: list[str] = []
    evidence = []
    for c in passed_calls:
        key = (c["chrom"].removeprefix("chr"), c["pos"], c["ref"], c["alt"])
        if key not in CYP2C19_SITES:
            continue
        star, rsid = CYP2C19_SITES[key]
        copies = 2 if c.get("allele_gt") == "1/1" else 1
        alleles += [star] * copies
        evidence.append({"star": star, "rsid": rsid, "genotype": c.get("allele_gt"),
                         "hgvs": f"{REFSEQ_CHR10}:g.{key[1]}{key[2]}>{key[3]}"})
    if len(alleles) > 2:
        return {"diplotype": None, "status": "indeterminate",
                "reason": f"{len(alleles)} non-*1 allele copies: {', '.join(alleles)}",
                "evidence": evidence}
    alleles += ["*1"] * (2 - len(alleles))
    a, b = sorted(alleles, key=lambda s: int(s[1:]))
    return {"diplotype": f"{a}/{b}", "status": "called", "evidence": evidence}


def genotype_observation(call: dict[str, Any], patient_ref: str, specimen_ref: str,
                         performer_ref: str, stamp: str, profile: str) -> dict[str, Any]:
    """Genotype profile (Genomics Reporting IG STU3) for the CYP2C19 diplotype."""
    text = f"CYP2C19 {call['diplotype']}" if call["diplotype"] else "CYP2C19 indeterminate"
    found = "; ".join(f"{e['star']} {e['rsid']} {e['hgvs']} ({e['genotype']})" for e in call["evidence"])
    return {
        "resourceType": "Observation", "id": "genotype-cyp2c19",
        "meta": {"profile": [profile]},
        "status": "final",
        "category": [
            {"coding": [{"system": "http://terminology.hl7.org/CodeSystem/observation-category",
                         "code": "laboratory"}]},
            {"coding": [{"system": "http://terminology.hl7.org/CodeSystem/v2-0074", "code": "GE"}]},
        ],
        "code": {"coding": [{"system": "http://loinc.org", "code": "84413-4",
                             "display": "Genotype display name"}]},
        "subject": {"reference": patient_ref},
        "specimen": {"reference": specimen_ref},
        "performer": [{"reference": performer_ref}],
        "effectiveDateTime": stamp,
        "valueCodeableConcept": {"text": text},
        "component": [{
            "code": {"coding": [{"system": "http://loinc.org", "code": "48018-6",
                                 "display": "Gene studied [ID]"}]},
            "valueCodeableConcept": {"coding": [{"system": "http://www.genenames.org",
                                                 "code": "HGNC:2621", "display": "CYP2C19"}]},
        }],
        "note": [{"text": f"Defining variants found: {found or 'none'}. {LIMITATIONS} "
                          f"Definitions: {PHARMCAT_DEFINITION}."}],
    }
