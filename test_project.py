"""Offline verification tests for the Clinical Genomics FHIR Pipeline."""
import copy
import json
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))
from pipeline import cds_rules, sig_class, validate_bundle


def check(cond, msg):
    print(("PASS" if cond else "FAIL"), "-", msg)
    if not cond:
        raise AssertionError(msg)


def fixture(gene, sig):
    return {"gene": gene, "title": "fixture", "accession_version": "VCV000000000.1",
            "clinical_significance": sig, "most_severe_consequence": "missense_variant"}


def main():
    check(sig_class("Pathogenic") == "P/LP", "significance class P/LP")
    check(sig_class("Uncertain significance") == "VUS", "significance class VUS")
    check(sig_class("Likely benign") == "B/LB", "significance class B/LB")
    a = cds_rules([fixture("BRCA1", "Pathogenic")])[0]
    check(a["rule"] == "R1-BRCA1-PLP" and a["severity"] == "high", "R1 fires for BRCA1 P")
    a = cds_rules([fixture("TP53", "Likely pathogenic")])[0]
    check(a["rule"] == "R2-TP53-PLP" and "Li-Fraumeni" in a["action"], "R2 fires for TP53 LP")
    a = cds_rules([fixture("BRCA1", "Uncertain significance")])[0]
    check(a["rule"] == "R3-VUS-REVIEW" and "No clinical action" in a["action"],
          "R3 keeps VUS out of clinical action")
    a = cds_rules([fixture("TP53", "Benign")])[0]
    check(a["severity"] == "low", "R4 benign produces no alert")

    bundle = json.loads((HERE / "fhir_bundle.json").read_text())
    v = validate_bundle(bundle)
    check(v["valid"], f"delivered bundle validates ({v['errors']})")
    check(v["resource_counts"].get("Observation") == 6, "six variant observations")
    check(v["resource_counts"].get("DetectedIssue") == 5, "five CDS DetectedIssues")
    broken = copy.deepcopy(bundle)
    broken["entry"][2]["resource"]["component"] = [
        c for c in broken["entry"][2]["resource"]["component"]
        if c["code"]["coding"][0]["code"] != "53037-8"]
    check(not validate_bundle(broken)["valid"],
          "validator catches a missing significance component")
    broken2 = copy.deepcopy(bundle)
    broken2["entry"][2]["resource"]["subject"]["reference"] = "urn:uuid:missing"
    check(not validate_bundle(broken2)["valid"],
          "validator catches an unresolved reference")

    ann = json.loads((HERE / "data/annotated_variants.json").read_text())
    check(len(ann["variants"]) == 21 and all(x["vep_annotated"] for x in ann["variants"]),
          "21 real variants, all VEP-annotated")
    check(all(x["accession_version"].startswith("VCV") for x in ann["variants"]),
          "every variant carries a ClinVar accession")
    vcf_lines = [l for l in (HERE / "demo_patient.vcf").read_text().splitlines()
                 if not l.startswith("#")]
    check(len(vcf_lines) == 6, "VCF carries six demo calls")
    alerts = pd.read_csv(HERE / "alerts.csv")
    check((alerts["severity"] == "high").sum() == 3, "three high alerts in CSV")
    s = json.loads((HERE / "summary.json").read_text())
    check(s["bundle_valid"] and s["carried_plp"] == 3, "summary reconciles")
    html = (HERE / "clinician_report.html").read_text()
    check("not for clinical use" in html and "plain language" in html,
          "clinician report carries disclaimer + patient section")
    for f in ["CASE_STUDY.pdf", "REPORT.md", "DATA_DICTIONARY.md",
              "figures/consequence_breakdown.png", "figures/significance_donut.png"]:
        check((HERE / f).exists(), f"deliverable {f} exists")
    print("\nAll P1 tests passed.")


if __name__ == "__main__":
    main()
