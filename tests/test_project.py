"""Offline verification tests for the Clinical Genomics FHIR Pipeline."""
import copy
import json
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))
from pipeline import cds_rules, sig_class, validate_bundle



def fixture(gene, sig):
    return {"gene": gene, "title": "fixture", "accession_version": "VCV000000000.1",
            "clinical_significance": sig, "most_severe_consequence": "missense_variant"}

# Converted to pytest: one test per original check() assertion.

def test_01_significance_class_p_lp():
    assert sig_class("Pathogenic") == "P/LP", "significance class P/LP"

def test_02_significance_class_vus():
    assert sig_class("Uncertain significance") == "VUS", "significance class VUS"

def test_03_significance_class_b_lb():
    assert sig_class("Likely benign") == "B/LB", "significance class B/LB"

def test_04_r1_fires_for_brca1_p():
    a = cds_rules([fixture("BRCA1", "Pathogenic")])[0]
    assert a["rule"] == "R1-BRCA1-PLP" and a["severity"] == "high", "R1 fires for BRCA1 P"

def test_05_r2_fires_for_tp53_lp():
    a = cds_rules([fixture("BRCA1", "Pathogenic")])[0]
    a = cds_rules([fixture("TP53", "Likely pathogenic")])[0]
    assert a["rule"] == "R2-TP53-PLP" and "Li-Fraumeni" in a["action"], "R2 fires for TP53 LP"

def test_06_r3_keeps_vus_out_of_clinical_action():
    a = cds_rules([fixture("BRCA1", "Pathogenic")])[0]
    a = cds_rules([fixture("TP53", "Likely pathogenic")])[0]
    a = cds_rules([fixture("BRCA1", "Uncertain significance")])[0]
    assert a["rule"] == "R3-VUS-REVIEW" and "No clinical action" in a["action"], "R3 keeps VUS out of clinical action"

def test_07_r4_benign_produces_no_alert():
    a = cds_rules([fixture("BRCA1", "Pathogenic")])[0]
    a = cds_rules([fixture("TP53", "Likely pathogenic")])[0]
    a = cds_rules([fixture("BRCA1", "Uncertain significance")])[0]
    a = cds_rules([fixture("TP53", "Benign")])[0]
    assert a["severity"] == "low", "R4 benign produces no alert"

def test_08_check():
    a = cds_rules([fixture("BRCA1", "Pathogenic")])[0]
    a = cds_rules([fixture("TP53", "Likely pathogenic")])[0]
    a = cds_rules([fixture("BRCA1", "Uncertain significance")])[0]
    a = cds_rules([fixture("TP53", "Benign")])[0]
    bundle = json.loads((HERE / "fhir_bundle.json").read_text())
    v = validate_bundle(bundle)
    assert v["valid"], f"delivered bundle validates ({v['errors']})"

def test_09_six_variant_observations():
    a = cds_rules([fixture("BRCA1", "Pathogenic")])[0]
    a = cds_rules([fixture("TP53", "Likely pathogenic")])[0]
    a = cds_rules([fixture("BRCA1", "Uncertain significance")])[0]
    a = cds_rules([fixture("TP53", "Benign")])[0]
    bundle = json.loads((HERE / "fhir_bundle.json").read_text())
    v = validate_bundle(bundle)
    assert v["resource_counts"].get("Observation") == 6, "six variant observations"

def test_10_five_cds_detectedissues():
    a = cds_rules([fixture("BRCA1", "Pathogenic")])[0]
    a = cds_rules([fixture("TP53", "Likely pathogenic")])[0]
    a = cds_rules([fixture("BRCA1", "Uncertain significance")])[0]
    a = cds_rules([fixture("TP53", "Benign")])[0]
    bundle = json.loads((HERE / "fhir_bundle.json").read_text())
    v = validate_bundle(bundle)
    assert v["resource_counts"].get("DetectedIssue") == 5, "five CDS DetectedIssues"

def test_11_validator_catches_a_missing_significance_component():
    a = cds_rules([fixture("BRCA1", "Pathogenic")])[0]
    a = cds_rules([fixture("TP53", "Likely pathogenic")])[0]
    a = cds_rules([fixture("BRCA1", "Uncertain significance")])[0]
    a = cds_rules([fixture("TP53", "Benign")])[0]
    bundle = json.loads((HERE / "fhir_bundle.json").read_text())
    v = validate_bundle(bundle)
    broken = copy.deepcopy(bundle)
    broken["entry"][2]["resource"]["component"] = [
            c for c in broken["entry"][2]["resource"]["component"]
            if c["code"]["coding"][0]["code"] != "53037-8"]
    assert not validate_bundle(broken)["valid"], "validator catches a missing significance component"

def test_12_validator_catches_an_unresolved_reference():
    a = cds_rules([fixture("BRCA1", "Pathogenic")])[0]
    a = cds_rules([fixture("TP53", "Likely pathogenic")])[0]
    a = cds_rules([fixture("BRCA1", "Uncertain significance")])[0]
    a = cds_rules([fixture("TP53", "Benign")])[0]
    bundle = json.loads((HERE / "fhir_bundle.json").read_text())
    v = validate_bundle(bundle)
    broken = copy.deepcopy(bundle)
    broken["entry"][2]["resource"]["component"] = [
            c for c in broken["entry"][2]["resource"]["component"]
            if c["code"]["coding"][0]["code"] != "53037-8"]
    broken2 = copy.deepcopy(bundle)
    broken2["entry"][2]["resource"]["subject"]["reference"] = "urn:uuid:missing"
    assert not validate_bundle(broken2)["valid"], "validator catches an unresolved reference"

def test_13_21_real_variants_all_vep_annotated():
    a = cds_rules([fixture("BRCA1", "Pathogenic")])[0]
    a = cds_rules([fixture("TP53", "Likely pathogenic")])[0]
    a = cds_rules([fixture("BRCA1", "Uncertain significance")])[0]
    a = cds_rules([fixture("TP53", "Benign")])[0]
    bundle = json.loads((HERE / "fhir_bundle.json").read_text())
    v = validate_bundle(bundle)
    broken = copy.deepcopy(bundle)
    broken["entry"][2]["resource"]["component"] = [
            c for c in broken["entry"][2]["resource"]["component"]
            if c["code"]["coding"][0]["code"] != "53037-8"]
    broken2 = copy.deepcopy(bundle)
    broken2["entry"][2]["resource"]["subject"]["reference"] = "urn:uuid:missing"
    ann = json.loads((HERE / "data/annotated_variants.json").read_text())
    assert len(ann["variants"]) == 21 and all(x["vep_annotated"] for x in ann["variants"]), "21 real variants, all VEP-annotated"

def test_14_every_variant_carries_a_clinvar_accession():
    a = cds_rules([fixture("BRCA1", "Pathogenic")])[0]
    a = cds_rules([fixture("TP53", "Likely pathogenic")])[0]
    a = cds_rules([fixture("BRCA1", "Uncertain significance")])[0]
    a = cds_rules([fixture("TP53", "Benign")])[0]
    bundle = json.loads((HERE / "fhir_bundle.json").read_text())
    v = validate_bundle(bundle)
    broken = copy.deepcopy(bundle)
    broken["entry"][2]["resource"]["component"] = [
            c for c in broken["entry"][2]["resource"]["component"]
            if c["code"]["coding"][0]["code"] != "53037-8"]
    broken2 = copy.deepcopy(bundle)
    broken2["entry"][2]["resource"]["subject"]["reference"] = "urn:uuid:missing"
    ann = json.loads((HERE / "data/annotated_variants.json").read_text())
    assert all(x["accession_version"].startswith("VCV") for x in ann["variants"]), "every variant carries a ClinVar accession"

def test_15_vcf_carries_six_demo_calls():
    a = cds_rules([fixture("BRCA1", "Pathogenic")])[0]
    a = cds_rules([fixture("TP53", "Likely pathogenic")])[0]
    a = cds_rules([fixture("BRCA1", "Uncertain significance")])[0]
    a = cds_rules([fixture("TP53", "Benign")])[0]
    bundle = json.loads((HERE / "fhir_bundle.json").read_text())
    v = validate_bundle(bundle)
    broken = copy.deepcopy(bundle)
    broken["entry"][2]["resource"]["component"] = [
            c for c in broken["entry"][2]["resource"]["component"]
            if c["code"]["coding"][0]["code"] != "53037-8"]
    broken2 = copy.deepcopy(bundle)
    broken2["entry"][2]["resource"]["subject"]["reference"] = "urn:uuid:missing"
    ann = json.loads((HERE / "data/annotated_variants.json").read_text())
    vcf_lines = [l for l in (HERE / "demo_patient.vcf").read_text().splitlines()
                     if not l.startswith("#")]
    assert len(vcf_lines) == 6, "VCF carries six demo calls"

def test_16_three_high_alerts_in_csv():
    a = cds_rules([fixture("BRCA1", "Pathogenic")])[0]
    a = cds_rules([fixture("TP53", "Likely pathogenic")])[0]
    a = cds_rules([fixture("BRCA1", "Uncertain significance")])[0]
    a = cds_rules([fixture("TP53", "Benign")])[0]
    bundle = json.loads((HERE / "fhir_bundle.json").read_text())
    v = validate_bundle(bundle)
    broken = copy.deepcopy(bundle)
    broken["entry"][2]["resource"]["component"] = [
            c for c in broken["entry"][2]["resource"]["component"]
            if c["code"]["coding"][0]["code"] != "53037-8"]
    broken2 = copy.deepcopy(bundle)
    broken2["entry"][2]["resource"]["subject"]["reference"] = "urn:uuid:missing"
    ann = json.loads((HERE / "data/annotated_variants.json").read_text())
    vcf_lines = [l for l in (HERE / "demo_patient.vcf").read_text().splitlines()
                     if not l.startswith("#")]
    alerts = pd.read_csv(HERE / "alerts.csv")
    assert (alerts["severity"] == "high").sum() == 3, "three high alerts in CSV"

def test_17_summary_reconciles():
    a = cds_rules([fixture("BRCA1", "Pathogenic")])[0]
    a = cds_rules([fixture("TP53", "Likely pathogenic")])[0]
    a = cds_rules([fixture("BRCA1", "Uncertain significance")])[0]
    a = cds_rules([fixture("TP53", "Benign")])[0]
    bundle = json.loads((HERE / "fhir_bundle.json").read_text())
    v = validate_bundle(bundle)
    broken = copy.deepcopy(bundle)
    broken["entry"][2]["resource"]["component"] = [
            c for c in broken["entry"][2]["resource"]["component"]
            if c["code"]["coding"][0]["code"] != "53037-8"]
    broken2 = copy.deepcopy(bundle)
    broken2["entry"][2]["resource"]["subject"]["reference"] = "urn:uuid:missing"
    ann = json.loads((HERE / "data/annotated_variants.json").read_text())
    vcf_lines = [l for l in (HERE / "demo_patient.vcf").read_text().splitlines()
                     if not l.startswith("#")]
    alerts = pd.read_csv(HERE / "alerts.csv")
    s = json.loads((HERE / "summary.json").read_text())
    assert s["bundle_valid"] and s["carried_plp"] == 3, "summary reconciles"

def test_18_clinician_report_carries_disclaimer_patient_section():
    a = cds_rules([fixture("BRCA1", "Pathogenic")])[0]
    a = cds_rules([fixture("TP53", "Likely pathogenic")])[0]
    a = cds_rules([fixture("BRCA1", "Uncertain significance")])[0]
    a = cds_rules([fixture("TP53", "Benign")])[0]
    bundle = json.loads((HERE / "fhir_bundle.json").read_text())
    v = validate_bundle(bundle)
    broken = copy.deepcopy(bundle)
    broken["entry"][2]["resource"]["component"] = [
            c for c in broken["entry"][2]["resource"]["component"]
            if c["code"]["coding"][0]["code"] != "53037-8"]
    broken2 = copy.deepcopy(bundle)
    broken2["entry"][2]["resource"]["subject"]["reference"] = "urn:uuid:missing"
    ann = json.loads((HERE / "data/annotated_variants.json").read_text())
    vcf_lines = [l for l in (HERE / "demo_patient.vcf").read_text().splitlines()
                     if not l.startswith("#")]
    alerts = pd.read_csv(HERE / "alerts.csv")
    s = json.loads((HERE / "summary.json").read_text())
    html = (HERE / "clinician_report.html").read_text()
    assert "not for clinical use" in html and "plain language" in html, "clinician report carries disclaimer + patient section"
