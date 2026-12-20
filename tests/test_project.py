"""Offline verification tests for the Clinical Genomics FHIR Pipeline."""
import copy
import json
import sys
from pathlib import Path

import pandas as pd
import pytest

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))
from pipeline import (PROFILE_IMPLICATION, PROFILE_VARIANT, SIG_LOINC, ZYGOSITY_LOINC,
                      build_bundle, build_vcf, cds_rules, sig_class, validate_bundle)

# LOINC answer codes as published on loinc.org (checked 2026-12-20).
# 53034-5 allelic state, answer list LL381-5
LOINC_ALLELIC_STATE = {"LA6705-3": "Homozygous", "LA6706-1": "Heterozygous"}
# 53037-8 clinical significance, answer list LL4034-6
LOINC_SIGNIFICANCE = {"LA6668-3": "Pathogenic", "LA26332-9": "Likely pathogenic",
                      "LA26333-7": "Uncertain significance", "LA26334-5": "Likely benign",
                      "LA6675-8": "Benign"}


def fixture(gene, sig):
    return {"gene": gene, "title": "fixture", "accession_version": "VCV000000000.1",
            "clinical_significance": sig, "most_severe_consequence": "missense_variant"}


@pytest.fixture(scope="module")
def bundle():
    return json.loads((HERE / "fhir_bundle.json").read_text())


@pytest.fixture(scope="module")
def annotated():
    return json.loads((HERE / "data/annotated_variants.json").read_text())["variants"]


def observations(bundle, profile):
    return [e["resource"] for e in bundle["entry"]
            if e["resource"]["resourceType"] == "Observation"
            and profile in e["resource"].get("meta", {}).get("profile", [])]


def variant_observations(bundle):
    return observations(bundle, PROFILE_VARIANT)


def entry_index(bundle, profile):
    return next(i for i, e in enumerate(bundle["entry"])
                if profile in e["resource"].get("meta", {}).get("profile", []))


def component_value(obs, loinc):
    for c in obs["component"]:
        if c["code"]["coding"][0]["code"] == loinc:
            return c
    return None


def test_01_significance_class_p_lp():
    assert sig_class("Pathogenic") == "P/LP"


def test_02_significance_class_vus():
    assert sig_class("Uncertain significance") == "VUS"


def test_03_significance_class_b_lb():
    assert sig_class("Likely benign") == "B/LB"


def test_04_r1_fires_for_brca1_p():
    a = cds_rules([fixture("BRCA1", "Pathogenic")])[0]
    assert a["rule"] == "R1-BRCA1-PLP" and a["severity"] == "high"


def test_05_r2_fires_for_tp53_lp():
    a = cds_rules([fixture("TP53", "Likely pathogenic")])[0]
    assert a["rule"] == "R2-TP53-PLP" and "Li-Fraumeni" in a["action"]


def test_06_r3_keeps_vus_out_of_clinical_action():
    a = cds_rules([fixture("BRCA1", "Uncertain significance")])[0]
    assert a["rule"] == "R3-VUS-REVIEW" and "No clinical action" in a["action"]


def test_07_r4_benign_produces_no_alert():
    a = cds_rules([fixture("TP53", "Benign")])[0]
    assert a["severity"] == "low"


def test_08_delivered_bundle_validates(bundle):
    v = validate_bundle(bundle)
    assert v["valid"], v["errors"]


def test_09_six_variants_and_six_implications(bundle):
    assert len(observations(bundle, PROFILE_VARIANT)) == 6
    assert len(observations(bundle, PROFILE_IMPLICATION)) == 6


def test_10_five_cds_detectedissues(bundle):
    assert validate_bundle(bundle)["resource_counts"].get("DetectedIssue") == 5


def test_11_validator_catches_a_missing_significance_component(bundle):
    broken = copy.deepcopy(bundle)
    i = entry_index(bundle, PROFILE_IMPLICATION)
    broken["entry"][i]["resource"]["component"] = [
        c for c in broken["entry"][i]["resource"]["component"]
        if c["code"]["coding"][0]["code"] != "53037-8"]
    assert not validate_bundle(broken)["valid"]


def test_12_validator_catches_an_unresolved_reference(bundle):
    broken = copy.deepcopy(bundle)
    i = entry_index(bundle, PROFILE_VARIANT)
    broken["entry"][i]["resource"]["subject"]["reference"] = "urn:uuid:missing"
    assert not validate_bundle(broken)["valid"]


def test_13_21_real_variants_all_vep_annotated(annotated):
    assert len(annotated) == 21 and all(x["vep_annotated"] for x in annotated)


def test_14_every_variant_carries_a_clinvar_accession(annotated):
    assert all(x["accession_version"].startswith("VCV") for x in annotated)


def test_15_vcf_carries_six_demo_calls():
    vcf_lines = [l for l in (HERE / "demo_patient.vcf").read_text().splitlines()
                 if not l.startswith("#")]
    assert len(vcf_lines) == 6


def test_16_three_high_alerts_in_csv():
    alerts = pd.read_csv(HERE / "alerts.csv")
    assert (alerts["severity"] == "high").sum() == 3


def test_17_summary_reconciles():
    s = json.loads((HERE / "summary.json").read_text())
    assert s["bundle_valid"] and s["carried_plp"] == 3


def test_18_clinician_report_carries_disclaimer_patient_section():
    html = (HERE / "clinician_report.html").read_text()
    assert "not for clinical use" in html and "plain language" in html


def test_19_zygosity_codes_match_loinc():
    for gt, (code, display) in ZYGOSITY_LOINC.items():
        assert LOINC_ALLELIC_STATE[code] == display, gt
    assert ZYGOSITY_LOINC["0/1"][1] == "Heterozygous"
    assert ZYGOSITY_LOINC["1/1"][1] == "Homozygous"


def test_20_significance_codes_match_loinc():
    for sig, (code, display) in SIG_LOINC.items():
        assert LOINC_SIGNIFICANCE[code] == display, sig


def test_21_bundle_zygosity_matches_vcf_genotype(bundle):
    calls = {}
    for line in (HERE / "demo_patient.vcf").read_text().splitlines():
        if not line.startswith("#"):
            cols = line.split("\t")
            calls[cols[2]] = cols[9]
    for obs in variant_observations(bundle):
        accession = next(a for a in calls if a in obs["note"][0]["text"])
        state = component_value(obs, "53034-5")["valueCodeableConcept"]["coding"][0]
        assert state["code"] == ZYGOSITY_LOINC[calls[accession]][0], accession


def test_22_reference_sequence_and_alleles_are_separate_components(bundle):
    for obs in variant_observations(bundle):
        refseq = component_value(obs, "48013-7")
        assert refseq and refseq["valueCodeableConcept"]["coding"][0]["code"].startswith("NC_")
        assert component_value(obs, "69547-8")["valueString"]
        assert component_value(obs, "69551-0")["valueString"]


def test_23_no_null_values_in_bundle(bundle):
    def walk(node):
        if isinstance(node, dict):
            for v in node.values():
                assert v is not None, "FHIR JSON must not contain null"
                walk(v)
        elif isinstance(node, list):
            for v in node:
                walk(v)
    walk(bundle)


def test_24_every_implication_derives_from_a_variant_in_the_bundle(bundle):
    urls = {e["fullUrl"] for e in bundle["entry"]
            if PROFILE_VARIANT in e["resource"].get("meta", {}).get("profile", [])}
    for obs in observations(bundle, PROFILE_IMPLICATION):
        assert obs["derivedFrom"][0]["reference"] in urls


def test_25_hgvs_components_are_coded(bundle):
    for obs in variant_observations(bundle):
        c = component_value(obs, "48004-6")
        assert c["valueCodeableConcept"]["coding"][0]["system"] == "http://varnomen.hgvs.org"


def test_26_bundle_is_reproducible():
    ann = json.loads((HERE / "data/annotated_variants.json").read_text())
    from pipeline import CARRIED
    _, carried = build_vcf(ann["variants"], CARRIED)
    alerts = cds_rules(carried)
    a = build_bundle(carried, alerts, "2026-12-02T08:39:37Z")
    b = build_bundle(carried, alerts, "2026-12-02T08:39:37Z")
    assert a == b


def test_27_validator_rejects_an_observation_without_a_profile(bundle):
    broken = copy.deepcopy(bundle)
    i = entry_index(bundle, PROFILE_VARIANT)
    del broken["entry"][i]["resource"]["meta"]
    assert not validate_bundle(broken)["valid"]


def test_28_hgvs_uses_refseq_accessions(bundle):
    for obs in variant_observations(bundle):
        assert component_value(obs, "48004-6")["valueCodeableConcept"]["coding"][0]["code"].startswith("NM_")
        p = component_value(obs, "48005-3")
        if p:
            assert p["valueCodeableConcept"]["coding"][0]["code"].startswith("NP_")
