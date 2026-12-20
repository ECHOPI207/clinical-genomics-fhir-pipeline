import copy
import json
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

import cds_hooks

ROOT = Path(__file__).resolve().parents[1]
EXAMPLE = json.loads((ROOT / "cds" / "examples" / "order-sign-poor-metabolizer.json").read_text())
client = TestClient(cds_hooks.app)


def request_with(diplotype=None, *, med=None, status="final", extra=None):
    req = copy.deepcopy(EXAMPLE)
    entries = req["prefetch"]["cyp2c19"]["entry"]
    if diplotype is None:
        entries.clear()
    else:
        obs = entries[0]["resource"]
        obs["valueCodeableConcept"]["text"] = f"CYP2C19 {diplotype}"
        obs["status"] = status
    if extra:
        entries.append({"resource": extra})
    if med is not None:
        req["context"]["draftOrders"]["entry"][0]["resource"]["medicationCodeableConcept"] = med
    return req


def cards(req):
    resp = client.post(f"/cds-services/{cds_hooks.SERVICE_ID}", json=req)
    assert resp.status_code == 200
    return resp.json()["cards"]


def test_discovery_lists_service():
    body = client.get("/cds-services").json()
    svc = body["services"][0]
    assert svc["id"] == cds_hooks.SERVICE_ID
    assert svc["hook"] == "order-sign"
    assert "cyp2c19" in svc["prefetch"]


@pytest.mark.parametrize(
    "diplotype,indicator",
    [("*2/*2", "critical"), ("*2/*3", "critical"), ("*1/*2", "warning"), ("*2/*17", "warning")],
)
def test_actionable_phenotypes(diplotype, indicator):
    out = cards(request_with(diplotype))
    assert len(out) == 1
    assert out[0]["indicator"] == indicator
    assert diplotype in out[0]["detail"]
    assert out[0]["source"]["url"].startswith("https://pmc.ncbi.nlm.nih.gov/")


@pytest.mark.parametrize("diplotype", ["*1/*1", "*1/*17", "*17/*17"])
def test_no_card_for_normal_rapid_ultrarapid(diplotype):
    assert cards(request_with(diplotype)) == []


def test_diplotype_order_is_normalised():
    assert cds_hooks.normalise_diplotype("cyp2c19 *2/*1") == "*1/*2"
    assert cards(request_with("*17/*2"))[0]["indicator"] == "warning"


def test_suggestions_replace_clopidogrel():
    card = cards(request_with("*2/*2"))[0]
    labels = {s["label"] for s in card["suggestions"]}
    assert labels == {"Replace with ticagrelor", "Replace with prasugrel"}
    actions = card["suggestions"][0]["actions"]
    assert actions[0] == {
        "type": "delete",
        "description": "Remove the clopidogrel order",
        "resourceId": "MedicationRequest/clopi-1",
    }
    created = actions[1]["resource"]["medicationCodeableConcept"]["coding"][0]
    assert created["system"] == "http://www.nlm.nih.gov/research/umls/rxnorm"
    assert created["code"] in {"1116632", "613391"}


def test_info_card_when_no_genotype():
    out = cards(request_with(None))
    assert [c["indicator"] for c in out] == ["info"]


def test_preliminary_result_is_ignored():
    out = cards(request_with("*2/*2", status="preliminary"))
    assert out[0]["indicator"] == "info"


def test_newest_result_wins():
    newer = copy.deepcopy(EXAMPLE["prefetch"]["cyp2c19"]["entry"][0]["resource"])
    newer["effectiveDateTime"] = "2026-12-01T09:00:00Z"
    newer["valueCodeableConcept"]["text"] = "CYP2C19 *1/*1"
    assert cards(request_with("*2/*2", extra=newer)) == []


def test_other_gene_genotype_is_ignored():
    other = copy.deepcopy(EXAMPLE["prefetch"]["cyp2c19"]["entry"][0]["resource"])
    other["valueCodeableConcept"]["text"] = "CYP2D6 *4/*4"
    other["component"][0]["valueCodeableConcept"] = {"coding": [{"code": "HGNC:2625", "display": "CYP2D6"}]}
    other["effectiveDateTime"] = "2026-12-05T09:00:00Z"
    assert cards(request_with("*2/*2", extra=other))[0]["indicator"] == "critical"


def test_unknown_diplotype_gets_info_card():
    out = cards(request_with("*4/*4"))
    assert out[0]["indicator"] == "info"
    assert "not covered" in out[0]["summary"]


def test_non_clopidogrel_order_gets_no_card():
    med = {"coding": [{"system": "http://www.nlm.nih.gov/research/umls/rxnorm", "code": "1116632", "display": "ticagrelor"}]}
    assert cards(request_with("*2/*2", med=med)) == []


def test_clopidogrel_matched_by_text():
    med = {"text": "Clopidogrel 75 mg oral tablet"}
    assert cards(request_with("*2/*2", med=med))[0]["indicator"] == "critical"


def test_wrong_hook_rejected():
    req = request_with("*2/*2")
    req["hook"] = "patient-view"
    assert client.post(f"/cds-services/{cds_hooks.SERVICE_ID}", json=req).status_code == 400


def test_missing_prefetch_rejected():
    req = request_with("*2/*2")
    del req["prefetch"]
    assert client.post(f"/cds-services/{cds_hooks.SERVICE_ID}", json=req).status_code == 412


def test_rules_cover_cpic_table():
    rules = cds_hooks.load_rules()
    pheno = rules["diplotype_phenotype"]
    assert pheno["*1/*1"] == "Normal metabolizer"
    assert pheno["*2/*2"] == "Poor metabolizer"
    assert pheno["*1/*17"] == "Rapid metabolizer"
    assert set(pheno.values()) <= set(rules["recommendations"])


@pytest.mark.parametrize("text", ["CYP2C19 *2A/*1", "CYP2C19 *1/*2.001", "cyp2c19 *2B / *1"])
def test_sub_alleles_reduce_to_core_allele(text):
    assert cds_hooks.normalise_diplotype(text) == "*1/*2"


def test_card_warns_about_alternative_contraindications():
    detail = cards(request_with("*2/*2"))[0]["detail"]
    assert "prior stroke or TIA" in detail
    assert "intracranial hemorrhage" in detail


def test_cors_preflight_from_the_sandbox():
    resp = client.options(
        f"/cds-services/{cds_hooks.SERVICE_ID}",
        headers={"Origin": "https://sandbox.cds-hooks.org",
                 "Access-Control-Request-Method": "POST",
                 "Access-Control-Request-Headers": "content-type"},
    )
    assert resp.status_code == 200
    assert resp.headers["access-control-allow-origin"] == "https://sandbox.cds-hooks.org"


def test_cors_rejects_other_origins():
    resp = client.get("/cds-services", headers={"Origin": "https://example.org"})
    assert "access-control-allow-origin" not in resp.headers
