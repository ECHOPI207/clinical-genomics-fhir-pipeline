import json
import time
import uuid
from pathlib import Path

import jwt
import pytest
from cryptography.hazmat.primitives.asymmetric import ec
from fastapi.testclient import TestClient

import cds_hooks
import pgx

HERE = Path(__file__).resolve().parents[1]


def _call(pos, ref, alt, gt="0/1"):
    return {"chrom": "chr10", "pos": pos, "ref": ref, "alt": alt, "allele_gt": gt}


STAR2, STAR3, STAR17 = (94781859, "G", "A"), (94780653, "G", "A"), (94761900, "C", "T")


@pytest.mark.parametrize("calls, diplotype", [
    ([], "*1/*1"),
    ([_call(*STAR2)], "*1/*2"),
    ([_call(*STAR2, gt="1/1")], "*2/*2"),
    ([_call(*STAR2), _call(*STAR3)], "*2/*3"),
    ([_call(*STAR17)], "*1/*17"),
    ([_call(*STAR17, gt="1/1")], "*17/*17"),
    ([_call(*STAR2), _call(*STAR17)], "*2/*17"),
])
def test_star_alleles_from_core_variants(calls, diplotype):
    assert pgx.call_cyp2c19(calls)["diplotype"] == diplotype


def test_three_allele_copies_are_indeterminate():
    result = pgx.call_cyp2c19([_call(*STAR2, gt="1/1"), _call(*STAR17)])
    assert result["diplotype"] is None and result["status"] == "indeterminate"


def test_pipeline_bundle_holds_the_genotype():
    bundle = json.loads((HERE / "fhir_bundle.json").read_text())
    obs = [e["resource"] for e in bundle["entry"] if e["resource"]["id"] == "genotype-cyp2c19"]
    assert len(obs) == 1
    assert obs[0]["valueCodeableConcept"]["text"] == "CYP2C19 *1/*2"
    assert obs[0]["meta"]["profile"][0].endswith("/genotype")
    report = next(e["resource"] for e in bundle["entry"] if e["resource"]["resourceType"] == "DiagnosticReport")
    assert any(r["reference"].endswith(
        next(e["fullUrl"] for e in bundle["entry"] if e["resource"]["id"] == "genotype-cyp2c19"))
        for r in report["result"])


def _order():
    return {"resourceType": "MedicationRequest", "id": "clopi-1", "status": "draft", "intent": "order",
            "medicationCodeableConcept": {"coding": [{"system": "http://www.nlm.nih.gov/research/umls/rxnorm",
                                                      "code": "32968", "display": "clopidogrel"}]},
            "subject": {"reference": "Patient/demo-patient-001"}}


def test_end_to_end_pipeline_genotype_reaches_the_cds_card():
    """VCF -> pipeline genotype Observation -> CDS Hooks prefetch -> warning card."""
    bundle = json.loads((HERE / "fhir_bundle.json").read_text())
    req = cds_hooks.order_sign_request(bundle, _order())
    resp = TestClient(cds_hooks.app).post(f"/cds-services/{cds_hooks.SERVICE_ID}", json=req)
    cards = resp.json()["cards"]
    assert resp.status_code == 200
    assert [c["indicator"] for c in cards] == ["warning"]
    assert "*1/*2" in cards[0]["detail"] and "Intermediate metabolizer" in cards[0]["detail"]


# ------------------------------------------------------------------ JWT
ISS = "https://ehr.example.org"
JWKS_URL = "https://ehr.example.org/.well-known/jwks.json"
URL = f"http://testserver/cds-services/{cds_hooks.SERVICE_ID}"


@pytest.fixture
def signing(monkeypatch):
    key = ec.generate_private_key(ec.SECP384R1())
    public_jwk = json.loads(jwt.algorithms.ECAlgorithm.to_jwk(key.public_key()))
    public_jwk.update({"kid": "k1", "alg": "ES384", "use": "sig"})

    class FakeClient:
        def get_signing_key_from_jwt(self, token):
            return jwt.PyJWK(public_jwk)

    monkeypatch.setenv("CDS_TRUSTED_ISSUERS", json.dumps({ISS: JWKS_URL}))
    monkeypatch.delenv("CDS_SERVICE_BASE_URL", raising=False)
    monkeypatch.setattr(cds_hooks, "jwks_client", lambda url: FakeClient())

    def make(**overrides):
        now = int(time.time())
        claims = {"iss": ISS, "aud": URL, "iat": now, "exp": now + 300, "jti": str(uuid.uuid4())}
        claims.update(overrides)
        jku = claims.pop("_jku", JWKS_URL)
        headers = {"kid": "k1", "jku": jku}
        return jwt.encode(claims, key, algorithm="ES384", headers=headers)
    return make


def _post(token=None):
    bundle = json.loads((HERE / "fhir_bundle.json").read_text())
    headers = {"Authorization": f"Bearer {token}"} if token else {}
    return TestClient(cds_hooks.app).post(f"/cds-services/{cds_hooks.SERVICE_ID}",
                                          json=cds_hooks.order_sign_request(bundle, _order()), headers=headers)


def test_valid_token_is_accepted(signing):
    assert _post(signing()).status_code == 200


def test_missing_token_is_rejected(signing):
    assert _post().status_code == 401


@pytest.mark.parametrize("override", [
    {"iss": "https://evil.example.org"},
    {"aud": "https://other.example.org/cds-services/x"},
    {"exp": int(time.time()) - 10},
    {"_jku": "https://evil.example.org/jwks.json"},
])
def test_bad_tokens_are_rejected(signing, override):
    assert _post(signing(**override)).status_code == 401


def test_replayed_token_is_rejected(signing):
    token = signing()
    assert _post(token).status_code == 200
    assert _post(token).status_code == 401


def test_token_signed_by_another_key_is_rejected(signing):
    other = ec.generate_private_key(ec.SECP384R1())
    now = int(time.time())
    token = jwt.encode({"iss": ISS, "aud": URL, "iat": now, "exp": now + 300, "jti": "x"},
                       other, algorithm="ES384", headers={"kid": "k1"})
    assert _post(token).status_code == 401


def test_service_base_url_sets_the_audience(signing, monkeypatch):
    monkeypatch.setenv("CDS_SERVICE_BASE_URL", "https://cds.example.org/")
    good = signing(aud=f"https://cds.example.org/cds-services/{cds_hooks.SERVICE_ID}")
    assert _post(good).status_code == 200
    assert _post(signing()).status_code == 401
