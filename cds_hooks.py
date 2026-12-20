"""CDS Hooks service: CYP2C19 genotype and clopidogrel (CPIC 2022).

The service answers the ``order-sign`` hook. When a draft MedicationRequest
for clopidogrel is about to be signed and the patient has a CYP2C19 diplotype
on record, it returns the CPIC recommendation for that phenotype as a card,
with suggestions to replace clopidogrel with prasugrel or ticagrelor.

Rules live in ``cds/cpic_cyp2c19_clopidogrel.json`` so that the evidence and
the code are versioned separately.

Run locally::

    uvicorn cds_hooks:app --port 8085
"""

from __future__ import annotations

import json
import os
import re
import uuid
from pathlib import Path
from typing import Any

from fastapi import FastAPI, HTTPException
from fastapi.middleware.cors import CORSMiddleware

RULES_PATH = Path(__file__).with_name("cds") / "cpic_cyp2c19_clopidogrel.json"
SERVICE_ID = "cyp2c19-clopidogrel"
LOINC = "http://loinc.org"
GENOTYPE_LOINC = "84413-4"  # Genotype display name
GENE_STUDIED_LOINC = "48018-6"  # Gene studied [ID]
CYP2C19_HGNC = "HGNC:2621"
# Star alleles, including legacy sub-allele letters (*2A) and PharmVar
# sub-allele numbers (*2.001); both reduce to the core allele (*2).
DIPLOTYPE_RE = re.compile(
    r"\*(\d+)(?:[a-z]|\.\d{3})?\s*/\s*\*(\d+)(?:[a-z]|\.\d{3})?", re.IGNORECASE
)


def load_rules(path: Path = RULES_PATH) -> dict[str, Any]:
    with path.open(encoding="utf-8") as fh:
        rules: dict[str, Any] = json.load(fh)
    return rules


RULES = load_rules()

DISCOVERY = {
    "services": [
        {
            "hook": "order-sign",
            "id": SERVICE_ID,
            "title": "CYP2C19 and clopidogrel",
            "description": (
                "Checks a draft clopidogrel order against the patient's CYP2C19 "
                "diplotype using the CPIC 2022 guideline."
            ),
            "prefetch": {
                "patient": "Patient/{{context.patientId}}",
                "cyp2c19": f"Observation?patient={{{{context.patientId}}}}&code={LOINC}|{GENOTYPE_LOINC}",
            },
            "usageRequirements": "Expects CYP2C19 genotype Observations (LOINC 84413-4).",
        }
    ]
}


# ---------------------------------------------------------------- helpers
def _codings(concept: dict[str, Any] | None) -> list[dict[str, Any]]:
    return list((concept or {}).get("coding") or [])


def _concept_text(concept: dict[str, Any] | None) -> str:
    parts = [(concept or {}).get("text") or ""]
    parts += [c.get("display") or "" for c in _codings(concept)]
    return " ".join(parts).lower()


def is_clopidogrel(med_request: dict[str, Any], rules: dict[str, Any] = RULES) -> bool:
    concept = med_request.get("medicationCodeableConcept")
    codes = set(rules["rxnorm"]["clopidogrel"])
    for c in _codings(concept):
        if c.get("system") == rules["rxnorm"]["system"] and c.get("code") in codes:
            return True
    return "clopidogrel" in _concept_text(concept)


def _bundle_resources(bundle: dict[str, Any] | None) -> list[dict[str, Any]]:
    if not bundle:
        return []
    if bundle.get("resourceType") != "Bundle":
        return [bundle]
    return [e["resource"] for e in bundle.get("entry", []) if "resource" in e]


def _is_cyp2c19(obs: dict[str, Any]) -> bool:
    for comp in obs.get("component", []):
        code = comp.get("code")
        if any(c.get("code") == GENE_STUDIED_LOINC for c in _codings(code)):
            value = comp.get("valueCodeableConcept")
            if any(c.get("code") == CYP2C19_HGNC for c in _codings(value)):
                return True
            if "cyp2c19" in _concept_text(value):
                return True
    return "cyp2c19" in _concept_text(obs.get("valueCodeableConcept"))


def normalise_diplotype(text: str) -> str | None:
    match = DIPLOTYPE_RE.search(text)
    if not match:
        return None
    a, b = sorted(match.groups(), key=int)
    return f"*{a}/*{b}"


def find_diplotype(prefetch_bundle: dict[str, Any] | None) -> str | None:
    """Return the newest final CYP2C19 diplotype in the prefetch, if any."""
    candidates = []
    for obs in _bundle_resources(prefetch_bundle):
        if obs.get("resourceType") != "Observation":
            continue
        if obs.get("status") not in {"final", "amended", "corrected"}:
            continue
        if not any(c.get("code") == GENOTYPE_LOINC for c in _codings(obs.get("code"))):
            continue
        if not _is_cyp2c19(obs):
            continue
        diplotype = normalise_diplotype(_concept_text(obs.get("valueCodeableConcept")))
        if diplotype:
            candidates.append((obs.get("effectiveDateTime") or obs.get("issued") or "", diplotype))
    if not candidates:
        return None
    return sorted(candidates)[-1][1]


def phenotype_for(diplotype: str, rules: dict[str, Any] = RULES) -> str | None:
    table: dict[str, str] = rules["diplotype_phenotype"]
    return table.get(diplotype)


# ---------------------------------------------------------------- cards
def _source(rules: dict[str, Any]) -> dict[str, str]:
    return {"label": rules["source"]["label"], "url": rules["source"]["url"]}


def _alternative_suggestions(order: dict[str, Any], rules: dict[str, Any]) -> list[dict[str, Any]]:
    suggestions = []
    system = rules["rxnorm"]["system"]
    order_id = order.get("id")
    for name, code in rules["rxnorm"]["alternatives"].items():
        new_order = {
            "resourceType": "MedicationRequest",
            "status": "draft",
            "intent": "order",
            "medicationCodeableConcept": {
                "coding": [{"system": system, "code": code, "display": name}],
                "text": name,
            },
            "subject": order.get("subject"),
        }
        actions: list[dict[str, Any]] = []
        if order_id:
            actions.append({
                "type": "delete",
                "description": "Remove the clopidogrel order",
                "resourceId": f"MedicationRequest/{order_id}",
            })
        actions.append({"type": "create", "description": f"Order {name} instead", "resource": new_order})
        suggestions.append({"label": f"Replace with {name}", "uuid": str(uuid.uuid4()), "actions": actions})
    return suggestions


def build_cards(
    draft_orders: dict[str, Any] | None,
    prefetch_genotype: dict[str, Any] | None,
    rules: dict[str, Any] = RULES,
) -> list[dict[str, Any]]:
    orders = [
        r for r in _bundle_resources(draft_orders)
        if r.get("resourceType") == "MedicationRequest" and is_clopidogrel(r, rules)
    ]
    if not orders:
        return []

    diplotype = find_diplotype(prefetch_genotype)
    if diplotype is None:
        return [{
            "uuid": str(uuid.uuid4()),
            "summary": "No CYP2C19 result on record for this clopidogrel order",
            "indicator": "info",
            "detail": (
                "CPIC recommends using CYP2C19 genotype to guide antiplatelet choice "
                "in ACS/PCI. No final CYP2C19 genotype was found for this patient."
            ),
            "source": _source(rules),
        }]

    phenotype = phenotype_for(diplotype, rules)
    if phenotype is None:
        return [{
            "uuid": str(uuid.uuid4()),
            "summary": f"CYP2C19 {diplotype} is not covered by this rule set",
            "indicator": "info",
            "detail": "Interpret this diplotype with the full CPIC allele function tables.",
            "source": _source(rules),
        }]

    rec = rules["recommendations"].get(phenotype)
    if rec is None:
        return []

    cards = []
    for order in orders:
        cards.append({
            "uuid": str(uuid.uuid4()),
            "summary": rec["summary"],
            "indicator": rec["indicator"],
            "detail": (
                f"CYP2C19 diplotype {diplotype} ({phenotype}). {rec['recommendation']} "
                f"Recommendation strength: {rec['strength']}. {rules['alternatives_caution']} "
                f"Scope: {rules['scope']}"
            ),
            "source": _source(rules),
            "selectionBehavior": "at-most-one",
            "suggestions": _alternative_suggestions(order, rules),
            "overrideReasons": [
                {
                    "code": "contraindicated-alternative",
                    "display": "Prasugrel and ticagrelor are contraindicated",
                },
                {"code": "non-cardiovascular-indication", "display": "Indication is not ACS/PCI"},
            ],
        })
    return cards


# ---------------------------------------------------------------- API
app = FastAPI(title="Genomics CDS Hooks", version=RULES["version"])

# CDS Hooks clients such as the public sandbox call the service from the
# browser, so it has to answer CORS preflight requests.
ALLOWED_ORIGINS = os.environ.get("CDS_ALLOWED_ORIGINS", "https://sandbox.cds-hooks.org").split(",")
app.add_middleware(
    CORSMiddleware,
    allow_origins=ALLOWED_ORIGINS,
    allow_methods=["GET", "POST", "OPTIONS"],
    allow_headers=["Authorization", "Content-Type"],
)


@app.get("/cds-services")
def discovery() -> dict[str, Any]:
    return DISCOVERY


@app.post(f"/cds-services/{SERVICE_ID}")
def order_sign(request: dict[str, Any]) -> dict[str, Any]:
    if request.get("hook") != "order-sign":
        raise HTTPException(status_code=400, detail="This service answers the order-sign hook only")
    context = request.get("context") or {}
    prefetch = request.get("prefetch") or {}
    if "cyp2c19" not in prefetch:
        raise HTTPException(status_code=412, detail="Prefetch 'cyp2c19' is required")
    cards = build_cards(context.get("draftOrders"), prefetch.get("cyp2c19"))
    return {"cards": cards}
