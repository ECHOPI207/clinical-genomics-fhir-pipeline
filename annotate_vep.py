"""Annotate selected variants with Ensembl VEP REST (region/VCF input).

Responses are cached as a dated snapshot. If the API is unreachable and a
previous snapshot exists, the pipeline falls back to it and says so in the
summary — it never invents annotations.
"""
import json
import time
from datetime import datetime, timezone
from pathlib import Path

import requests

HERE = Path(__file__).parent
DATA = HERE / "data"
VEP = "https://rest.ensembl.org/vep/human/region?hgvs=1"


def vcf_line(v):
    return f"{v['chrom']} {v['pos_grch38']} . {v['ref']} {v['alt']} . . ."


def call_vep(lines, retries=3, batch=5):
    headers = {"Content-Type": "application/json", "Accept": "application/json"}
    results = []
    for i in range(0, len(lines), batch):
        chunk = lines[i:i + batch]
        for attempt in range(retries):
            try:
                r = requests.post(VEP, headers=headers,
                                  json={"variants": chunk}, timeout=240)
                r.raise_for_status()
                results.extend(r.json())
                break
            except requests.RequestException:
                if attempt == retries - 1:
                    raise
                time.sleep(5 * (attempt + 1))
        print(f"VEP batch {i // batch + 1}: {len(chunk)} variants ok")
        time.sleep(1)
    return results


def simplify(variant, vep):
    """Merge one ClinVar variant with its VEP record."""
    tcs = vep.get("transcript_consequences", []) if vep else []
    mane = {"BRCA1": "ENST00000357654", "TP53": "ENST00000269305"}
    canonical = next((t for t in tcs
                      if t.get("transcript_id", "").startswith(mane.get(variant["gene"], "\0"))),
                     next((t for t in tcs if t.get("canonical") == 1),
                          tcs[0] if tcs else {}))
    colocated = vep.get("colocated_variants", []) if vep else []
    clin_sig = []
    for c in colocated:
        clin_sig.extend(c.get("clin_sig", []))
    return {
        **variant,
        "vep_input": vep.get("input") if vep else None,
        "most_severe_consequence": vep.get("most_severe_consequence") if vep else None,
        "gene_symbol_vep": canonical.get("gene_symbol"),
        "transcript_id": canonical.get("transcript_id"),
        "hgvsc": canonical.get("hgvsc"),
        "hgvsp": canonical.get("hgvsp"),
        "impact": canonical.get("impact"),
        "consequence_terms": canonical.get("consequence_terms", []),
        "sift_prediction": canonical.get("sift_prediction"),
        "polyphen_prediction": canonical.get("polyphen_prediction"),
        "colocated_clin_sig": sorted(set(clin_sig)),
        "vep_annotated": bool(vep),
    }


def main():
    variants = json.loads((DATA / "selected_variants.json").read_text())
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    cache_path = DATA / f"vep_snapshot_{stamp}.json"
    try:
        results = call_vep([vcf_line(v) for v in variants])
        source = "live Ensembl VEP REST"
        cache_path.write_text(json.dumps(
            {"fetched_at_utc": stamp, "endpoint": VEP, "results": results}, indent=1))
    except Exception as e:  # honest fallback to any earlier snapshot
        prior = sorted(DATA.glob("vep_snapshot_*.json"))
        if not prior:
            raise RuntimeError(f"VEP unreachable and no cached snapshot: {e}")
        results = json.loads(prior[-1].read_text())["results"]
        source = f"cached snapshot {prior[-1].name} (live call failed: {e})"
    by_input = {r.get("input"): r for r in results}
    annotated = [simplify(v, by_input.get(vcf_line(v))) for v in variants]
    (DATA / "annotated_variants.json").write_text(json.dumps(
        {"annotated_at_utc": stamp, "vep_source": source, "variants": annotated}, indent=1))
    n = sum(a["vep_annotated"] for a in annotated)
    print(f"VEP source: {source}; annotated {n}/{len(annotated)}")
    for a in annotated:
        print(a["gene"], a["title"][:52], "|", a["most_severe_consequence"],
              "|", a["hgvsp"] or "-", "| ClinVar:", a["clinical_significance"])


if __name__ == "__main__":
    main()
