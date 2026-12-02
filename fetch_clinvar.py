"""Fetch real ClinVar variants for BRCA1 and TP53 via NCBI E-utilities.

Alleles come from each record's canonical SPDI (sequence:position:deleted:
inserted), converted to VCF representation (POS = SPDI position + 1).
Selection prefers higher ClinVar review status. Every selected variant keeps
its ClinVar accession, review status and SPDI as provenance; the raw search
is cached as a dated snapshot.
"""
import json
import time
from datetime import datetime, timezone
from pathlib import Path

import requests

HERE = Path(__file__).parent
DATA = HERE / "data"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
HEADERS = {"User-Agent": "biomedical-informatics-portfolio/1.0 (educational)"}
REVIEW_RANK = {"practice guideline": 5, "reviewed by expert panel": 4,
               "criteria provided, multiple submitters, no conflicts": 3,
               "criteria provided, multiple submitters": 3,
               "criteria provided, single submitter": 2,
               "criteria provided, conflicting classifications": 1}


def get_json(path, params, retries=4):
    for attempt in range(retries):
        try:
            r = requests.get(f"{EUTILS}/{path}", params={**params, "retmode": "json"},
                             headers=HEADERS, timeout=60)
            r.raise_for_status()
            return r.json()
        except requests.RequestException:
            if attempt == retries - 1:
                raise
            time.sleep(2 * (attempt + 1))


def search_ids(term, retmax=120):
    j = get_json("esearch.fcgi", {"db": "clinvar", "term": term, "retmax": retmax})
    return j["esearchresult"]["idlist"]


def summaries(ids):
    out = []
    for i in range(0, len(ids), 40):
        j = get_json("esummary.fcgi", {"db": "clinvar", "id": ",".join(ids[i:i + 40])})
        res = j.get("result", {})
        for uid in res.get("uids", []):
            out.append(res[uid])
        time.sleep(0.4)
    return out


def extract(rec):
    vs = rec.get("variation_set", [{}])[0]
    spdi = vs.get("canonical_spdi", "")
    parts = spdi.split(":")
    if len(parts) != 4:
        return None
    seq, pos0, deleted, inserted = parts
    if not deleted or not inserted:
        return None  # keep SNV / deletion / delins with an anchor base
    germ = rec.get("germline_classification", {})
    genes = [g.get("symbol") for g in rec.get("genes", [])]
    locs = vs.get("variation_loc", [])
    grch38 = next((l for l in locs if l.get("assembly_name") == "GRCh38"), {})
    return {
        "clinvar_uid": rec.get("uid"),
        "accession": rec.get("accession"),
        "accession_version": rec.get("accession_version"),
        "title": rec.get("title"),
        "gene": genes[0] if genes else None,
        "chrom": grch38.get("chr"),
        "pos_grch38": int(pos0) + 1,
        "ref": deleted, "alt": inserted,
        "spdi": spdi,
        "refseq_chrom": seq,
        "cdna_change": vs.get("cdna_change", ""),
        "protein_change": rec.get("protein_change", ""),
        "clinical_significance": germ.get("description", ""),
        "review_status": germ.get("review_status", ""),
        "review_rank": REVIEW_RANK.get(germ.get("review_status", "").lower(), 0),
        "last_evaluated": germ.get("last_evaluated", ""),
        "variation_type": vs.get("variant_type", ""),
        "molecular_consequence": rec.get("molecular_consequence_list", []),
    }


def pick(records, gene, wanted, n):
    cands = []
    for rec in records:
        v = extract(rec)
        if not v or v["gene"] != gene:
            continue
        sig = v["clinical_significance"].lower()
        ok = (wanted == "pathogenic" and "pathogenic" in sig and "benign" not in sig) or \
             (wanted == "benign" and "benign" in sig and "pathogenic" not in sig) or \
             (wanted == "vus" and "uncertain" in sig)
        if ok:
            cands.append(v)
    cands.sort(key=lambda v: (-v["review_rank"], v["pos_grch38"]))
    picked, seen = [], set()
    for v in cands:
        key = (v["pos_grch38"], v["ref"], v["alt"])
        if key in seen:
            continue
        seen.add(key); picked.append(v)
        if len(picked) >= n:
            break
    return picked


def main():
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    queries = {
        "BRCA1_pathogenic": "BRCA1[gene] AND pathogenic",
        "TP53_pathogenic": "TP53[gene] AND pathogenic",
        "BRCA1_benign": "BRCA1[gene] AND benign",
        "TP53_vus": "TP53[gene] AND \"uncertain significance\"",
        "BRCA1_vus": "BRCA1[gene] AND \"uncertain significance\"",
    }
    plan = [("BRCA1_pathogenic", "BRCA1", "pathogenic", 7),
            ("TP53_pathogenic", "TP53", "pathogenic", 6),
            ("BRCA1_benign", "BRCA1", "benign", 4),
            ("BRCA1_vus", "BRCA1", "vus", 2),
            ("TP53_vus", "TP53", "vus", 2)]
    selected, cache = [], {}
    for key, gene, sig, n in plan:
        ids = search_ids(queries[key])
        recs = summaries(ids)
        cache[key] = {"n_ids": len(ids), "n_summaries": len(recs)}
        got = pick(recs, gene, sig, n)
        print(key, "->", len(got))
        selected.extend(got)
    selected.sort(key=lambda v: (v["gene"], v["pos_grch38"]))
    snapshot = {"fetched_at_utc": stamp, "source": "NCBI ClinVar via E-utilities",
                "queries": queries, "search_cache": cache, "variants": selected}
    (DATA / f"clinvar_snapshot_{stamp}.json").write_text(json.dumps(snapshot, indent=1))
    (DATA / "selected_variants.json").write_text(json.dumps(selected, indent=1))
    print(f"selected {len(selected)} variants; snapshot {stamp}")
    for v in selected:
        print(v["gene"], f"chr{v['chrom']}:{v['pos_grch38']}", v["ref"] + ">" + v["alt"],
              "|", v["clinical_significance"], "|", v["accession_version"],
              "|", v["title"][:60])


if __name__ == "__main__":
    main()
