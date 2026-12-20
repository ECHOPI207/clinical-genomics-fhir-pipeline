"""Read a single-sample VCF (plain or .gz) and apply variant QC gates.

Each call is checked against explicit thresholds, and every rejected call is
kept with the reasons, so the QC report shows what was left out and why.
"""
import gzip
from pathlib import Path

QC_THRESHOLDS = {
    "filter": "PASS",      # VCF FILTER must be PASS
    "min_dp": 20,          # read depth at the site
    "min_gq": 30,          # genotype quality (Phred)
    "min_vaf_het": 0.20,   # alt-allele fraction for a heterozygous call
    "min_vaf_hom": 0.80,   # alt-allele fraction for a homozygous-alt call
}


def _open(path):
    path = Path(path)
    return gzip.open(path, "rt") if path.suffix == ".gz" else open(path)


def read_vcf(path):
    """Return (sample_name, calls); each call carries the sample's FORMAT values."""
    sample, calls = None, []
    with _open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("##") or not line:
                continue
            cols = line.split("\t")
            if line.startswith("#CHROM"):
                sample = cols[9] if len(cols) > 9 else None
                continue
            fmt = cols[8].split(":") if len(cols) > 8 else []
            values = cols[9].split(":") if len(cols) > 9 else []
            info = dict(kv.split("=", 1) if "=" in kv else (kv, True)
                        for kv in cols[7].split(";") if kv and kv != ".")
            calls.append({"chrom": cols[0], "pos": int(cols[1]), "id": cols[2],
                          "ref": cols[3], "alt": cols[4], "filter": cols[6],
                          "info": info, "sample": dict(zip(fmt, values, strict=False))})
    return sample, calls


def _number(value, cast=int):
    try:
        return cast(value)
    except (TypeError, ValueError):
        return None


def vaf(call):
    ad = call["sample"].get("AD")
    if not ad or "," not in ad:
        return None
    ref, alt = (_number(x) for x in ad.split(",")[:2])
    if ref is None or alt is None or ref + alt == 0:
        return None
    return alt / (ref + alt)


def qc_reasons(call, t=QC_THRESHOLDS):
    """Reasons a call fails QC; an empty list means it passes."""
    reasons = []
    gt = call["sample"].get("GT", "")
    if call["filter"] != t["filter"]:
        reasons.append(f"FILTER={call['filter']}")
    if gt in ("", "./.", "0/0", ".|.", "0|0"):
        reasons.append(f"GT={gt or 'missing'} (no alt allele)")
    dp = _number(call["sample"].get("DP"))
    if dp is None or dp < t["min_dp"]:
        reasons.append(f"DP={dp} < {t['min_dp']}")
    gq = _number(call["sample"].get("GQ"))
    if gq is None or gq < t["min_gq"]:
        reasons.append(f"GQ={gq} < {t['min_gq']}")
    f = vaf(call)
    het = gt.replace("|", "/") in ("0/1", "1/0")
    floor = t["min_vaf_het"] if het else t["min_vaf_hom"]
    if f is None or f < floor:
        reasons.append(f"VAF={None if f is None else round(f, 3)} < {floor}")
    return reasons


def apply_qc(calls, t=QC_THRESHOLDS):
    passed, rejected = [], []
    for call in calls:
        reasons = qc_reasons(call, t)
        if reasons:
            rejected.append({**call, "qc_reasons": reasons})
        else:
            passed.append({**call, "vaf": round(vaf(call), 3)})
    return passed, rejected
