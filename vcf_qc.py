"""Read a single-sample VCF (plain or .gz) and apply variant QC gates.

Each call is checked against explicit thresholds, and every rejected call is
kept with the reasons, so the QC report shows what was left out and why.

Multi-allelic records (ALT = "C,T") are split into one call per ALT allele that
the sample's GT carries, the way ``bcftools norm -m-`` does. Each split call
keeps the original GT and AD, records which allele it is (``alt_index``) and
gets a per-allele genotype (``allele_gt``: 0/1 heterozygous or 1/1 homozygous),
so a 1/2 call yields two heterozygous calls and AD = 30,0,25 at GT 0/2 is read
as 25 of 55 reads for the second ALT allele.
"""
import gzip
from pathlib import Path

QC_THRESHOLDS = {
    "filter": "PASS",      # VCF FILTER must be PASS
    "min_dp": 20,          # read depth at the site
    "min_gq": 30,          # genotype quality (Phred)
    "min_vaf_het": 0.20,   # alt-allele fraction for a heterozygous call
    "max_vaf_het": 0.80,   # above this a heterozygous call is likely a genotyping artifact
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
            base = {"chrom": cols[0], "pos": int(cols[1]), "id": cols[2],
                    "ref": cols[3], "filter": cols[6], "info": info,
                    "sample": dict(zip(fmt, values, strict=False))}
            calls.extend(split_alleles(base, cols[4].split(",")))
    return sample, calls


def gt_alleles(gt):
    """GT string -> list of allele indexes (None for '.')."""
    return [None if a == "." else _number(a) for a in gt.replace("|", "/").split("/")] if gt else []


def split_alleles(base, alts):
    """One call per ALT allele carried in GT; a call with no ALT in GT stays as one record."""
    alleles = gt_alleles(base["sample"].get("GT", ""))
    carried = sorted({a for a in alleles if a})
    multi = len(alts) > 1
    if not carried:
        return [{**base, "alt": ",".join(alts), "alt_index": 1, "allele_gt": None, "multiallelic": multi}]
    out = []
    for idx in carried:
        if idx > len(alts):
            continue
        hom = all(a == idx for a in alleles)
        out.append({**base, "alt": alts[idx - 1], "alt_index": idx,
                    "allele_gt": "1/1" if hom else "0/1", "multiallelic": multi})
    return out


def _number(value, cast=int):
    try:
        return cast(value)
    except (TypeError, ValueError):
        return None


def vaf(call):
    """Fraction of reads carrying this call's ALT allele, over all alleles in AD."""
    ad = call["sample"].get("AD")
    if not ad or "," not in ad:
        return None
    depths = [_number(x) for x in ad.split(",")]
    idx = call.get("alt_index", 1)
    if idx >= len(depths) or any(d is None for d in depths):
        return None
    total = sum(d for d in depths if d is not None)
    alt = depths[idx]
    if total == 0 or alt is None:
        return None
    return alt / total


def allele_gt(call):
    """Per-allele genotype for this call's ALT allele: '0/1', '1/1' or None if not carried."""
    if "allele_gt" in call:
        return call["allele_gt"]
    alleles = gt_alleles(call["sample"].get("GT", ""))
    idx = call.get("alt_index", 1)
    if idx not in alleles:
        return None
    return "1/1" if all(a == idx for a in alleles) else "0/1"


def qc_reasons(call, t=QC_THRESHOLDS):
    """Reasons a call fails QC; an empty list means it passes."""
    reasons = []
    gt = call["sample"].get("GT", "")
    if call["filter"] != t["filter"]:
        reasons.append(f"FILTER={call['filter']}")
    zyg = allele_gt(call)
    if zyg is None:
        reasons.append(f"GT={gt or 'missing'} (no alt allele)")
    dp = _number(call["sample"].get("DP"))
    if dp is None or dp < t["min_dp"]:
        reasons.append(f"DP={dp} < {t['min_dp']}")
    gq = _number(call["sample"].get("GQ"))
    if gq is None or gq < t["min_gq"]:
        reasons.append(f"GQ={gq} < {t['min_gq']}")
    f = vaf(call)
    het = zyg != "1/1"
    floor = t["min_vaf_het"] if het else t["min_vaf_hom"]
    if f is None or f < floor:
        reasons.append(f"VAF={None if f is None else round(f, 3)} < {floor}")
    elif het and f > t["max_vaf_het"]:
        reasons.append(f"VAF={round(f, 3)} > {t['max_vaf_het']} for a heterozygous call "
                       "(likely genotyping artifact)")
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
