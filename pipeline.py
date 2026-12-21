"""Clinical Genomics FHIR Pipeline: VCF -> FHIR Genomics Bundle -> CDS alerts.

Inputs are real ClinVar variants annotated by Ensembl VEP (see
fetch_clinvar.py / annotate_vep.py). The demo patient and genotype
assignments are synthetic and labelled as such everywhere; the variants
themselves, their coordinates, consequences and ClinVar classifications
are real public data with per-variant provenance.

FHIR output follows HL7 Genomics Reporting IG patterns: a DiagnosticReport
(genetics) whose results are variant Observations (LOINC 69548-6) with
gene / HGVS / allelic-state / clinical-significance components, a Specimen,
and DetectedIssue resources carrying the CDS alerts. The bundle is
validated locally; it is never posted to a public server.
"""
import csv
import json
import uuid
from datetime import datetime
from pathlib import Path

HERE = Path(__file__).parent
DATA = HERE / "data"

# Synthetic demo-patient genotype assignments (accession -> genotype).
# The variants are real; which of them this fictional patient "carries"
# is a demonstration assignment, stated in every output.
CARRIED = {
    "VCV005033167.1": "0/1",   # BRCA1 c.4328dup Pathogenic
    "VCV004880627.2": "0/1",   # BRCA1 c.3114del Likely pathogenic
    "VCV004685939.2": "0/1",   # TP53 p.Arg280Ter Pathogenic/Likely pathogenic
    "VCV004935306.1": "0/1",   # BRCA1 c.*88C>T VUS
    "VCV003972466.2": "0/1",   # TP53 p.Asp207Gly VUS
    "VCV004935301.1": "1/1",   # BRCA1 c.*1323A>G Likely benign
}

# LOINC answer codes, checked against loinc.org on 2026-12-20:
#   53037-8 clinical significance, answer list LL4034-6 (ACMG)
#   53034-5 allelic state, answer list LL381-5
SIG_LOINC = {  # LOINC answer list LL4034-6 for 53037-8 clinical significance
    "Pathogenic": ("LA6668-3", "Pathogenic"),
    "Likely pathogenic": ("LA26332-9", "Likely pathogenic"),
    "Pathogenic/Likely pathogenic": ("LA6668-3", "Pathogenic"),
    "Uncertain significance": ("LA26333-7", "Uncertain significance"),
    "Likely benign": ("LA26334-5", "Likely benign"),
    "Benign": ("LA6675-8", "Benign"),
}
ZYGOSITY_LOINC = {  # LOINC answer list LL381-5 for 53034-5 allelic state
    "0/1": ("LA6706-1", "Heterozygous"),
    "1/1": ("LA6705-3", "Homozygous"),
}
REFSEQ_SYSTEM = "http://www.ncbi.nlm.nih.gov/refseq"
# MANE Select RefSeq transcript -> protein accessions for the panel genes.
# HGVS is written on RefSeq accessions (from the ClinVar title); VEP's Ensembl
# HGVS stays in the Observation note.
REFSEQ_PROTEIN = {"NM_007294.4": "NP_009225.1", "NM_000546.6": "NP_000537.3"}
# The HL7 terminology server's HGVS check (official validator, Dec 2026) does
# not accept the p. form of these two BRCA1 frameshifts in any notation tried
# (long, short, predicted). Their protein change stays in the Observation note
# instead of being sent as a coded value the server rejects.
P_HGVS_NOT_CONFIRMED = {"VCV005033167.1", "VCV004880627.2"}
HGNC = {"BRCA1": ("HGNC:1100", "BRCA1"), "TP53": ("HGNC:11998", "TP53")}


def sig_class(sig):
    s = sig.lower()
    if "pathogenic" in s and "benign" not in s:
        return "P/LP"
    if "uncertain" in s:
        return "VUS"
    return "B/LB"


# A low-coverage call that QC must reject: a real Pathogenic BRCA1 variant
# seen in only 9 reads at 11% alt fraction (synthetic demo assignment). It is
# written to the VCF to show that a weak call never reaches the report or CDS.
QC_FAIL_DEMO = {"VCV004890846.1": {"GT": "0/1", "DP": 9, "GQ": 22, "AD": (8, 1)}}

# Pharmacogenomic demo call: CYP2C19*2 (rs4244285, NC_000010.11:g.94781859G>A),
# heterozygous, so the demo patient is CYP2C19 *1/*2 (synthetic demo assignment).
PGX_DEMO = [("10", 94781859, "rs4244285", "G", "A", "GENE=CYP2C19;STAR=*2", "0/1:64:99:31,33")]


def demo_format(accession, gt, index):
    """Deterministic synthetic FORMAT values for the demo patient's calls."""
    if accession in QC_FAIL_DEMO:
        f = QC_FAIL_DEMO[accession]
        return f"{f['GT']}:{f['DP']}:{f['GQ']}:{f['AD'][0]},{f['AD'][1]}"
    dp = 38 + 7 * index
    alt = dp if gt == "1/1" else dp // 2 + index % 3
    return f"{gt}:{dp}:99:{dp - alt},{alt}"


def build_vcf(variants, carried, file_date="20261202"):
    lines = [
        "##fileformat=VCFv4.2",
        f"##fileDate={file_date}",
        "##source=ClinicalGenomicsFHIRPipeline (ClinVar-derived panel, GRCh38)",
        "##reference=GRCh38",
        '##contig=<ID=10,length=133797422>',
        '##contig=<ID=17,length=83257441>',
        '##INFO=<ID=GENE,Number=1,Type=String,Description="Gene symbol">',
        '##INFO=<ID=CLINVAR,Number=1,Type=String,Description="ClinVar accession">',
        '##INFO=<ID=CLNSIG,Number=1,Type=String,Description="ClinVar germline significance">',
        '##INFO=<ID=CSQ,Number=1,Type=String,Description="VEP most severe consequence">',
        '##INFO=<ID=STAR,Number=1,Type=String,Description="Star allele the variant defines">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype (synthetic demo assignment)">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth (synthetic)">',
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality (synthetic)">',
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths ref,alt (synthetic)">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tDEMO_PATIENT",
    ]
    for chrom, pos, rsid, ref, alt, info, fmt in PGX_DEMO:
        lines.append(f"{chrom}\t{pos}\t{rsid}\t{ref}\t{alt}\t.\tPASS\t{info}\tGT:DP:GQ:AD\t{fmt}")
    genotypes = {**carried, **{a: f["GT"] for a, f in QC_FAIL_DEMO.items()}}
    rows = [v for v in variants if v["accession_version"] in genotypes]
    rows.sort(key=lambda v: v["pos_grch38"])
    for i, v in enumerate(rows):
        info = (f"GENE={v['gene']};CLINVAR={v['accession_version']};"
                f"CLNSIG={v['clinical_significance'].replace(' ', '_')};"
                f"CSQ={v['most_severe_consequence']}")
        lines.append(f"{v['chrom']}\t{v['pos_grch38']}\t{v['accession_version']}\t"
                     f"{v['ref']}\t{v['alt']}\t.\tPASS\t{info}\tGT:DP:GQ:AD\t"
                     f"{demo_format(v['accession_version'], genotypes[v['accession_version']], i)}")
    return "\n".join(lines) + "\n", [v for v in rows if v["accession_version"] in carried]


def calls_to_panel(passed_calls, variants):
    """Match QC-passed VCF calls to annotated panel variants by chrom/pos/ref/alt."""
    index = {(v["chrom"], v["pos_grch38"], v["ref"], v["alt"]): v for v in variants}
    carried, genotypes, unmatched = [], {}, []
    for c in passed_calls:
        v = index.get((c["chrom"].removeprefix("chr"), c["pos"], c["ref"], c["alt"]))
        if v is None:
            unmatched.append(c)
            continue
        carried.append(v)
        genotypes[v["accession_version"]] = c.get("allele_gt") or c["sample"]["GT"].replace("|", "/")
    carried.sort(key=lambda v: v["pos_grch38"])
    return carried, genotypes, unmatched


def cds_rules(carried_variants):
    """Deterministic CDS rules. Returns alert dicts (also DetectedIssues)."""
    alerts = []
    for v in carried_variants:
        cls = sig_class(v["clinical_significance"])
        base = {"gene": v["gene"], "variant": v["title"],
                "clinvar_accession": v["accession_version"],
                "significance": v["clinical_significance"],
                "consequence": v["most_severe_consequence"]}
        if v["gene"] == "BRCA1" and cls == "P/LP":
            alerts.append({**base, "rule": "R1-BRCA1-PLP", "severity": "high",
                           "action": "Urgent genetics referral; HBOC risk-management "
                                     "discussion; cascade testing offer to first-degree relatives"})
        elif v["gene"] == "TP53" and cls == "P/LP":
            alerts.append({**base, "rule": "R2-TP53-PLP", "severity": "high",
                           "action": "Genetics referral on Li-Fraumeni pathway; discuss "
                                     "surveillance protocol and cascade testing; flag "
                                     "radiation-sensitivity consideration for care team"})
        elif cls == "VUS":
            alerts.append({**base, "rule": "R3-VUS-REVIEW", "severity": "moderate",
                           "action": "No clinical action; place on variant review queue; "
                                     "watch ClinVar reclassification; do not use for "
                                     "cascade testing"})
        else:
            alerts.append({**base, "rule": "R4-BENIGN-NONE", "severity": "low",
                           "action": "No alert; benign/likely-benign finding documented only"})
    return alerts


def cc(system, code, display):
    return {"coding": [{"system": system, "code": code, "display": display}],
            "text": display}


GR = "http://hl7.org/fhir/uv/genomics-reporting"
PROFILE_VARIANT = f"{GR}/StructureDefinition/variant"
PROFILE_IMPLICATION = f"{GR}/StructureDefinition/diagnostic-implication"
PROFILE_REPORT = f"{GR}/StructureDefinition/genomic-report"
PROFILE_GENOTYPE = f"{GR}/StructureDefinition/genotype"
TBD_CODES = f"{GR}/CodeSystem/tbd-codes-cs"
HGVS_SYSTEM = "http://varnomen.hgvs.org"
OBS_CATEGORY = "http://terminology.hl7.org/CodeSystem/observation-category"
V2_0074 = "http://terminology.hl7.org/CodeSystem/v2-0074"
# Stable namespace: the same inputs always give the same fullUrls.
BUNDLE_NS = uuid.uuid5(uuid.NAMESPACE_URL, "https://github.com/ECHOPI207/clinical-genomics-fhir-pipeline")


def uid(name):
    return f"urn:uuid:{uuid.uuid5(BUNDLE_NS, name)}"


def genomics_categories():
    return [cc(OBS_CATEGORY, "laboratory", "Laboratory"), cc(V2_0074, "GE", "Genetics")]


def refseq_hgvs(v):
    """c. and p. HGVS on RefSeq accessions, e.g. NM_007294.4:c.4328dup and
    NP_009225.1:p.(Asn1444LysfsTer18): c. from the ClinVar title, p. from VEP."""
    title = v["title"]                      # NM_007294.4(BRCA1):c.4328dup (p.Asn1444fs)
    transcript = title.split("(", 1)[0]
    cdna = title.split(":", 1)[1].split(" ", 1)[0]
    c_hgvs = f"{transcript}:{cdna}"
    p_hgvs = None
    if (v.get("hgvsp") and transcript in REFSEQ_PROTEIN
            and v["accession_version"] not in P_HGVS_NOT_CONFIRMED):
        # protein change is predicted from the DNA change, so HGVS writes it in ()
        p_hgvs = f"{REFSEQ_PROTEIN[transcript]}:p.({v['hgvsp'].split(':p.', 1)[1]})"
    return c_hgvs, p_hgvs


def variant_observation(v, patient_ref, specimen_ref, performer_ref, stamp, genotype):
    """Variant profile (Genomics Reporting IG STU3): what was found, no interpretation."""
    zyg = ZYGOSITY_LOINC[genotype]
    hgnc_code, hgnc_disp = HGNC[v["gene"]]
    c_hgvs, p_hgvs = refseq_hgvs(v)
    components = [
        {"code": cc("http://loinc.org", "48018-6", "Gene studied [ID]"),
         "valueCodeableConcept": cc("http://www.genenames.org", hgnc_code, hgnc_disp)},
        {"code": cc("http://loinc.org", "48004-6", "DNA change (c.HGVS)"),
         "valueCodeableConcept": cc(HGVS_SYSTEM, c_hgvs, c_hgvs)},
    ]
    if p_hgvs:
        components.append({
            "code": cc("http://loinc.org", "48005-3", "Amino acid change (pHGVS)"),
            "valueCodeableConcept": cc(HGVS_SYSTEM, p_hgvs, p_hgvs)})
    components += [
        {"code": cc("http://loinc.org", "53034-5", "Allelic state"),
         "valueCodeableConcept": cc("http://loinc.org", zyg[0], zyg[1])},
        {"code": cc("http://loinc.org", "48013-7", "Genomic reference sequence [ID]"),
         "valueCodeableConcept": cc(REFSEQ_SYSTEM, v["refseq_chrom"], v["refseq_chrom"])},
        {"code": cc("http://loinc.org", "69547-8", "Genomic ref allele [ID]"),
         "valueString": v["ref"]},
        {"code": cc("http://loinc.org", "69551-0", "Genomic alt allele [ID]"),
         "valueString": v["alt"]},
    ]
    return {
        "resourceType": "Observation", "id": f"variant-{v['accession']}",
        "meta": {"profile": [PROFILE_VARIANT]},
        "status": "final",
        "category": genomics_categories(),
        "code": cc("http://loinc.org", "69548-6", "Genetic variant assessment"),
        "subject": {"reference": patient_ref},
        "specimen": {"reference": specimen_ref},
        "performer": [{"reference": performer_ref}],
        "effectiveDateTime": stamp,
        "valueCodeableConcept": cc("http://loinc.org", "LA9633-4", "Present"),
        "component": components,
        "note": [{"text": f"ClinVar {v['accession_version']}; VEP consequence "
                          f"{v['most_severe_consequence']} on {v['hgvsc']}"
                          + (f" / {v['hgvsp']}" if v.get('hgvsp') else "")
                          + f"; SPDI {v['spdi']}"}]}


def implication_observation(v, variant_ref, patient_ref, performer_ref, stamp):
    """Diagnostic Implication profile: the clinical significance of one variant."""
    sig_code, sig_disp = SIG_LOINC[v["clinical_significance"]]
    return {
        "resourceType": "Observation", "id": f"implication-{v['accession']}",
        "meta": {"profile": [PROFILE_IMPLICATION]},
        "status": "final",
        "category": genomics_categories(),
        "code": cc(TBD_CODES, "diagnostic-implication", "Diagnostic Implication"),
        "subject": {"reference": patient_ref},
        "performer": [{"reference": performer_ref}],
        "effectiveDateTime": stamp,
        "derivedFrom": [{"reference": variant_ref}],
        "component": [
            {"code": cc("http://loinc.org", "53037-8", "Genetic variation clinical significance [Imp]"),
             "valueCodeableConcept": cc("http://loinc.org", sig_code, sig_disp)}],
        "note": [{"text": f"ClinVar {v['accession_version']} classification "
                          f"({v['review_status']})"}]}


def build_bundle(carried, alerts, stamp, genotypes=None, provenance=None, pgx_call=None):
    genotypes = genotypes or CARRIED
    patient_id, specimen_id, report_id, lab_id = (
        uid("patient/DEMO-001"), uid("specimen/blood-001"),
        uid("report/genomics-001"), uid("organization/demo-lab"))
    entries = []
    entries.append({"fullUrl": patient_id, "resource": {
        "resourceType": "Patient", "id": "demo-patient-001", "active": True,
        "name": [{"family": "Demo", "given": ["Patient"],
                  "text": "Demo Patient (SYNTHETIC — demonstration only)"}],
        "gender": "female", "birthDate": "1985-04-12",
        "identifier": [{"system": "urn:demo:patient", "value": "DEMO-001"}]}})
    entries.append({"fullUrl": lab_id, "resource": {
        "resourceType": "Organization", "id": "demo-genomics-lab",
        "name": "Demo Genomics Laboratory (synthetic)"}})
    entries.append({"fullUrl": specimen_id, "resource": {
        "resourceType": "Specimen", "id": "specimen-blood-001",
        "type": cc("http://snomed.info/sct", "119297000", "Blood specimen"),
        "subject": {"reference": patient_id},
        "note": [{"text": "Synthetic demo specimen"}]}})
    variant_refs, implication_by_accession = [], {}
    implication_entries = []
    for v in carried:
        vid = uid(f"variant/{v['accession_version']}")
        iid = uid(f"implication/{v['accession_version']}")
        variant_refs.append({"reference": vid})
        implication_by_accession[v["accession_version"]] = iid
        entries.append({"fullUrl": vid, "resource": variant_observation(
            v, patient_id, specimen_id, lab_id, stamp, genotypes[v["accession_version"]])})
        implication_entries.append({"fullUrl": iid, "resource": implication_observation(
            v, vid, patient_id, lab_id, stamp)})
    entries += implication_entries
    pgx_refs = []
    if pgx_call:
        from pgx import genotype_observation
        gid = uid("genotype/cyp2c19")
        pgx_refs.append({"reference": gid})
        entries.append({"fullUrl": gid, "resource": genotype_observation(
            pgx_call, patient_id, specimen_id, lab_id, stamp, PROFILE_GENOTYPE)})
    n_plp = sum(1 for v in carried if sig_class(v["clinical_significance"]) == "P/LP")
    entries.append({"fullUrl": report_id, "resource": {
        "resourceType": "DiagnosticReport", "id": "genomics-report-001",
        "meta": {"profile": [PROFILE_REPORT]},
        "status": "final",
        "category": [cc(V2_0074, "GE", "Genetics")],
        "code": cc("http://loinc.org", "51969-4", "Genetic analysis report"),
        "subject": {"reference": patient_id},
        "performer": [{"reference": lab_id}],
        "specimen": [{"reference": specimen_id}],
        "effectiveDateTime": stamp, "issued": stamp,
        "result": variant_refs + [{"reference": e["fullUrl"]} for e in implication_entries] + pgx_refs,
        "conclusion": (f"Germline panel (BRCA1, TP53) on a synthetic demo patient: "
                       f"{len(carried)} carried variants, {n_plp} pathogenic/likely "
                       f"pathogenic."
                       + (f" Pharmacogenomics: CYP2C19 {pgx_call['diplotype']}." if pgx_call
                          and pgx_call.get("diplotype") else "")
                       + " Demonstration output — not for clinical use.")}})
    for a in alerts:
        if a["severity"] == "low":
            continue
        entries.append({"fullUrl": uid(f"cds/{a['rule']}/{a['clinvar_accession']}"), "resource": {
            "resourceType": "DetectedIssue",
            "id": f"cds-{a['rule'].lower()}-{a['clinvar_accession'].lower()}",
            "status": "preliminary",
            "code": cc("urn:cds:rules", a["rule"], a["rule"]),
            "severity": a["severity"],
            "patient": {"reference": patient_id},
            "identifiedDateTime": stamp,
            "implicated": [{"reference": implication_by_accession[a["clinvar_accession"]]}],
            "detail": f"{a['gene']} {a['variant']} — {a['significance']}. {a['action']}",
            "mitigation": [{"action": cc("urn:cds:actions", "referral", a["action"]),
                            "date": stamp}]}})
    if provenance:
        entries.append({"fullUrl": uid("provenance/genomics-001"), "resource": {
            "resourceType": "Provenance", "id": "genomics-report-provenance",
            "target": [{"reference": report_id}],
            "recorded": f"{stamp[:19]}+00:00" if stamp.endswith("Z") else stamp,
            "activity": cc("http://terminology.hl7.org/CodeSystem/v3-DataOperation",
                           "CREATE", "create"),
            "agent": [{"who": {"reference": lab_id}}],
            "entity": [{"role": "source", "what": {
                "identifier": {"system": "urn:ietf:rfc:3986", "value": f"urn:sha256:{e['sha256']}"},
                "display": e["display"]}} for e in provenance]}})
    return {"resourceType": "Bundle", "id": "genomics-bundle-001",
            "type": "collection", "timestamp": stamp, "entry": entries}


ALLOWED_SYSTEMS = {"http://loinc.org", "http://snomed.info/sct", REFSEQ_SYSTEM,
                   HGVS_SYSTEM, TBD_CODES, "urn:ietf:rfc:3986",
                   "http://terminology.hl7.org/CodeSystem/v3-DataOperation",
                   "http://www.genenames.org",
                   "http://terminology.hl7.org/CodeSystem/observation-category",
                   "http://terminology.hl7.org/CodeSystem/v2-0074",
                   "urn:cds:rules", "urn:cds:actions"}


def validate_bundle(bundle):
    """Structural validator: required fields, reference integrity, coding."""
    errors = []
    urls = {e["fullUrl"] for e in bundle.get("entry", [])}
    types = {}
    for e in bundle.get("entry", []):
        r = e.get("resource", {})
        rt = r.get("resourceType")
        types[rt] = types.get(rt, 0) + 1
        if not r.get("id"):
            errors.append(f"{rt} missing id")
        def walk(node):
            if isinstance(node, dict):
                if "reference" in node and str(node["reference"]).startswith("urn:uuid:"):
                    if node["reference"] not in urls:
                        errors.append(f"unresolved reference {node['reference']}")
                if "system" in node and "code" in node and node["system"] not in ALLOWED_SYSTEMS:
                    errors.append(f"unexpected code system {node['system']}")
                for v in node.values():
                    walk(v)
            elif isinstance(node, list):
                for v in node:
                    walk(v)
        walk(r)
        if rt == "Observation":
            if r.get("status") != "final":
                errors.append("Observation status not final")
            codes = [c["coding"][0]["code"] for c in
                     [comp["code"] for comp in r.get("component", [])]]
            profile = (r.get("meta", {}).get("profile") or [""])[0]
            if profile == PROFILE_VARIANT:
                required_components = ("48018-6", "53034-5")
                if r["code"]["coding"][0]["code"] != "69548-6":
                    errors.append("Variant code is not LOINC 69548-6")
            elif profile == PROFILE_GENOTYPE:
                required_components = ("48018-6",)
                if r["code"]["coding"][0]["code"] != "84413-4":
                    errors.append("Genotype code is not LOINC 84413-4")
            elif profile == PROFILE_IMPLICATION:
                required_components = ("53037-8",)
                if not r.get("derivedFrom"):
                    errors.append(f"{r['id']}: implication not derived from a variant")
            else:
                required_components = ()
                errors.append(f"{r['id']}: Observation without a Genomics Reporting profile")
            for required in required_components:
                if required not in codes:
                    errors.append(f"{r['id']}: missing component {required}")
        if rt == "DiagnosticReport":
            if not r.get("result"):
                errors.append("DiagnosticReport has no results")
            if r.get("status") != "final":
                errors.append("DiagnosticReport status not final")
        if rt == "DetectedIssue" and r.get("severity") not in ("high", "moderate", "low"):
            errors.append("DetectedIssue severity invalid")
    for required_type in ("Patient", "Specimen", "DiagnosticReport", "Observation"):
        if required_type not in types:
            errors.append(f"Bundle missing {required_type}")
    return {"valid": not errors, "errors": errors, "resource_counts": types}


def sha256_file(path):
    import hashlib
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main(argv=None):
    import argparse

    from vcf_qc import QC_THRESHOLDS, apply_qc, read_vcf
    ap = argparse.ArgumentParser(description="VCF -> QC -> FHIR Genomics bundle + CDS alerts")
    ap.add_argument("--vcf", help="patient VCF (.vcf or .vcf.gz); default: write and use the demo VCF")
    ap.add_argument("--out", default=str(HERE / "fhir_bundle.json"))
    args = ap.parse_args(argv)

    ann = json.loads((DATA / "annotated_variants.json").read_text())
    variants = ann["variants"]
    # Stamp from the annotation snapshot, so a re-run gives the same bundle.
    stamp = datetime.strptime(ann["annotated_at_utc"], "%Y%m%dT%H%M%SZ").strftime("%Y-%m-%dT%H:%M:%SZ")
    vcf_path = Path(args.vcf) if args.vcf else HERE / "demo_patient.vcf"
    if not args.vcf:
        vcf, _ = build_vcf(variants, CARRIED, file_date=ann["annotated_at_utc"][:8])
        vcf_path.write_text(vcf)

    sample, calls = read_vcf(vcf_path)
    passed, rejected = apply_qc(calls)
    carried, genotypes, unmatched = calls_to_panel(passed, variants)
    from pgx import call_cyp2c19
    pgx_call = call_cyp2c19(passed)
    qc_report = {
        "vcf": vcf_path.name, "sample": sample, "thresholds": QC_THRESHOLDS,
        "calls": len(calls), "passed": len(passed), "rejected": len(rejected),
        "rejected_calls": [{"id": c["id"], "chrom": c["chrom"], "pos": c["pos"],
                            "ref": c["ref"], "alt": c["alt"], "reasons": c["qc_reasons"]}
                           for c in rejected],
        "passed_not_in_panel": [{"chrom": c["chrom"], "pos": c["pos"], "ref": c["ref"],
                                 "alt": c["alt"]} for c in unmatched],
    }
    (DATA / "qc_report.json").write_text(json.dumps(qc_report, indent=1))

    alerts = cds_rules(carried)
    with open(HERE / "alerts.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(alerts[0]))
        w.writeheader()
        w.writerows(alerts)
    clinvar = sorted(DATA.glob("clinvar_snapshot_*.json"))[-1]
    provenance = [
        {"display": f"Input VCF {vcf_path.name}", "sha256": sha256_file(vcf_path)},
        {"display": f"ClinVar snapshot {clinvar.name}", "sha256": sha256_file(clinvar)},
        {"display": f"Ensembl VEP annotation ({ann['vep_source']}), annotated_variants.json",
         "sha256": sha256_file(DATA / "annotated_variants.json")},
    ]
    bundle = build_bundle(carried, alerts, stamp, genotypes, provenance, pgx_call)
    Path(args.out).write_text(json.dumps(bundle, indent=1))
    validation = validate_bundle(bundle)
    (DATA / "bundle_validation.json").write_text(json.dumps(validation, indent=1))
    summary = {
        "panel_variants_real": len(variants),
        "vep_annotated": sum(v["vep_annotated"] for v in variants),
        "vcf_calls": len(calls),
        "qc_passed": len(passed),
        "qc_rejected": len(rejected),
        "carried_by_demo_patient": len(carried),
        "carried_plp": sum(1 for v in carried if sig_class(v["clinical_significance"]) == "P/LP"),
        "carried_vus": sum(1 for v in carried if sig_class(v["clinical_significance"]) == "VUS"),
        "carried_benign": sum(1 for v in carried if sig_class(v["clinical_significance"]) == "B/LB"),
        "alerts_high": sum(1 for a in alerts if a["severity"] == "high"),
        "alerts_moderate": sum(1 for a in alerts if a["severity"] == "moderate"),
        "cyp2c19": pgx_call["diplotype"] or pgx_call["status"],
        "bundle_valid": validation["valid"],
        "bundle_resources": validation["resource_counts"],
        "generated_at_utc": stamp,
    }
    (HERE / "summary.json").write_text(json.dumps(summary, indent=1))
    print(json.dumps(summary, indent=1))
    print("validation errors:", validation["errors"])


if __name__ == "__main__":
    main()
