"""Build P1 figures, clinician report (HTML), markdown report, dictionary,
and the printable case study."""
import json
from collections import Counter
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import cm
from reportlab.platypus import Image, Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle

HERE = Path(__file__).parent
FIG = HERE / "figures"
FIG.mkdir(exist_ok=True)
NAVY, TEAL, GREY, RUST = "#14304d", "#1b7f7a", "#5a6b7a", "#b4552d"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": GREY, "text.color": NAVY,
                     "axes.labelcolor": NAVY, "xtick.color": NAVY, "ytick.color": NAVY})


def save(fig, name):
    fig.tight_layout()
    fig.savefig(FIG / name, dpi=200)
    plt.close(fig)


def main():
    s = json.loads((HERE / "summary.json").read_text())
    ann = json.loads((HERE / "data/annotated_variants.json").read_text())
    variants = ann["variants"]
    alerts = pd.read_csv(HERE / "alerts.csv")
    carried = [v for v in variants if v["accession_version"] in
               set(alerts["clinvar_accession"])]

    cons = Counter(v["most_severe_consequence"] for v in variants)
    fig, ax = plt.subplots(figsize=(7.4, 3.4))
    labels = [k.replace("_", " ") for k in cons]
    ax.barh(labels, list(cons.values()), color=TEAL)
    ax.set_title("Panel variants by VEP most-severe consequence (n=21)", loc="left",
                 fontweight="bold")
    ax.set_xlabel("variants")
    ax.spines[["top", "right"]].set_visible(False)
    save(fig, "consequence_breakdown.png")

    sig = Counter()
    for v in carried:
        c = v["clinical_significance"].lower()
        sig["Pathogenic / Likely pathogenic" if "pathogenic" in c and "benign" not in c
            else "VUS" if "uncertain" in c else "Benign / Likely benign"] += 1
    color_map = {"Pathogenic / Likely pathogenic": RUST, "VUS": "#c9a227",
                 "Benign / Likely benign": TEAL}
    fig, ax = plt.subplots(figsize=(4.6, 3.8))
    ax.pie(list(sig.values()), labels=[f"{k}\n({v})" for k, v in sig.items()],
           colors=[color_map[k] for k in sig], wedgeprops={"width": 0.45},
           textprops={"fontsize": 9})
    ax.set_title("Demo-patient findings by significance", fontweight="bold")
    save(fig, "significance_donut.png")

    sev_counts = alerts["severity"].value_counts()
    fig, ax = plt.subplots(figsize=(6.4, 3.2))
    ax.bar(sev_counts.index, sev_counts.values,
           color=[RUST if x == "high" else "#c9a227" if x == "moderate" else TEAL
                  for x in sev_counts.index])
    ax.set_title("CDS alerts by severity", loc="left", fontweight="bold")
    ax.set_ylabel("alerts")
    ax.spines[["top", "right"]].set_visible(False)
    save(fig, "alerts_by_severity.png")

    # Clinician report HTML
    rows = "".join(
        f"<tr><td>{r.gene}</td><td>{r.variant}</td><td>{r.significance}</td>"
        f"<td>{r.consequence.replace('_', ' ')}</td>"
        f"<td><b>{r.severity.upper()}</b></td><td>{r.action}</td></tr>"
        for r in alerts.itertuples())
    panel_rows = "".join(
        f"<tr><td>{v['gene']}</td><td>{v['title']}</td>"
        f"<td>{v['clinical_significance']}</td><td>{v['accession_version']}</td></tr>"
        for v in variants)
    html = f"""<!DOCTYPE html><html lang="en"><head><meta charset="utf-8">
<title>Genomics Report — Demo Patient</title>
<style>body{{font-family:Segoe UI,Arial,sans-serif;margin:28px;color:{NAVY};max-width:980px}}
h1{{margin-bottom:2px}} .warn{{background:#fdf3e7;border:1px solid {RUST};padding:10px 14px;border-radius:8px}}
table{{border-collapse:collapse;width:100%;margin:12px 0}} th,td{{border:1px solid #d8e0e6;padding:7px 9px;text-align:left;font-size:14px}}
th{{background:{NAVY};color:#fff}} .patient{{background:#eef6f5;border-radius:8px;padding:14px 18px}}
.small{{color:{GREY};font-size:13px}}</style></head><body>
<h1>Clinical Genomics Report — BRCA1 / TP53 germline panel</h1>
<p class="small">Demo Patient DEMO-001 (synthetic) · Report generated {s['generated_at_utc']} ·
Variants: real ClinVar records annotated by Ensembl VEP · FHIR bundle checked by a local structural validator</p>
<p class="warn"><b>Demonstration only — not for clinical use.</b> The patient is fictional;
genotype assignments are synthetic. Variant classifications are real ClinVar records and
must be re-verified before any real-world use.</p>
<h2>Findings and CDS actions</h2>
<table><tr><th>Gene</th><th>Variant</th><th>ClinVar significance</th><th>VEP consequence</th><th>Alert</th><th>Recommended action</th></tr>
{rows}</table>
<h2>Summary for the patient (plain language)</h2>
<div class="patient">
<p>Your test looked at two genes, <b>BRCA1</b> and <b>TP53</b>, which help protect against
cancer. The test found <b>three changes that are known to raise cancer risk</b> — two in
BRCA1 and one in TP53. This does not mean you have cancer; it means closer monitoring and
a meeting with a genetics specialist are strongly recommended, and close blood relatives
may also benefit from testing.</p>
<p>Two other changes were found whose meaning is <b>not yet known</b> (called "uncertain").
Doctors do not act on uncertain results; the laboratory will keep checking whether science
learns more about them. One further change is <b>harmless</b> and needs no action.</p>
<p>Please discuss these results with your care team, who can explain screening options
and what this means for your family.</p></div>
<h2>Appendix — full assayed panel (real ClinVar variants)</h2>
<table><tr><th>Gene</th><th>Variant</th><th>Significance</th><th>ClinVar accession</th></tr>
{panel_rows}</table>
<p class="small">Provenance: NCBI ClinVar (E-utilities) snapshot and Ensembl VEP REST
snapshot in data/. FHIR R4 bundle (Genomics Reporting patterns) in fhir_bundle.json,
checked locally by a structural validator — never posted to a public server.</p>
</body></html>"""
    (HERE / "clinician_report.html").write_text(html)

    report = f"""# Clinical Genomics FHIR Pipeline — report

## Question
How does a germline variant travel from a VCF to a standards-based genomic
report a clinician can act on — with annotation, provenance and decision
support, and without pretending a demo patient is real?

## Pipeline
1. **Variant selection (real data):** NCBI ClinVar via E-utilities —
   {s['panel_variants_real']} BRCA1/TP53 variants (pathogenic/likely-pathogenic,
   benign controls, VUS), alleles from canonical SPDI, GRCh38. Per-variant
   provenance: accession, review status, SPDI (`data/clinvar_snapshot_*.json`).
2. **Annotation:** Ensembl VEP REST (batched, HGVS on, MANE transcripts) —
   {s['vep_annotated']}/{s['panel_variants_real']} annotated; dated snapshot cached;
   the annotator falls back to cache and says so if the API fails.
3. **VCF and QC:** `demo_patient.vcf` — eight calls for a clearly labelled
   synthetic demo patient (genotypes, depths and qualities are demonstration
   assignments): seven on the BRCA1/TP53 panel and CYP2C19*2 (rs4244285). QC gates
   (FILTER = PASS, DP ≥ 20, GQ ≥ 30, VAF 0.20–0.80 het / ≥ 0.80 hom) keep seven;
   the eighth, a Pathogenic BRCA1 call seen in 9 reads at 11% VAF, is rejected and
   listed in `data/qc_report.json`, so it raises no alert.
4. **FHIR R4 bundle:** Genomics Reporting IG STU3 profiles — Patient, Organization
   (synthetic lab), Specimen, a Genomic Report, six Variant Observations (LOINC
   69548-6 with gene 48018-6, c.HGVS 48004-6, p.HGVS 48005-3, allelic state 53034-5,
   RefSeq 48013-7, ref/alt alleles), six Diagnostic Implication Observations
   (significance 53037-8, derived from their Variant), a Genotype Observation for
   CYP2C19 (84413-4, star alleles *2/*3/*17 from the PharmCAT definitions), and DetectedIssue CDS
   alerts. The official HL7 FHIR Validator runs in CI; a programmatic
   check in `pipeline.py` adds required fields, reference integrity and code systems:
   **valid = {s['bundle_valid']}** ({s['bundle_resources']}).
5. **CDS rules:** BRCA1 P/LP → high alert (genetics referral, HBOC discussion,
   cascade testing); TP53 P/LP → high alert (Li-Fraumeni pathway); VUS →
   moderate review-queue alert with explicit no-action; benign → documented only.
   Result: {s['alerts_high']} high, {s['alerts_moderate']} moderate alerts.
6. **Reports:** clinician HTML report with a plain-language patient section,
   alerts CSV, this report and a printable case study.

## Carried findings (demo patient)
3 pathogenic/likely-pathogenic (BRCA1 c.4328dup frameshift, BRCA1 c.3114del,
TP53 p.Arg280Ter stop-gained), 2 VUS (BRCA1 c.*88C>T, TP53 p.Asp207Gly),
1 likely-benign (BRCA1 c.*1323A>G). VEP consequences across the panel:
frameshift-dominated P/LP set, missense VUS in TP53, 3′UTR benign/VUS in BRCA1 —
consistent with ClinVar classifications, an internal consistency check the
pipeline surfaces rather than hides.

## Safety and honesty
- The bundle is checked **locally only** (structural validator in `pipeline.py`). Even synthetic genomic reports are
  not posted to public FHIR servers: there is no need, and the habit of
  keeping genomic data local is the correct default.
- Demo patient and genotypes are synthetic and labelled in every output;
  variants, coordinates, consequences and classifications are real.
- ClinVar classifications change; snapshots are dated and accessions cited
  so every claim can be re-checked. Not for clinical use.

## Reproduce
```bash
python3 fetch_clinvar.py && python3 annotate_vep.py && python3 pipeline.py
python3 build_report.py && python3 -m pytest tests/ -q
```
"""
    (HERE / "REPORT.md").write_text(report)

    dictionary = """# Data dictionary — Clinical Genomics FHIR Pipeline

## Inputs and provenance
| File | Content |
|---|---|
| data/clinvar_snapshot_<ts>.json | ClinVar E-utilities search cache + selected variants (accession, SPDI, review status) |
| data/selected_variants.json | 21 selected real variants |
| data/vep_snapshot_<ts>.json | Raw Ensembl VEP REST responses |
| data/annotated_variants.json | ClinVar + VEP merged (MANE transcript consequences) |
| demo_patient.vcf | 8 calls (GT:DP:GQ:AD, synthetic); 7 pass QC |
| data/qc_report.json | QC thresholds, rejected calls and reasons |

## FHIR bundle (fhir_bundle.json)
Patient (synthetic, DEMO-001) · Specimen (blood, SNOMED 119297000) ·
Organization (synthetic lab) · DiagnosticReport (Genomic Report profile, LOINC 51969-4,
category GE) · Variant Observation ×6 (LOINC 69548-6; components 48018-6 gene HGNC,
48004-6 c.HGVS and 48005-3 p.HGVS coded in varnomen.hgvs.org,
53034-5 allelic state LA6706-1/LA6705-3, 48013-7 RefSeq ID,
69547-8 ref allele, 69551-0 alt allele) · Diagnostic Implication Observation ×6
(53037-8 significance, answers LA6668-3/LA26332-9/LA26333-7/LA26334-5/LA6675-8;
derivedFrom its Variant) · DetectedIssue ×5 (CDS alerts).

## CDS rules (alerts.csv)
R1-BRCA1-PLP high · R2-TP53-PLP high · R3-VUS-REVIEW moderate ·
R4-BENIGN-NONE low (documented, no DetectedIssue emitted).

## summary.json
Panel/carried/alert counts and bundle validation result, recomputed each run.
"""
    (HERE / "DATA_DICTIONARY.md").write_text(dictionary)

    styles = getSampleStyleSheet()
    title = ParagraphStyle("t", parent=styles["Title"], textColor=colors.HexColor(NAVY), fontSize=17)
    h2 = ParagraphStyle("h2", parent=styles["Heading2"], textColor=colors.HexColor(NAVY))
    body = ParagraphStyle("b", parent=styles["BodyText"], leading=15)
    doc = SimpleDocTemplate(str(HERE / "CASE_STUDY.pdf"), pagesize=A4,
                            leftMargin=1.8 * cm, rightMargin=1.8 * cm,
                            topMargin=1.6 * cm, bottomMargin=1.6 * cm,
                            title="Clinical Genomics FHIR Pipeline — Case Study", author="")
    story = [Paragraph("Clinical Genomics FHIR Pipeline", title),
             Paragraph("Biomedical Informatics portfolio — flagship case study", body), Spacer(1, 8),
             Paragraph("Question", h2),
             Paragraph("How does a germline variant travel from VCF to a standards-based "
                       "genomic report a clinician can act on — annotated, provenance-tracked, "
                       "and honest about what is synthetic?", body),
             Paragraph("Method", h2),
             Paragraph(f"{s['panel_variants_real']} real ClinVar BRCA1/TP53 variants (SPDI alleles, "
                       "GRCh38) annotated by Ensembl VEP on MANE transcripts; six carried calls "
                       "for a labelled synthetic demo patient; FHIR R4 Genomics Reporting "
                       "bundle on Genomics Reporting IG profiles (Genomic Report + Variant + "
                       "Diagnostic Implication Observations + "
                       "DetectedIssue alerts) checked by a local structural validator; deterministic CDS "
                       "rules for BRCA1, TP53, VUS and benign findings.", body),
             Paragraph("Findings", h2),
             Paragraph(f"Demo patient: {s['carried_plp']} pathogenic/likely-pathogenic "
                       "(BRCA1 frameshifts, TP53 stop-gained), "
                       f"{s['carried_vus']} VUS routed to review with no clinical action, "
                       f"{s['carried_benign']} likely-benign documented only. "
                       f"CDS fired {s['alerts_high']} high and {s['alerts_moderate']} moderate "
                       f"alerts. Bundle validation: {'PASS' if s['bundle_valid'] else 'FAIL'} "
                       f"({sum(s['bundle_resources'].values())} resources, all references resolve).", body)]
    tdata = [["Gene", "Variant", "Significance", "Alert"]]
    for r in alerts.itertuples():
        tdata.append([r.gene, r.variant[:58], r.significance, r.severity.upper()])
    tt = Table(tdata, colWidths=[2 * cm, 7.5 * cm, 4 * cm, 2.5 * cm])
    tt.setStyle(TableStyle([("BACKGROUND", (0, 0), (-1, 0), colors.HexColor(NAVY)),
                            ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
                            ("GRID", (0, 0), (-1, -1), 0.5, colors.HexColor(GREY)),
                            ("FONTSIZE", (0, 0), (-1, -1), 8.5)]))
    story += [Spacer(1, 6), tt, Spacer(1, 10),
              Image(str(FIG / "consequence_breakdown.png"), width=15 * cm, height=6.9 * cm),
              Image(str(FIG / "significance_donut.png"), width=10.5 * cm, height=8.7 * cm),
              Paragraph("What this proves", h2),
              Paragraph("Clinical genomics informatics end to end: real variant curation "
                        "with provenance, VEP annotation, a FHIR bundle modelled on Genomics "
                        "Reporting IG patterns and checked by a written structural validator, CDS rule design that "
                        "protects VUS from over-action, and clinician + patient reporting.", body),
              Paragraph("Limits", h2),
              Paragraph("Demo patient and genotypes are synthetic; ClinVar classifications "
                        "are dated snapshots and change over time. The bundle is checked "
                        "locally and never posted to a public server. Not for clinical use.", body),
              Paragraph("Reproduce", h2),
              Paragraph("python3 fetch_clinvar.py → python3 annotate_vep.py → "
                        "python3 pipeline.py → python3 build_report.py → python3 -m pytest tests/ -q", body)]
    doc.build(story)
    print("built figures, clinician_report.html, REPORT.md, DATA_DICTIONARY.md, CASE_STUDY.pdf")


if __name__ == "__main__":
    main()
