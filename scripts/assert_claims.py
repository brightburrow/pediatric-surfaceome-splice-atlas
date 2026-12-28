#!/usr/bin/env python3
"""BrightBurrow Labs Discovery D05 — Comprehensive Claims, Gate & Integrity Verifier.

Verifies:
  (a) All required repository artifacts exist and are non-empty
  (b) Headline metrics in results/audit_results.json satisfy exact bounds and
      appear verbatim in README.md, PRIOR_ART.md, and dossier/TRANSLATIONAL_DOSSIER.md
  (c) Exact 4-page PDF brief count + rendered PDF text audit (0 mojibake, 0 [?], 0 leaks)
  (d) data/gate1_to_5_target_audit.csv RFC-4180 integrity, zero boolean contradictions,
      and zero Tier A blacklisted genes marked PASS/FINALIST
  (e) Programmatic paper/refs.bib 100% author, title, and citekey parity against
      data/all_bib_pmids.json
  (f) Generic regex zero-leak privacy, mojibake, and overflow scan across tracked files
  (g) Pre-registered scripts/immunotherapy_gates.py execution (built-in 6/6 negative
      controls + all finalists and forensic rejected benchmarks)
  (h) SHA256SUMS.txt cryptographic integrity (0-byte drift)

Usage:
  python3 scripts/assert_claims.py                # Full post-reproduction check
  python3 scripts/assert_claims.py --pre-check    # Pre-reproduction gate/CSV/BibTeX/privacy/SHA check
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import sys
from pathlib import Path
from typing import Any

import pymupdf

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
RESULTS_DIR = REPO_ROOT / "results"
FIGURES_DIR = REPO_ROOT / "figures"
DOSSIER_DIR = REPO_ROOT / "dossier"
PAPER_DIR = REPO_ROOT / "paper"
SCRIPTS_DIR = REPO_ROOT / "scripts"

if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import immunotherapy_gates as ig  # noqa: E402

# Generic privacy & artifact-hygiene regexes (zero literal secret prefixes)
PERSONAL_PATH_RE = re.compile(
    r"((?<![A-Za-z0-9./])/(?:Users|home)/[A-Za-z0-9._-]+/|C:\\\\Users\\\\[A-Za-z0-9._-]+\\\\)"
)
PRIVATE_KEY_HEADER_RE = re.compile(r"-----BEGIN [A-Z ]*PRIVATE KEY-----")
GENERIC_CRED_ASSIGN_RE = re.compile(
    r"(?i)\b(?:api_key|secret_key|access_token|private_token)\s*[:=]\s*['\"][A-Za-z0-9_\-]{20,}['\"]"
)
LATEX_OVERFLOW_RE = re.compile(r"Overfull \\hbox \(([0-9.]+)pt too wide\)")

MOJIBAKE_TOKENS: tuple[str, ...] = (
    "\u00ce\u00b1",        # Î±
    "\u00ce\u00b2",        # Î²
    "\u00e2\u20ac\u2122",  # â€™
    "\u00e2\u20ac\u0153",  # â€œ
    "\u00e2\u20ac\u009d",  # â€
    "\u00e2\u20ac\u201d",  # â€”
    "\u00e2\u20ac",        # â€
    "\u00c3\u00a9",        # Ã©
    "\u00c3\u00a2",        # Ã¢
    "\ufffd",              # replacement char
)

REQUIRED_ARTIFACTS: tuple[str, ...] = (
    ".gitignore",
    "LICENSE",
    "CITATION.cff",
    "README.md",
    "PRIOR_ART.md",
    "requirements.txt",
    "verify.sh",
    "paper/refs.bib",
    "data/gate1_to_5_target_audit.csv",
    "data/patient_tpm_19_targets.csv.gz",
    "data/purity_proxy_19_targets.csv",
    "data/normal_54tissue_dual_gtex_19_targets.csv",
    "data/rmats_splitread_19_targets.csv",
    "data/treehouse_v25_replication_19_targets.csv",
    "data/ensembl_grch38_targets.json",
    "data/rtpcr_primers_verified.json",
    "data/known_pediatric_surface_targets.json",
    "data/gate4_candidate_audit.json",
    "data/all_bib_pmids.json",
    "data/blindspot_hpa_gtex_audit.json",
    "data/stage2a_funnel_summary.json",
    "data/stage2b_3d_surface_report.json",
    "data/patient_hla_cooccurrence.json",
    "data/canonical_vs_tumor_rmsd.json",
    "data/pmhc_groove_3d_metrics.json",
    "data/structures/A1_ADGRG2_ENST00000354791.7.pdb",
    "data/structures/A2_DCC_ENST00000581580.5.pdb",
    "data/structures/A2_PANX3_ENST00000284288.3.pdb",
    "data/structures/A2_CHRNA9_ENST00000310169.3.pdb",
    "results/audit_results.json",
    "results/candidates_for_gates.json",
    "results/core_5gate_passing_finalists.json",
    "results/finalists_master_table.csv",
    "results/forensic_rejects_table.csv",
    "figures/fig1_5gate_funnel_and_artifact_forensics.png",
    "figures/fig2_tumor_vs_54tissue_gtex_and_dev_safety.png",
    "figures/fig3_colab_3d_ectodomain_sasa_rmsd_and_glycan.png",
    "figures/fig4_track_b_splitread_pmhc_and_t1k_patient_hla.png",
    "dossier/TRANSLATIONAL_DOSSIER.md",
    "dossier/BrightBurrow_Pediatric_Surfaceome_Splice_Brief.pdf",
    "scripts/reproduce_all.py",
    "scripts/build_brief_pdf.py",
    "scripts/assert_claims.py",
    "scripts/immunotherapy_gates.py",
)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _normalize_author_tokens(author_str: str) -> set[str]:
    cleaned = re.sub(r"\\[a-zA-Z]+\{([^}]*)\}", r"\1", author_str)
    cleaned = cleaned.replace("{", "").replace("}", "")
    return {
        tok
        for tok in re.findall(r"[a-z]{2,}", cleaned.lower())
        if tok not in ("and", "et", "al", "others", "van", "von", "de", "la")
    }


def check_sha256sums(errors: list[str]) -> int:
    sums_path = REPO_ROOT / "SHA256SUMS.txt"
    if not sums_path.is_file():
        errors.append("[SHA256] Missing SHA256SUMS.txt")
        return 0
    checked = 0
    for idx, raw in enumerate(sums_path.read_text(encoding="utf-8").splitlines(), start=1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        m = re.match(r"^([0-9a-fA-F]{64})\s+[* ]?(.+)$", line)
        if not m:
            errors.append(f"[SHA256] Malformed line {idx}: {line[:50]}")
            continue
        expected, rel = m.group(1).lower(), m.group(2).strip()
        fp = REPO_ROOT / rel
        if not fp.is_file():
            errors.append(f"[SHA256] Missing tracked file: {rel}")
            continue
        actual = sha256_file(fp)
        checked += 1
        if actual != expected:
            errors.append(f"[SHA256] Digest mismatch on {rel} (expected {expected[:12]}, got {actual[:12]})")
    if checked == 0:
        errors.append("[SHA256] SHA256SUMS.txt verified 0 files")
    return checked


def check_audit_csv(bl: ig.Blacklist, errors: list[str]) -> int:
    csv_path = DATA_DIR / "gate1_to_5_target_audit.csv"
    if not csv_path.is_file():
        errors.append("[CSV] Missing data/gate1_to_5_target_audit.csv")
        return 0
    with open(csv_path, "r", encoding="utf-8", newline="") as fh:
        rows = list(csv.reader(fh))
    if len(rows) < 2:
        errors.append("[CSV] Audit CSV has < 2 rows")
        return 0
    header = rows[0]
    ncols = len(header)
    cidx = {h.strip().lower(): i for i, h in enumerate(header)}
    for rnum, row in enumerate(rows[1:], start=2):
        if len(row) != ncols:
            errors.append(f"[CSV] RFC-4180 column-count shift at line {rnum}: got {len(row)} != header {ncols}")
            continue
        gene = row[cidx["gene_symbol"]].strip().upper()
        disp = row[cidx["final_disposition"]].strip().upper()
        g1 = row[cidx["gate1_pass"]].strip().lower() == "true"
        g2 = row[cidx["gate2_pass"]].strip().lower() == "true"
        g3 = row[cidx["gate3_pass"]].strip().lower() == "true"
        g4 = row[cidx["gate4_pass"]].strip().lower() == "true"
        g5 = row[cidx["gate5_genomic_primer_ready"]].strip().lower() == "true"

        if gene in bl.tier_a_genes and (disp.startswith("FINALIST") or disp in ("PASS", "APPROVED")):
            errors.append(f"[CSV] Line {rnum}: Tier A blacklisted gene {gene} marked {disp}")
        if disp.startswith("FINALIST") and not (g1 and g2 and g3 and g4 and g5):
            errors.append(f"[CSV] Line {rnum}: {gene} marked {disp} but gate booleans are {(g1, g2, g3, g4, g5)}")
        if disp == "REJECT_GATE2_SAFETY_KILL" and g2:
            errors.append(f"[CSV] Line {rnum}: {gene} contradiction — REJECT_GATE2_SAFETY_KILL with gate2_pass=True")
        if disp == "REJECT_GATE4_PRIOR_ART_OR_TRIAL" and g4:
            errors.append(f"[CSV] Line {rnum}: {gene} contradiction — REJECT_GATE4_PRIOR_ART_OR_TRIAL with gate4_pass=True")
    return len(rows) - 1


def check_bibtex_parity(errors: list[str]) -> tuple[list[dict[str, str]], int]:
    bib_path = PAPER_DIR / "refs.bib"
    prov_path = DATA_DIR / "all_bib_pmids.json"
    if not bib_path.is_file() or not prov_path.is_file():
        errors.append("[BibTeX] Missing paper/refs.bib or data/all_bib_pmids.json")
        return [], 0
    bib_entries = ig.parse_bibtex_entries(bib_path.read_text(encoding="utf-8"))
    prov = json.loads(prov_path.read_text(encoding="utf-8"))
    prov_by_key = {str(r["citekey"]).strip(): r for r in prov.get("references", [])}

    if len(bib_entries) != len(prov_by_key) or len(bib_entries) == 0:
        errors.append(f"[BibTeX] Entry count mismatch: refs.bib={len(bib_entries)} vs all_bib_pmids.json={len(prov_by_key)}")

    seen_keys: set[str] = set()
    for be in bib_entries:
        ck = be.get("citekey", "")
        if ck in seen_keys:
            errors.append(f"[BibTeX] Duplicate citekey: {ck}")
        seen_keys.add(ck)
        if ck not in prov_by_key:
            errors.append(f"[BibTeX] Unprovenanced citekey {ck!r} not in data/all_bib_pmids.json")
            continue
        pr = prov_by_key[ck]
        bt = ig.normalize_title(be.get("title", ""))
        pt = ig.normalize_title(str(pr.get("title") or ""))
        if not bt or bt != pt:
            errors.append(f"[BibTeX] Title mismatch on {ck!r}")
        exp_authors = pr.get("authors") or []
        exp_str = " and ".join(str(a) for a in exp_authors) if isinstance(exp_authors, list) else str(exp_authors)
        bib_toks = _normalize_author_tokens(be.get("author", ""))
        exp_toks = _normalize_author_tokens(exp_str)
        if bib_toks != exp_toks:
            extra = sorted(bib_toks - exp_toks)[:4]
            missing = sorted(exp_toks - bib_toks)[:4]
            errors.append(f"[BibTeX] Author drift on {ck!r}: extra={extra}, missing={missing}")
    return bib_entries, len(bib_entries)


def check_privacy_and_mojibake(errors: list[str]) -> int:
    # Scan all tracked public text files (never work/, data_raw/, private_outreach/, .venv/, .git/)
    skip_dirs = {"work", "data_raw", "private_outreach", ".venv", ".git", "__pycache__", ".pytest_cache", ".licenses"}
    text_exts = {".md", ".txt", ".cff", ".bib", ".json", ".csv", ".tsv", ".py", ".sh", ".tex", ".log"}
    scanned = 0
    for fp in sorted(REPO_ROOT.rglob("*")):
        if not fp.is_file():
            continue
        rel = fp.relative_to(REPO_ROOT)
        if any(part in skip_dirs for part in rel.parts):
            continue
        if fp.suffix.lower() not in text_exts and fp.name not in ("LICENSE", ".gitignore"):
            continue
        txt = fp.read_text(encoding="utf-8", errors="replace")
        scanned += 1
        if PERSONAL_PATH_RE.search(txt):
            errors.append(f"[Privacy] Personal home path leak in {rel}")
        if PRIVATE_KEY_HEADER_RE.search(txt):
            errors.append(f"[Privacy] Private key block in {rel}")
        if GENERIC_CRED_ASSIGN_RE.search(txt):
            errors.append(f"[Privacy] Possible hardcoded credential assignment in {rel}")
        # Do not self-flag MOJIBAKE_TOKENS definitions inside assert_claims.py itself
        if rel != Path("scripts/assert_claims.py"):
            for tok in MOJIBAKE_TOKENS:
                if tok in txt:
                    errors.append(f"[Mojibake] Encoding corruption token {tok!r} in {rel}")
                    break
        if fp.suffix.lower() == ".log":
            for m in LATEX_OVERFLOW_RE.finditer(txt):
                if float(m.group(1)) > 20.0:
                    errors.append(f"[Overflow] Severe LaTeX Overfull \\hbox ({m.group(1)}pt) in {rel}")
                    break
    return scanned


def check_gates(bl: ig.Blacklist, bib_entries: list[dict[str, str]], errors: list[str]) -> tuple[int, int]:
    # 1. Built-in 6/6 negative controls
    nc_ok, nc_sum = ig.run_builtin_negative_controls(bl)
    if not nc_ok:
        errors.append(
            f"[Gates] Built-in negative controls failed: caught={nc_sum['negative_controls_caught']}/{nc_sum['negative_controls_total']}"
        )

    # 2. Evaluate results/candidates_for_gates.json
    cand_path = RESULTS_DIR / "candidates_for_gates.json"
    if not cand_path.is_file():
        errors.append("[Gates] Missing results/candidates_for_gates.json")
        return 0, 0
    cands, _ = ig._load_candidates_json(cand_path)
    n_pass = 0
    n_expected_reject = 0
    for c in cands:
        res = ig.evaluate_candidate(c, blacklist=bl, bibtex_entries=bib_entries)
        exp_v = str(c.get("expected_verdict") or "PASS").strip().upper()
        if exp_v == "PASS":
            if res.verdict != "PASS":
                errors.append(f"[Gates] {res.candidate_id} ({res.gene_symbol}) expected PASS but REJECTED on {sorted(res.failed_rules())}")
            else:
                n_pass += 1
        else:
            if res.verdict != "REJECT":
                errors.append(f"[Gates] {res.candidate_id} ({res.gene_symbol}) expected REJECT but got PASS")
            else:
                n_expected_reject += 1
                exp_rules = set(c.get("expected_failed_rules") or [])
                if exp_rules and res.failed_rules() != exp_rules:
                    errors.append(
                        f"[Gates] {res.candidate_id} expected failed rules {sorted(exp_rules)}, got {sorted(res.failed_rules())}"
                    )
                exp_gates = set(c.get("expected_failed_gates") or [])
                if exp_gates and not exp_gates.issubset(res.failed_gates()):
                    errors.append(
                        f"[Gates] {res.candidate_id} expected failed gates {sorted(exp_gates)}, got {sorted(res.failed_gates())}"
                    )
    if n_pass < 5:
        errors.append(f"[Gates] Expected >=5 core PASS finalists in candidates_for_gates.json, got {n_pass}")
    return n_pass, n_expected_reject


def check_pdf(errors: list[str]) -> int:
    pdf_path = DOSSIER_DIR / "BrightBurrow_Pediatric_Surfaceome_Splice_Brief.pdf"
    if not pdf_path.is_file() or pdf_path.stat().st_size < 10000:
        errors.append("[PDF] Missing or truncated dossier/BrightBurrow_Pediatric_Surfaceome_Splice_Brief.pdf")
        return 0
    doc = pymupdf.open(str(pdf_path))
    n_pages = len(doc)
    if n_pages != 4:
        errors.append(f"[PDF] Expected exact 4 pages, got {n_pages}")
    full_text = "\n".join(page.get_text("text") for page in doc)
    doc.close()

    for tok in MOJIBAKE_TOKENS:
        if tok in full_text:
            errors.append(f"[PDF] Mojibake token {tok!r} in rendered PDF text")
            break
    if "[?]" in full_text:
        errors.append("[PDF] Unresolved citation placeholder '[?]' in rendered PDF text")
    if PERSONAL_PATH_RE.search(full_text):
        errors.append("[PDF] Personal home path leak inside rendered PDF text")
    if "{\\'e}" in full_text or "{The GTEx Consortium}" in full_text:
        errors.append("[PDF] Unstripped raw LaTeX braces found in rendered PDF text")

    required_pdf_tokens = (
        "ADGRG2",
        "DCC",
        "PANX3",
        "CHRNA9",
        "PAX7",
        "AMELX",
        "FGF8",
        "NARROW",
        "0.109",
        "56.95",
        "48.2%",
        "41.7%",
        "HONEST NEGATIVE BIOPHYSICAL QC",
        "Mooney",
        "US11459390B2",
        "MIB Agents",
        "4.28",
        "225/243",
        "23/28",
        "35159080",
        "SJC=16",
        "10.5281/zenodo.25719591",
    )
    flat_text = re.sub(r"\s+", " ", full_text)
    for tok in required_pdf_tokens:
        if tok not in flat_text:
            errors.append(f"[PDF] Required headline token {tok!r} missing from rendered PDF text")
    return n_pages


def check_metrics_and_traceability(errors: list[str]) -> None:
    audit_path = RESULTS_DIR / "audit_results.json"
    if not audit_path.is_file():
        errors.append("[Metrics] Missing results/audit_results.json")
        return
    audit = json.loads(audit_path.read_text(encoding="utf-8"))
    fn = audit["funnel"]
    fins = audit["finalists_summary"]
    hla = audit["track_b_patient_hla_cooccurrence"]
    rmsd = audit["canonical_vs_tumor_rmsd"]
    pqc = audit["track_b_pmhc_3d_negative_qc"]

    # Exact quantitative bounds on audit_results.json
    assert_pairs = [
        (fn["gencode_v39_pc_ensts_ge50aa"] == 83960, f"expected 83960 coding ENSTs, got {fn['gencode_v39_pc_ensts_ge50aa']}"),
        (fn["dual_gtex_vital32_safe_pc_ensts"] == 33573, f"expected 33573 safe ENSTs, got {fn['dual_gtex_vital32_safe_pc_ensts']}"),
        (fn["phase2_unique_genes_audited"] == 41, f"expected 41 Phase-2 genes, got {fn['phase2_unique_genes_audited']}"),
        (fn["primary_finalists_count"] == 7, f"expected 7 primary finalists, got {fn['primary_finalists_count']}"),
        (fn["secondary_conditional_count"] == 1, f"expected 1 secondary conditional, got {fn['secondary_conditional_count']}"),
        (fn["hard_rejected_count"] == 30, f"expected 30 hard rejects, got {fn['hard_rejected_count']}"),
        (fn["programmatic_references_count"] == 49, f"expected 49 refs, got {fn['programmatic_references_count']}"),
        (pqc["n_complexes_folded"] == 7 and pqc["n_passing_anchor_burial_qc"] == 0, "expected 0/7 monomer ESMFold pMHC anchor-burial QC"),
        (abs(rmsd["DCC"]["intact_flanking_domain_rmsds"]["FNIII_C_domain1_490_585"]["ca_rmsd_A"] - 0.109) < 1e-4, "DCC FNIII-C1 RMSD mismatch"),
        (abs(hla["AMELX"]["pct_all_typed_simultaneous_ge5_and_hla"] - 48.15) < 0.05, "AMELX HLA co-occurrence mismatch"),
        (abs(hla["PAX7"]["pct_all_typed_simultaneous_ge5_and_hla"] - 41.67) < 0.05, "PAX7 HLA co-occurrence mismatch"),
        (abs(hla["FGF8"]["pct_all_typed_simultaneous_ge5_and_hla"] - 18.40) < 0.05, "FGF8 HLA co-occurrence mismatch"),
        (abs(hla["MAK"]["pct_all_typed_simultaneous_ge5_and_hla"] - 39.62) < 0.05, "MAK HLA co-occurrence mismatch"),
    ]
    for cond, msg in assert_pairs:
        if not cond:
            errors.append(f"[Metrics] {msg}")

    for g in ("ADGRG2", "DCC", "PANX3", "CHRNA9", "PAX7", "AMELX", "FGF8"):
        r = fins[g]
        if r["dual_vital32_max_p95"] > 2.0 or r["ed_postnatal_brain_p95"] > 2.0 or r["gse243682_ped_cereb_max"] > 2.0:
            errors.append(f"[Metrics] Finalist {g} violates <=2.0 TPM normal safety bound")
        if r["bh_fdr_q"] >= 0.01:
            errors.append(f"[Metrics] Finalist {g} BH-FDR q={r['bh_fdr_q']} >= 0.01")

    # Traceability across README.md, PRIOR_ART.md, and dossier/TRANSLATIONAL_DOSSIER.md
    readme = (REPO_ROOT / "README.md").read_text(encoding="utf-8")
    prior_art = (REPO_ROOT / "PRIOR_ART.md").read_text(encoding="utf-8")
    dossier = (DOSSIER_DIR / "TRANSLATIONAL_DOSSIER.md").read_text(encoding="utf-8")

    for tok in ("83,960", "33,573", "41", "30 / 41", "0.109", "56.95", "48.2%", "41.7%", "18.4%", "39.6%", "NARROW", "US11459390B2", "PMID:42647168", "0/7", "-0.554", "4.28", "225/243", "23/28", "35159080", "efferent ducts", "Hippocampus=high", "MIB Agents", "skeletal_muscle_elevated", "SJC=16", "10.5281/zenodo.25719591"):
        if tok not in readme:
            errors.append(f"[Traceability] Token {tok!r} missing from README.md")
    for tok in ("NARROW", "PMID:38702309", "2610.31816", "PMID:40782352", "PMID:39972144", "PMID:42647168", "US11459390B2", "PMID:39160595"):
        if tok not in prior_art:
            errors.append(f"[Traceability] Token {tok!r} missing from PRIOR_ART.md")
    for tok in ("QDPANLQDELTV", "TTRSITDLSTPM", "EFSCSIKTGLLSDET", "FEDYSNALRPVEDTD", "FAMPVLTPL", "AQHVREQSL", "GQYGQSECL", "0.109", "56.95", "48.2%", "41.7%", "0/7", "4.28", "225/243", "23/28", "G1.6", "35159080", "skeletal_muscle_elevated", "SJC=16", "10.5281/zenodo.25719591"):
        if tok not in dossier:
            errors.append(f"[Traceability] Token {tok!r} missing from dossier/TRANSLATIONAL_DOSSIER.md")


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Discovery D05 Mechanical Claims & Gate Verifier")
    ap.add_argument("--pre-check", action="store_true", help="Run pre-reproduction SHA256, Gate 1-5, CSV, BibTeX, and privacy checks.")
    ap.add_argument("--skip-sha256", action="store_true", help="Skip SHA256SUMS.txt check (only for initial digest generation).")
    args = ap.parse_args(argv)

    errors: list[str] = []
    bl = ig.load_blacklist(DATA_DIR / "known_pediatric_surface_targets.json")

    if not args.skip_sha256:
        n_sha = check_sha256sums(errors)
    else:
        n_sha = 0

    n_csv = check_audit_csv(bl, errors)
    bib_entries, n_bib = check_bibtex_parity(errors)
    n_priv = check_privacy_and_mojibake(errors)
    n_pass, n_rej = check_gates(bl, bib_entries, errors)

    if not args.pre_check:
        for rel in REQUIRED_ARTIFACTS:
            p = REPO_ROOT / rel
            if not p.is_file() or p.stat().st_size == 0:
                errors.append(f"[Artifact] Missing or empty required file: {rel}")
        n_pages = check_pdf(errors)
        check_metrics_and_traceability(errors)
    else:
        n_pages = 0

    mode = "PRE-CHECK" if args.pre_check else "FULL-CHECK"
    if errors:
        print(f"[ASSERT_CLAIMS {mode} FAIL] {len(errors)} error(s):")
        for e in errors:
            print(f"  - {e}")
        return 1

    print(
        f"[ASSERT_CLAIMS {mode} PASS] sha256={n_sha} | csv_rows={n_csv} | bib={n_bib} "
        f"| privacy_scanned={n_priv} | gates_pass={n_pass}, expected_reject={n_rej}"
        + (f" | pdf_pages={n_pages}" if not args.pre_check else "")
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
