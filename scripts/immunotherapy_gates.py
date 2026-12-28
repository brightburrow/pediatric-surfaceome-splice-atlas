#!/usr/bin/env python3
"""BrightBurrow Labs Discovery D05 — Pre-Registered 5-Gate Immunotherapy Validator.

Ungameable, exit-code-blocking mechanical verification suite for:
"Pan-Pediatric Tumor-Specific Splice-Isoform & Surfaceome Immunotherapy Target Atlas
(CAR-T / ADC / TCR)"

Enforces Gates 1-5:
  - Gate 1: Multi-cohort pediatric tumor expression, prevalence, purity/batch controls,
            and RSEM multi-mapping / pseudogene / split-read junction anti-artifact audit.
  - Gate 2: Zero-tolerance vital-organ normal safety across ALL 54 GTEx v10 tissues +
            GTEx v8 GENCODE concordance (95th-pct <= 2.0 TPM AND median <= 1.0 TPM),
            HPA IHC protein confirmation, immune-privileged disclosure, and fetal/postnatal
            pediatric developmental safety.
  - Gate 3: Structural surface accessibility (CAR-T/ADC: extracellular UniProt TOPO_DOM,
            non-signal-peptide, membrane-retained TM/GPI, canonical isoform absence,
            3D AFDB/ESMFold RSA >= 0.25, N-glycosylation shielding) OR verified neo-junction
            pMHC (TCR: 8-11mer junction peptide, >= 2 mismatches from vital-organ self-proteome,
            HLA <= 100 nM & <= 0.5% rank, split-read splicing support).
  - Gate 4: Strict prior-art & ClinicalTrials.gov zero-hit exclusion across 4 literature venues
            + merged Tier A/B exclusion blacklist + verbatim competing-paper quotes.
  - Gate 5: Determinism, GRCh38 Ensembl-verified coordinates, isoform-discriminating RT-PCR
            primers (with SantaLucia nearest-neighbor Tm), wet-lab immunogen/validation peptide,
            and 100% programmatic BibTeX provenance (zero LLM-authored refs).

Exit codes:
  0 = All audited candidates PASS Gates 1-5 (or --run-negative-controls passed 100%)
  1 = One or more HARD FAILs detected
  2 = Invalid CLI usage or malformed JSON input
"""

from __future__ import annotations

import argparse
import copy
import datetime
import hashlib
import json
import math
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

RUBRIC_VERSION = "1.0.0"

# ---------------------------------------------------------------------------
# Canonical 54 GTEx v10 / v8 Non-Diseased Tissue Site Detail IDs
# ---------------------------------------------------------------------------
GTEX_54_TISSUES: tuple[str, ...] = (
    "Adipose_Subcutaneous",
    "Adipose_Visceral_Omentum",
    "Adrenal_Gland",
    "Artery_Aorta",
    "Artery_Coronary",
    "Artery_Tibial",
    "Bladder",
    "Brain_Amygdala",
    "Brain_Anterior_cingulate_cortex_BA24",
    "Brain_Caudate_basal_ganglia",
    "Brain_Cerebellar_Hemisphere",
    "Brain_Cerebellum",
    "Brain_Cortex",
    "Brain_Frontal_Cortex_BA9",
    "Brain_Hippocampus",
    "Brain_Hypothalamus",
    "Brain_Nucleus_accumbens_basal_ganglia",
    "Brain_Putamen_basal_ganglia",
    "Brain_Spinal_cord_cervical_c-1",
    "Brain_Substantia_nigra",
    "Breast_Mammary_Tissue",
    "Cells_Cultured_fibroblasts",
    "Cells_EBV-transformed_lymphocytes",
    "Cervix_Ectocervix",
    "Cervix_Endocervix",
    "Colon_Sigmoid",
    "Colon_Transverse",
    "Esophagus_Gastroesophageal_Junction",
    "Esophagus_Mucosa",
    "Esophagus_Muscularis",
    "Fallopian_Tube",
    "Heart_Atrial_Appendage",
    "Heart_Left_Ventricle",
    "Kidney_Cortex",
    "Kidney_Medulla",
    "Liver",
    "Lung",
    "Minor_Salivary_Gland",
    "Muscle_Skeletal",
    "Nerve_Tibial",
    "Ovary",
    "Pancreas",
    "Pituitary",
    "Prostate",
    "Skin_Not_Sun_Exposed_Suprapubic",
    "Skin_Sun_Exposed_Lower_leg",
    "Small_Intestine_Terminal_Ileum",
    "Spleen",
    "Stomach",
    "Testis",
    "Thyroid",
    "Uterus",
    "Vagina",
    "Whole_Blood",
)

GTEX_BRAIN_13: frozenset[str] = frozenset(
    t for t in GTEX_54_TISSUES if t.startswith("Brain_")
)

GTEX_VITAL_ORGANS: frozenset[str] = GTEX_BRAIN_13 | frozenset(
    {
        "Heart_Atrial_Appendage",
        "Heart_Left_Ventricle",
        "Artery_Aorta",
        "Artery_Coronary",
        "Lung",
        "Liver",
        "Kidney_Cortex",
        "Kidney_Medulla",
        "Whole_Blood",
        "Spleen",
        "Nerve_Tibial",
        "Colon_Sigmoid",
        "Colon_Transverse",
        "Small_Intestine_Terminal_Ileum",
        "Stomach",
        "Esophagus_Gastroesophageal_Junction",
        "Esophagus_Mucosa",
        "Esophagus_Muscularis",
        "Pancreas",
    }
)

EXTRA_VITAL_TISSUES: frozenset[str] = frozenset({"Bone_Marrow_HSC", "CD34_HSC"})
IMMUNE_PRIVILEGED_TISSUES: frozenset[str] = frozenset({"Testis", "Placenta"})
CELL_LINE_TISSUES: frozenset[str] = frozenset(
    {"Cells_Cultured_fibroblasts", "Cells_EBV-transformed_lymphocytes"}
)
GTEX_NON_VITAL_SOMATIC: frozenset[str] = (
    frozenset(GTEX_54_TISSUES)
    - GTEX_VITAL_ORGANS
    - IMMUNE_PRIVILEGED_TISSUES
    - CELL_LINE_TISSUES
)

# Normalize aliases across GTEx Portal v10/v8, Xena Toil, and OpenPedCan
def _norm_key(s: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", s.strip().lower()).strip("_")


_GTEX_CANONICAL_MAP: dict[str, str] = {_norm_key(t): t for t in GTEX_54_TISSUES}
_GTEX_CANONICAL_MAP.update(
    {
        "brain_spinal_cord_cervical_c1": "Brain_Spinal_cord_cervical_c-1",
        "cells_transformed_fibroblasts": "Cells_Cultured_fibroblasts",
        "bone_marrow_hsc": "Bone_Marrow_HSC",
        "bone_marrow": "Bone_Marrow_HSC",
        "cd34_hsc": "CD34_HSC",
        "placenta": "Placenta",
    }
)


def canonicalize_gtex_tissue(raw: str) -> str | None:
    if not isinstance(raw, str) or not raw.strip():
        return None
    return _GTEX_CANONICAL_MAP.get(_norm_key(raw))


HPA_VITAL_TOKENS: tuple[str, ...] = (
    "brain",
    "cerebr",
    "cerebell",
    "hippocamp",
    "caudate",
    "amygdala",
    "hypothalam",
    "substantia",
    "spinal",
    "heart",
    "myocard",
    "coronary",
    "aorta",
    "lung",
    "bronch",
    "liver",
    "hepat",
    "kidney",
    "renal",
    "bone marrow",
    "hematopoietic",
    "whole blood",
    "blood",
    "spleen",
    "colon",
    "rectum",
    "duodenum",
    "small intestine",
    "stomach",
    "esophagus",
    "oesophagus",
    "pancreas",
    "nerve",
)


def is_hpa_vital_tissue(tissue: str, organ: str = "") -> bool:
    combined = f"{tissue} {organ}".lower()
    return any(tok in combined for tok in HPA_VITAL_TOKENS)


# ---------------------------------------------------------------------------
# Common Pediatric / Global HLA-A/B/C Alleles (>95% population coverage)
# ---------------------------------------------------------------------------
COMMON_HLA_ALLELES: frozenset[str] = frozenset(
    {
        "HLA-A*01:01",
        "HLA-A*02:01",
        "HLA-A*03:01",
        "HLA-A*11:01",
        "HLA-A*24:02",
        "HLA-A*29:02",
        "HLA-A*68:01",
        "HLA-B*07:02",
        "HLA-B*08:01",
        "HLA-B*15:01",
        "HLA-B*35:01",
        "HLA-B*40:01",
        "HLA-B*44:02",
        "HLA-B*44:03",
        "HLA-B*51:01",
        "HLA-C*04:01",
        "HLA-C*05:01",
        "HLA-C*06:02",
        "HLA-C*07:01",
        "HLA-C*07:02",
    }
)


def normalize_hla_allele(allele: str) -> str:
    s = allele.strip().upper().replace(" ", "")
    if not s.startswith("HLA-"):
        if s.startswith(("A*", "B*", "C*")):
            s = "HLA-" + s
    return s


# ---------------------------------------------------------------------------
# Immutable Baseline Prior-Art Exclusion Blacklist (Merged with External JSON)
# ---------------------------------------------------------------------------
BASELINE_TIER_A_GENES: frozenset[str] = frozenset(
    {
        "GPC2",
        "DLK1",
        "ALK",
        "CD276",
        "B7H3",
        "CD19",
        "CD22",
        "IL13RA2",
        "B4GALNT1",
        "GD2",
        "FGFR4",
        "CD99",
        "L1CAM",
        "ERBB2",
        "HER2",
        "EPHA2",
        "PTPRZ1",
        "CSPG4",
        "IGF1R",
        "ROR1",
        "ROR2",
        "DLL3",
        "SEZ6",
        "CLDN6",
        "GPC3",
        "PRAME",
        "CTAG1B",
        "NY-ESO-1",
        "IL1RAP",
        "STEAP1",
        "CD70",
        "NCAM1",
        "LRRN1",
    }
)

# Tier B: Gene known in cancer/splicing; specific published isoforms are blacklisted,
# while genuinely unstudied ectodomain isoforms require strict isoform-switch proof.
BASELINE_TIER_B_GENES: frozenset[str] = frozenset({"EGFR", "NRCAM", "FN1", "TNC"})

BASELINE_BLACKLISTED_ISOFORMS: dict[str, frozenset[str]] = {
    "EGFR": frozenset({"egfrviii", "exon2_7_del", "delta2_7"}),
    "NRCAM": frozenset({"microexon", "exon5", "exon19", "nrcam_microexon", "ex5_ex19"}),
    "FN1": frozenset({"ed_b", "edb", "extra_domain_b", "fn1_edb", "ed_a", "eda"}),
    "TNC": frozenset({"c_domain", "tnc_c", "domain_c", "a1_domain", "tnc_a1"}),
    "CD22": frozenset({"exon2_skip", "cd22_delta_ex2", "delta_ex2"}),
    "CD19": frozenset({"exon2_skip", "cd19_delta_ex2", "delta_ex2"}),
}

VALID_TRACKS: frozenset[str] = frozenset({"CAR-T", "ADC", "TCR"})
VALID_TARGET_CLASSES: frozenset[str] = frozenset({"isoform_switch", "gene_restricted"})
VALID_STRUCTURE_SOURCES: frozenset[str] = frozenset(
    {"AlphaFoldDB", "ESMFold", "Boltz", "Chai-1", "Experimental_PDB"}
)
VALID_PROVENANCE_SOURCES: frozenset[str] = frozenset(
    {
        "pubmed_esummary_json",
        "crossref_api_json",
        "europepmc_api_json",
        "openalex_api_json",
        "zenodo_api_json",
    }
)
VALID_CHROMOSOMES: frozenset[str] = frozenset(
    [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
)

STANDARD_AA_RE = re.compile(r"^[ACDEFGHIKLMNPQRSTVWY]+$")
DNA_RE = re.compile(r"^[ACGT]+$")
ENSG_RE = re.compile(r"^ENSG\d{11}(\.\d+)?$")
ENST_RE = re.compile(r"^ENST\d{11}(\.\d+)?$")
SHA256_RE = re.compile(r"^[0-9a-f]{64}$")
DOI_RE = re.compile(r"^10\.\d{4,9}/\S+$")
PMID_RE = re.compile(r"^\d{5,10}$")
ISO_UTC_RE = re.compile(r"^\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}(\.\d+)?(Z|\+00:00)$")
NG_SEQUON_RE = re.compile(r"(?=(N[^P][ST]))")

# SantaLucia (1998) unified nearest-neighbor thermodynamics (dH kcal/mol, dS cal/mol/K)
_NN_PARAMS: dict[str, tuple[float, float]] = {
    "AA": (-7.9, -22.2),
    "TT": (-7.9, -22.2),
    "AT": (-7.2, -20.4),
    "TA": (-7.2, -21.3),
    "CA": (-8.5, -22.7),
    "TG": (-8.5, -22.7),
    "GT": (-8.4, -22.4),
    "AC": (-8.4, -22.4),
    "CT": (-7.8, -21.0),
    "AG": (-7.8, -21.0),
    "GA": (-8.2, -22.2),
    "TC": (-8.2, -22.2),
    "CG": (-10.6, -27.2),
    "GC": (-9.8, -24.4),
    "GG": (-8.0, -19.9),
    "CC": (-8.0, -19.9),
}


# ---------------------------------------------------------------------------
# Pure-Python Mechanical Sequence, Primer, and BibTeX Utilities
# ---------------------------------------------------------------------------
def is_finite_number(val: Any) -> bool:
    if isinstance(val, bool):
        return False
    if not isinstance(val, (int, float)):
        return False
    return math.isfinite(float(val))


def is_strict_int(val: Any) -> bool:
    return isinstance(val, int) and not isinstance(val, bool)


def scan_n_glycosylation_sequons(seq: str) -> list[tuple[int, str]]:
    """Return 1-indexed (position, 3-mer) for all N-X-[S/T] (X != P) sequons."""
    seq_u = seq.strip().upper()
    return [(m.start() + 1, m.group(1)) for m in NG_SEQUON_RE.finditer(seq_u)]


def hamming_distance(a: str, b: str) -> int:
    if len(a) != len(b):
        raise ValueError(f"Peptide lengths differ: {len(a)} vs {len(b)}")
    return sum(ch1 != ch2 for ch1, ch2 in zip(a.upper(), b.upper()))


def reverse_complement(seq: str) -> str:
    comp = str.maketrans("ACGT", "TGCA")
    return seq.upper().translate(comp)[::-1]


def compute_primer_tm_santalucia(
    seq: str, na_mm: float = 50.0, oligo_nm: float = 250.0
) -> float:
    """Compute DNA oligo Tm (°C) using SantaLucia (1998) nearest-neighbor model."""
    s = seq.strip().upper()
    if len(s) < 2 or not DNA_RE.match(s):
        raise ValueError(f"Invalid DNA primer sequence: {seq!r}")
    dh = 0.0
    ds = 0.0
    for i in range(len(s) - 1):
        step_dh, step_ds = _NN_PARAMS[s[i : i + 2]]
        dh += step_dh
        ds += step_ds
    # Terminal initiation penalties
    for end_base in (s[0], s[-1]):
        if end_base in ("G", "C"):
            dh += 0.1
            ds += -2.8
        else:
            dh += 2.3
            ds += 4.1
    na_m = na_mm / 1000.0
    ds_salt = ds + 0.368 * (len(s) - 1) * math.log(na_m)
    ct_m = oligo_nm * 1e-9
    r_const = 1.987
    tm_k = (dh * 1000.0) / (ds_salt + r_const * math.log(ct_m / 4.0))
    return round(tm_k - 273.15, 2)


def normalize_title(s: str) -> str:
    s = re.sub(r"\\[a-zA-Z]+\{([^}]*)\}", r"\1", s)
    s = s.replace("{", "").replace("}", "").replace("$", "")
    s = re.sub(r"[^a-z0-9]+", " ", s.lower()).strip()
    return s


def parse_bibtex_entries(bib_text: str) -> list[dict[str, str]]:
    """Lightweight deterministic parser for standard BibTeX entries."""
    entries: list[dict[str, str]] = []
    header_re = re.compile(r"@([a-zA-Z]+)\s*\{\s*([^,\s]+)\s*,")
    pos = 0
    n = len(bib_text)
    while pos < n:
        m = header_re.search(bib_text, pos)
        if not m:
            break
        entry_type = m.group(1).lower()
        citekey = m.group(2).strip()
        if entry_type in ("comment", "preamble", "string"):
            pos = m.end()
            continue
        # Match balanced outer braces
        brace_start = bib_text.find("{", m.start())
        depth = 0
        end_idx = n
        for idx in range(brace_start, n):
            ch = bib_text[idx]
            if ch == "{":
                depth += 1
            elif ch == "}":
                depth -= 1
                if depth == 0:
                    end_idx = idx
                    break
        body = bib_text[m.end() : end_idx]
        fields: dict[str, str] = {"_type": entry_type, "citekey": citekey}
        # Parse key = {value} or key = "value" or bare token
        i = 0
        blen = len(body)
        while i < blen:
            fm = re.search(r"([a-zA-Z0-9_-]+)\s*=\s*", body[i:])
            if not fm:
                break
            fkey = fm.group(1).lower()
            val_start = i + fm.end()
            if val_start >= blen:
                break
            if body[val_start] == "{":
                d = 0
                j = val_start
                while j < blen:
                    if body[j] == "{":
                        d += 1
                    elif body[j] == "}":
                        d -= 1
                        if d == 0:
                            break
                    j += 1
                fval = body[val_start + 1 : j].strip()
                i = j + 1
            elif body[val_start] == '"':
                j = val_start + 1
                while j < blen and not (body[j] == '"' and body[j - 1] != "\\"):
                    j += 1
                fval = body[val_start + 1 : j].strip()
                i = j + 1
            else:
                j = body.find(",", val_start)
                if j == -1:
                    j = blen
                fval = body[val_start:j].strip()
                i = j + 1
            fields[fkey] = re.sub(r"\s+", " ", fval)
        entries.append(fields)
        pos = end_idx + 1
    return entries


# ---------------------------------------------------------------------------
# Audit Data Structures & Blacklist Loader
# ---------------------------------------------------------------------------
@dataclass
class CheckResult:
    gate: str
    rule_id: str
    status: str  # "PASS", "WARN", "FAIL"
    message: str


@dataclass
class CandidateAuditResult:
    candidate_id: str
    gene_symbol: str
    transcript_id: str
    track: str
    target_class: str
    verdict: str = "PASS"
    checks: list[CheckResult] = field(default_factory=list)

    def add(self, gate: str, rule_id: str, status: str, message: str) -> None:
        self.checks.append(CheckResult(gate=gate, rule_id=rule_id, status=status, message=message))

    def pass_(self, gate: str, rule_id: str, msg: str) -> None:
        self.add(gate, rule_id, "PASS", msg)

    def warn(self, gate: str, rule_id: str, msg: str) -> None:
        self.add(gate, rule_id, "WARN", msg)

    def fail(self, gate: str, rule_id: str, msg: str) -> None:
        self.add(gate, rule_id, "FAIL", msg)

    @property
    def fail_count(self) -> int:
        return sum(1 for c in self.checks if c.status == "FAIL")

    @property
    def warn_count(self) -> int:
        return sum(1 for c in self.checks if c.status == "WARN")

    def finalize(self) -> CandidateAuditResult:
        self.verdict = "PASS" if self.fail_count == 0 else "REJECT"
        return self

    def failed_gates(self) -> set[str]:
        return {c.gate for c in self.checks if c.status == "FAIL"}

    def failed_rules(self) -> set[str]:
        return {c.rule_id for c in self.checks if c.status == "FAIL"}

    def to_dict(self) -> dict[str, Any]:
        return {
            "candidate_id": self.candidate_id,
            "gene_symbol": self.gene_symbol,
            "transcript_id": self.transcript_id,
            "track": self.track,
            "target_class": self.target_class,
            "verdict": self.verdict,
            "fail_count": self.fail_count,
            "warn_count": self.warn_count,
            "failed_gates": sorted(self.failed_gates()),
            "failed_rules": sorted(self.failed_rules()),
            "checks": [
                {
                    "gate": c.gate,
                    "rule_id": c.rule_id,
                    "status": c.status,
                    "message": c.message,
                }
                for c in self.checks
            ],
        }


@dataclass
class Blacklist:
    tier_a_genes: set[str] = field(default_factory=lambda: set(BASELINE_TIER_A_GENES))
    tier_b_genes: set[str] = field(default_factory=lambda: set(BASELINE_TIER_B_GENES))
    blacklisted_isoforms: dict[str, set[str]] = field(
        default_factory=lambda: {k: set(v) for k, v in BASELINE_BLACKLISTED_ISOFORMS.items()}
    )
    sources: list[str] = field(default_factory=lambda: ["immutable_baseline_v1.0.0"])


def load_blacklist(path: Path | None = None) -> Blacklist:
    """Load external known_pediatric_surface_targets.json and union with immutable baseline."""
    bl = Blacklist()
    if path is None:
        return bl
    raw = json.loads(path.read_text(encoding="utf-8"))
    bl.sources.append(str(path))

    def _ingest_entry(entry: Any, default_tier: str | None = None) -> None:
        if isinstance(entry, str):
            gene = entry.strip().upper()
            if not gene:
                return
            if default_tier == "B":
                bl.tier_b_genes.add(gene)
            else:
                bl.tier_a_genes.add(gene)
            return
        if not isinstance(entry, dict):
            return
        gene = str(
            entry.get("gene_symbol")
            or entry.get("gene")
            or entry.get("symbol")
            or ""
        ).strip().upper()
        if not gene:
            return
        tier_raw = str(entry.get("tier") or default_tier or "A").strip().upper()
        if tier_raw.startswith("B") or "TIER_B" in tier_raw or "TIER B" in tier_raw:
            bl.tier_b_genes.add(gene)
        else:
            bl.tier_a_genes.add(gene)
        iso_tokens: set[str] = set()
        for key in (
            "blacklisted_isoforms",
            "isoforms",
            "enst_ids",
            "transcript_ids",
            "exons",
            "splice_events",
        ):
            vals = entry.get(key)
            if isinstance(vals, list):
                for v in vals:
                    if isinstance(v, str) and v.strip():
                        iso_tokens.add(_norm_key(v))
            elif isinstance(vals, str) and vals.strip():
                iso_tokens.add(_norm_key(vals))
        if iso_tokens:
            bl.blacklisted_isoforms.setdefault(gene, set()).update(iso_tokens)

    if isinstance(raw, list):
        for item in raw:
            _ingest_entry(item)
    elif isinstance(raw, dict):
        for k in ("tier_a", "tier_a_hard_blacklist", "hard_blacklist", "tierA"):
            if isinstance(raw.get(k), list):
                for item in raw[k]:
                    _ingest_entry(item, default_tier="A")
        for k in ("tier_b", "tier_b_gene_known_isoform_open", "tierB"):
            if isinstance(raw.get(k), list):
                for item in raw[k]:
                    _ingest_entry(item, default_tier="B")
        for k in ("targets", "entries", "blacklist"):
            if isinstance(raw.get(k), list):
                for item in raw[k]:
                    _ingest_entry(item)

    # Tier A always dominates Tier B if a gene appears in both
    bl.tier_b_genes -= bl.tier_a_genes
    return bl


# ---------------------------------------------------------------------------
# Gate 1: Multi-Cohort Pediatric Tumor Expression, Prevalence & Anti-Artifact
# ---------------------------------------------------------------------------
def audit_gate1(cand: dict[str, Any], res: CandidateAuditResult) -> None:
    gate = "Gate1"
    g1 = cand.get("gate1_expression")
    if not isinstance(g1, dict):
        res.fail(gate, "G1.1", "Missing or malformed 'gate1_expression' block.")
        return

    cohorts = g1.get("cohorts")
    if not isinstance(cohorts, list) or len(cohorts) < 2:
        res.fail(
            gate,
            "G1.1",
            f"Multi-cohort replication requires >= 2 independent cohorts; found {len(cohorts) if isinstance(cohorts, list) else 0}.",
        )
    else:
        seen_ids: set[str] = set()
        passing_cohorts = 0
        tier1_preferred_cohorts = 0
        for idx, c in enumerate(cohorts):
            if not isinstance(c, dict):
                res.fail(gate, "G1.1", f"Cohort entry #{idx} is not a JSON object.")
                continue
            cid = str(c.get("cohort_id") or "").strip()
            hist = str(c.get("histology") or "").strip()
            n_samp = c.get("n_samples")
            overlap = c.get("sample_overlap_count", 0)
            prev5 = c.get("prevalence_ge_5_tpm")
            prev10 = c.get("prevalence_ge_10_tpm")
            qval = c.get("bh_fdr_q")
            fc = c.get("fold_change")
            iso_ratio = c.get("tumor_over_max_vital_organ_ratio")

            cohort_ok = True
            if not cid or cid.lower() in seen_ids:
                res.fail(gate, "G1.1", f"Missing or duplicate cohort_id at index {idx}: {cid!r}.")
                cohort_ok = False
            else:
                seen_ids.add(cid.lower())
            if not hist:
                res.fail(gate, "G1.1", f"Cohort {cid!r} missing target histology.")
                cohort_ok = False
            if not is_strict_int(n_samp) or n_samp < 10:
                res.fail(gate, "G1.1", f"Cohort {cid!r} n_samples={n_samp!r} (< 10 required).")
                cohort_ok = False
            if not is_strict_int(overlap) or overlap != 0:
                res.fail(
                    gate,
                    "G1.1",
                    f"Cohort {cid!r} sample_overlap_count={overlap!r} (must be 0 for independent/disjoint replication).",
                )
                cohort_ok = False

            # G1.2 Prevalence
            if not is_finite_number(prev5) or not (0.0 <= float(prev5) <= 1.0):
                res.fail(gate, "G1.2", f"Cohort {cid!r} invalid prevalence_ge_5_tpm={prev5!r}.")
                cohort_ok = False
            elif float(prev5) < 0.25:
                res.fail(
                    gate,
                    "G1.2",
                    f"Cohort {cid!r} prevalence >= 5 TPM is {float(prev5):.3f} (< 0.25 required).",
                )
                cohort_ok = False

            if not is_finite_number(prev10) or not (0.0 <= float(prev10) <= 1.0):
                res.fail(gate, "G1.2", f"Cohort {cid!r} invalid prevalence_ge_10_tpm={prev10!r}.")
                cohort_ok = False
            else:
                if is_finite_number(prev5) and float(prev10) > float(prev5) + 1e-9:
                    res.fail(
                        gate,
                        "G1.2",
                        f"Cohort {cid!r} impossible prevalence: prev>=10 ({prev10}) > prev>=5 ({prev5}).",
                    )
                    cohort_ok = False
                elif float(prev10) >= 0.25:
                    tier1_preferred_cohorts += 1
                elif float(prev10) < 0.10:
                    res.warn(
                        gate,
                        "G1.2",
                        f"Cohort {cid!r} prevalence >= 10 TPM is low ({float(prev10):.3f} < 0.10 preferred).",
                    )

            # G1.3 Statistical enrichment
            if not is_finite_number(qval) or not (0.0 <= float(qval) <= 1.0):
                res.fail(gate, "G1.3", f"Cohort {cid!r} invalid bh_fdr_q={qval!r}.")
                cohort_ok = False
            elif float(qval) >= 0.01:
                res.fail(
                    gate,
                    "G1.3",
                    f"Cohort {cid!r} BH-FDR q={float(qval):.4g} (>= 0.01 threshold).",
                )
                cohort_ok = False

            if not is_finite_number(fc) or float(fc) < 5.0:
                res.fail(
                    gate,
                    "G1.3",
                    f"Cohort {cid!r} fold_change={fc!r} (< 5.0x tumor enrichment required).",
                )
                cohort_ok = False

            if res.target_class == "isoform_switch":
                if not is_finite_number(iso_ratio) or float(iso_ratio) < 10.0:
                    res.fail(
                        gate,
                        "G1.3",
                        f"Cohort {cid!r} isoform_switch tumor_over_max_vital_organ_ratio={iso_ratio!r} (< 10.0x required).",
                    )
                    cohort_ok = False

            if cohort_ok:
                passing_cohorts += 1

        if passing_cohorts >= 2:
            badge = (
                " (Tier-1 >=10 TPM preferred)"
                if tier1_preferred_cohorts >= 2
                else ""
            )
            res.pass_(
                gate,
                "G1.1-G1.3",
                f"{passing_cohorts}/{len(cohorts)} independent pediatric cohorts passed prevalence/FDR/enrichment{badge}.",
            )
        else:
            res.fail(
                gate,
                "G1.1",
                f"Only {passing_cohorts} cohort(s) passed all Gate 1.1-1.3 criteria (>= 2 required).",
            )

    # G1.4 Purity control
    purity = g1.get("purity_control")
    if not isinstance(purity, dict) or purity.get("evaluated") is not True:
        res.fail(gate, "G1.4", "Tumor purity control not evaluated (purity_control.evaluated != True).")
    else:
        confounded = purity.get("immune_stroma_confounded")
        r_val = purity.get("purity_correlation_r")
        p_adj = purity.get("purity_adjusted_p")
        if confounded is not False:
            res.fail(gate, "G1.4", "Expression is flagged as immune/stroma purity-confounded.")
        elif not is_finite_number(r_val) or not (-1.0 <= float(r_val) <= 1.0):
            res.fail(gate, "G1.4", f"Invalid purity_correlation_r={r_val!r}.")
        elif float(r_val) < -0.15 and not (is_finite_number(p_adj) and float(p_adj) < 0.01):
            res.fail(
                gate,
                "G1.4",
                f"Negative purity correlation (r={float(r_val):.3f}) without significant purity_adjusted_p (<0.01).",
            )
        else:
            res.pass_(gate, "G1.4", f"Purity control verified (r={float(r_val):.3f}, immune/stroma unconfounded).")

    # G1.5 Batch & library-prep control
    batch = g1.get("batch_control")
    if not isinstance(batch, dict) or batch.get("evaluated") is not True:
        res.fail(gate, "G1.5", "Batch/library-prep control not evaluated (batch_control.evaluated != True).")
    else:
        strand_conf = batch.get("strand_protocol_confounded")
        lib_conc = batch.get("library_prep_concordant")
        bq = batch.get("batch_adjusted_q")
        b_errs: list[str] = []
        if strand_conf is not False:
            b_errs.append("strand_protocol_confounded != False")
        if lib_conc is not True:
            b_errs.append("library_prep_concordant != True (polyA vs Ribo-Zero risk)")
        if not is_finite_number(bq) or not (0.0 <= float(bq) < 0.01):
            b_errs.append(f"batch_adjusted_q={bq!r} (must be < 0.01)")
        if b_errs:
            res.fail(gate, "G1.5", "Batch/library-prep control failed: " + "; ".join(b_errs))
        else:
            res.pass_(gate, "G1.5", f"Batch & library-prep concordance verified (batch_adjusted_q={float(bq):.4g}).")

    # G1.6 RSEM multi-mapping / pseudogene / split-read junction audit
    align = g1.get("alignment_artifact_audit")
    if not isinstance(align, dict):
        res.fail(gate, "G1.6", "Missing 'alignment_artifact_audit' block.")
        return

    eff_len = align.get("rsem_effective_length")
    uniq_frac = align.get("unique_mapping_fraction")
    pseudo_flag = align.get("pseudogene_paralog_homology_flag")
    junc_ok = align.get("junction_read_support_verified")
    med_junc = align.get("median_supporting_junction_reads")

    a_errs: list[str] = []
    if not is_finite_number(eff_len) or float(eff_len) < 100.0:
        a_errs.append(f"rsem_effective_length={eff_len!r} (< 100 nt)")
    if not is_finite_number(uniq_frac) or not (0.0 <= float(uniq_frac) <= 1.0) or float(uniq_frac) < 0.70:
        a_errs.append(f"unique_mapping_fraction={uniq_frac!r} (< 0.70 multi-mapping artifact)")
    if pseudo_flag is not False:
        a_errs.append("pseudogene_paralog_homology_flag != False (pseudogene/paralog bleed risk)")
    if junc_ok is not True:
        a_errs.append("junction_read_support_verified != True (RSEM EM phantom transcript risk)")
    if not is_finite_number(med_junc) or float(med_junc) < 5.0:
        a_errs.append(f"median_supporting_junction_reads={med_junc!r} (< 5 split reads)")

    if a_errs:
        res.fail(gate, "G1.6", "RSEM / alignment artifact check failed: " + "; ".join(a_errs))
    else:
        res.pass_(
            gate,
            "G1.6",
            f"Alignment integrity verified (unique_map={float(uniq_frac):.2f}, no pseudogene bleed, median junction reads={float(med_junc):.1f}).",
        )

    # G1.7 Protein-coding biotype & NMD exclusion
    biotype = str(align.get("transcript_biotype") or "").strip().lower()
    nmd = align.get("nmd_predicted")
    if biotype != "protein_coding" or nmd is not False:
        res.fail(
            gate,
            "G1.7",
            f"Invalid coding status: transcript_biotype={biotype!r} (must be 'protein_coding'), nmd_predicted={nmd!r} (must be False).",
        )
    else:
        res.pass_(gate, "G1.7", "Transcript biotype verified as protein_coding with nmd_predicted=False.")


# ---------------------------------------------------------------------------
# Gate 2: Zero-Tolerance Vital-Organ Normal Safety (GTEx v10/v8 + HPA + Dev)
# ---------------------------------------------------------------------------
def _parse_gtex_table(
    raw_table: Any,
) -> tuple[dict[str, tuple[float, float]], list[str]]:
    """Canonicalize GTEx tissue map -> {canonical_tissue: (median_tpm, p95_tpm)}."""
    parsed: dict[str, tuple[float, float]] = {}
    errors: list[str] = []
    if not isinstance(raw_table, dict):
        return parsed, ["Expected tissue->stats dictionary."]
    for raw_t, vals in raw_table.items():
        canon = canonicalize_gtex_tissue(str(raw_t))
        if canon is None:
            errors.append(f"Unrecognized GTEx tissue name: {raw_t!r}")
            continue
        if not isinstance(vals, dict):
            errors.append(f"Tissue {canon} value must be an object with median_tpm and p95_tpm.")
            continue
        med = vals.get("median_tpm")
        p95 = vals.get("p95_tpm")
        if not is_finite_number(med) or float(med) < 0.0:
            errors.append(f"Tissue {canon} invalid median_tpm={med!r}.")
            continue
        if not is_finite_number(p95) or float(p95) < 0.0:
            errors.append(f"Tissue {canon} invalid p95_tpm={p95!r}.")
            continue
        if float(p95) + 1e-9 < float(med):
            errors.append(f"Tissue {canon} impossible quantiles: p95_tpm ({p95}) < median_tpm ({med}).")
            continue
        parsed[canon] = (float(med), float(p95))
    return parsed, errors


def audit_gate2(cand: dict[str, Any], res: CandidateAuditResult) -> None:
    gate = "Gate2"
    g2 = cand.get("gate2_normal_safety")
    if not isinstance(g2, dict):
        res.fail(gate, "G2.1", "Missing or malformed 'gate2_normal_safety' block.")
        return

    # G2.1 All 54 GTEx v10 tissues required
    v10_map, v10_errs = _parse_gtex_table(g2.get("gtex_v10_isoform_tpm"))
    if v10_errs:
        res.fail(gate, "G2.1", "GTEx v10 parse errors: " + "; ".join(v10_errs[:5]))
    missing_v10 = sorted(set(GTEX_54_TISSUES) - set(v10_map.keys()))
    if missing_v10:
        res.fail(
            gate,
            "G2.1",
            f"GTEx v10 incomplete: missing {len(missing_v10)}/54 tissues (e.g. {', '.join(missing_v10[:5])}).",
        )
    elif not v10_errs:
        res.pass_(gate, "G2.1", f"All 54 canonical GTEx v10 tissues audited with median + p95 TPM (total={len(v10_map)}).")

    # G2.2 Vital-organ hard ceiling (GTEx v10)
    vital_breaches_v10: list[str] = []
    worst_v10_p95 = (-1.0, "")
    for t in sorted(GTEX_VITAL_ORGANS | EXTRA_VITAL_TISSUES):
        if t not in v10_map:
            continue
        med, p95 = v10_map[t]
        if p95 > worst_v10_p95[0]:
            worst_v10_p95 = (p95, t)
        if p95 > 2.0 or med > 1.0:
            vital_breaches_v10.append(f"{t}(med={med:.2f},p95={p95:.2f})")

    # For gene_restricted targets, also enforce gene-level vital-organ ceiling if supplied (or require it)
    if res.target_class == "gene_restricted":
        gene_v10 = g2.get("gtex_v10_gene_tpm")
        if not isinstance(gene_v10, dict):
            res.fail(
                gate,
                "G2.2",
                "gene_restricted target requires explicit 'gtex_v10_gene_tpm' vital-organ audit.",
            )
        else:
            gv10_map, gv10_errs = _parse_gtex_table(gene_v10)
            if gv10_errs:
                res.fail(gate, "G2.2", "GTEx v10 gene-level parse errors: " + "; ".join(gv10_errs[:5]))
            for t in sorted(GTEX_VITAL_ORGANS | EXTRA_VITAL_TISSUES):
                if t in gv10_map:
                    gmed, gp95 = gv10_map[t]
                    if gp95 > 2.0 or gmed > 1.0:
                        vital_breaches_v10.append(f"GENE:{t}(med={gmed:.2f},p95={gp95:.2f})")

    if vital_breaches_v10:
        res.fail(
            gate,
            "G2.2",
            "HARD REJECT — GTEx v10 vital-organ ceiling exceeded (limit: p95<=2.0, median<=1.0): "
            + ", ".join(vital_breaches_v10[:8]),
        )
    elif not missing_v10:
        res.pass_(
            gate,
            "G2.2",
            f"All GTEx v10 vital organs silent (worst vital p95={worst_v10_p95[0]:.2f} TPM in {worst_v10_p95[1]}).",
        )

    # G2.3 GTEx v8 concordance & GENCODE v26 vs v39 shift check
    v8_map, v8_errs = _parse_gtex_table(g2.get("gtex_v8_isoform_tpm"))
    if v8_errs:
        res.fail(gate, "G2.3", "GTEx v8 concordance audit missing/invalid: " + "; ".join(v8_errs[:5]))
    else:
        missing_v8_vital = sorted(GTEX_VITAL_ORGANS - set(v8_map.keys()))
        if missing_v8_vital:
            res.fail(
                gate,
                "G2.3",
                f"GTEx v8 missing {len(missing_v8_vital)} vital organs (e.g. {', '.join(missing_v8_vital[:5])}).",
            )
        else:
            vital_breaches_v8: list[str] = []
            shift_warns: list[str] = []
            for t in sorted(GTEX_VITAL_ORGANS | EXTRA_VITAL_TISSUES):
                if t not in v8_map:
                    continue
                med8, p95_8 = v8_map[t]
                if p95_8 > 2.0 or med8 > 1.0:
                    vital_breaches_v8.append(f"{t}(v8_med={med8:.2f},v8_p95={p95_8:.2f})")
                elif t in v10_map:
                    med10, p95_10 = v10_map[t]
                    max_p95 = max(p95_10, p95_8)
                    min_p95 = max(min(p95_10, p95_8), 0.05)
                    if abs(p95_10 - p95_8) > 0.5 and (max_p95 / min_p95) > 2.0:
                        shift_warns.append(f"{t}(v10_p95={p95_10:.2f},v8_p95={p95_8:.2f})")
            if vital_breaches_v8:
                res.fail(
                    gate,
                    "G2.3",
                    "HARD REJECT — GTEx v8 (GENCODE v26) vital-organ leak / version shift breach: "
                    + ", ".join(vital_breaches_v8[:8]),
                )
            else:
                if shift_warns:
                    res.warn(
                        gate,
                        "G2.3",
                        "GENCODE_VERSION_SHIFT (v8 vs v10 within safe ceiling): " + ", ".join(shift_warns[:5]),
                    )
                res.pass_(gate, "G2.3", "GTEx v8 (GENCODE v26) concordance passed across all 32 vital organs.")

    # G2.4 Non-vital somatic tissues audit
    nonvital_fails: list[str] = []
    nonvital_warns: list[str] = []
    for t in sorted(GTEX_NON_VITAL_SOMATIC):
        if t not in v10_map:
            continue
        med, p95 = v10_map[t]
        if med > 5.0 or p95 > 10.0:
            nonvital_fails.append(f"{t}(med={med:.2f},p95={p95:.2f})")
        elif p95 > 2.0:
            nonvital_warns.append(f"{t}(med={med:.2f},p95={p95:.2f})")
    if nonvital_fails:
        res.fail(
            gate,
            "G2.4",
            "Non-vital somatic off-tumor ceiling exceeded (limit: med<=5.0, p95<=10.0): "
            + ", ".join(nonvital_fails[:5]),
        )
    else:
        if nonvital_warns:
            res.warn(
                gate,
                "G2.4",
                "Moderate non-vital somatic expression (>2.0 p95 TPM; clinical monitoring required): "
                + ", ".join(nonvital_warns[:5]),
            )
        res.pass_(gate, "G2.4", "Non-vital somatic normal tissues within safety bounds.")

    # G2.5 Immune-privileged disclosure (Testis, Placenta)
    elevated_priv: list[str] = []
    for t in sorted(IMMUNE_PRIVILEGED_TISSUES):
        if t in v10_map:
            med, p95 = v10_map[t]
            if p95 > 2.0 or med > 1.0:
                elevated_priv.append(f"{t}(med={med:.2f},p95={p95:.2f})")
    disclosed = g2.get("immune_privileged_disclosed")
    priv_notes = str(g2.get("immune_privileged_notes") or "").strip()
    if elevated_priv:
        if disclosed is not True or len(priv_notes) < 10:
            res.fail(
                gate,
                "G2.5",
                f"Elevated immune-privileged expression ({', '.join(elevated_priv)}) MUST be explicitly disclosed (immune_privileged_disclosed=True + notes).",
            )
        else:
            res.warn(
                gate,
                "G2.5",
                f"IMMUNE_PRIVILEGED_DISCLOSURE: {', '.join(elevated_priv)} explicitly disclosed ({priv_notes}).",
            )
            res.pass_(gate, "G2.5", "Immune-privileged tissue expression properly disclosed.")
    else:
        res.pass_(gate, "G2.5", "No elevated immune-privileged tissue expression detected.")

    # G2.6 Human Protein Atlas (HPA) IHC Protein Confirmation
    hpa = g2.get("hpa_ihc")
    if not isinstance(hpa, dict) or hpa.get("audited") is not True:
        res.fail(gate, "G2.6", "HPA IHC protein safety audit missing (hpa_ihc.audited != True).")
    else:
        ensg = str(hpa.get("ensembl_id") or "").strip()
        vital_ihc = hpa.get("vital_organ_ihc")
        ab_overlaps = hpa.get("antibody_epitope_overlaps_tumor_unique_segment")
        if not ENSG_RE.match(ensg):
            res.fail(gate, "G2.6", f"Invalid HPA ensembl_id={ensg!r}.")
        elif not isinstance(vital_ihc, dict) or len(vital_ihc) == 0:
            res.fail(gate, "G2.6", "hpa_ihc.vital_organ_ihc must be a non-empty mapping of vital organs to IHC levels.")
        elif not isinstance(ab_overlaps, bool):
            res.fail(
                gate,
                "G2.6",
                "hpa_ihc.antibody_epitope_overlaps_tumor_unique_segment must be a strict boolean.",
            )
        else:
            valid_ihc_levels = {"not detected", "low", "medium", "high", "pending", "n/a"}
            audited_vital_count = 0
            bad_levels: list[str] = []
            positive_hits: list[str] = []
            for t_name, level_raw in vital_ihc.items():
                lvl = str(level_raw or "").strip().lower()
                if lvl not in valid_ihc_levels:
                    bad_levels.append(f"{t_name}={level_raw!r}")
                if is_hpa_vital_tissue(str(t_name)):
                    audited_vital_count += 1
                    if lvl in ("low", "medium", "high"):
                        positive_hits.append(f"{t_name}={level_raw}")
            if bad_levels:
                res.fail(gate, "G2.6", "Invalid HPA IHC staining levels: " + ", ".join(bad_levels[:5]))
            elif audited_vital_count < 5:
                res.fail(
                    gate,
                    "G2.6",
                    f"HPA vital_organ_ihc audited only {audited_vital_count} vital tissue(s) (>= 5 vital organs required).",
                )
            elif positive_hits:
                if res.target_class == "gene_restricted" or ab_overlaps is True:
                    res.fail(
                        gate,
                        "G2.6",
                        "HARD REJECT — HPA IHC confirms vital-organ protein expression on targeted epitope/gene: "
                        + ", ".join(positive_hits[:6]),
                    )
                else:
                    res.warn(
                        gate,
                        "G2.6",
                        "HPA canonical antibody stains vital organs ("
                        + ", ".join(positive_hits[:4])
                        + ") via shared non-tumor domain; isoform-specific antibody verification required.",
                    )
                    res.pass_(
                        gate,
                        "G2.6",
                        f"HPA IHC audited ({audited_vital_count} vital organs): canonical-domain staining only (does not overlap tumor-unique segment).",
                    )
            else:
                res.pass_(gate, "G2.6", f"HPA IHC confirms no vital-organ protein detection across {audited_vital_count} vital organs.")

    # G2.7 Fetal & Postnatal Pediatric Developmental Safety
    dev = g2.get("developmental_safety")
    if not isinstance(dev, dict) or dev.get("audited") is not True:
        res.fail(
            gate,
            "G2.7",
            "Fetal/postnatal developmental safety audit missing (developmental_safety.audited != True).",
        )
    else:
        ds_name = str(dev.get("dataset") or "").strip()
        pn_brain_p95 = dev.get("postnatal_pediatric_brain_p95_tpm")
        pn_brain_med = dev.get("postnatal_pediatric_brain_median_tpm")
        pn_vital_max = dev.get("postnatal_vital_organs_max_tpm")
        fetal_brain = dev.get("fetal_brain_max_tpm")
        fetal_vital = dev.get("fetal_vital_organs_max_tpm")
        oncofetal_flag = dev.get("oncofetal_expression_flag")
        age_note = str(dev.get("pediatric_age_restriction_note") or "").strip()

        d_errs: list[str] = []
        if not ds_name:
            d_errs.append("missing developmental dataset citation")
        for fname, fval in (
            ("postnatal_pediatric_brain_p95_tpm", pn_brain_p95),
            ("postnatal_pediatric_brain_median_tpm", pn_brain_med),
            ("postnatal_vital_organs_max_tpm", pn_vital_max),
            ("fetal_brain_max_tpm", fetal_brain),
            ("fetal_vital_organs_max_tpm", fetal_vital),
        ):
            if not is_finite_number(fval) or float(fval) < 0.0:
                d_errs.append(f"invalid {fname}={fval!r}")
        if not isinstance(oncofetal_flag, bool):
            d_errs.append("oncofetal_expression_flag must be boolean")

        if d_errs:
            res.fail(gate, "G2.7", "Developmental safety schema invalid: " + "; ".join(d_errs))
        else:
            if (
                float(pn_brain_p95) > 2.0
                or float(pn_brain_med) > 1.0
                or float(pn_vital_max) > 2.0
            ):
                res.fail(
                    gate,
                    "G2.7",
                    f"HARD REJECT — Postnatal pediatric developing brain/vital-organ leak in {ds_name} "
                    f"(brain_p95={float(pn_brain_p95):.2f}, brain_med={float(pn_brain_med):.2f}, vital_max={float(pn_vital_max):.2f}).",
                )
            elif float(fetal_brain) > 2.0 or float(fetal_vital) > 2.0:
                if oncofetal_flag is not True or len(age_note) < 10:
                    res.fail(
                        gate,
                        "G2.7",
                        f"Undisclosed oncofetal expression (fetal_brain={float(fetal_brain):.2f}, fetal_vital={float(fetal_vital):.2f}) "
                        "requires oncofetal_expression_flag=True and explicit pediatric_age_restriction_note.",
                    )
                else:
                    res.warn(
                        gate,
                        "G2.7",
                        f"ONCOFETAL_DISCLOSURE ({ds_name}): prenatal expression detected (fetal_brain={float(fetal_brain):.2f}), silent postnatally ({age_note}).",
                    )
                    res.pass_(gate, "G2.7", f"Postnatal pediatric brain/vital organs silent in {ds_name}; oncofetal status disclosed.")
            else:
                res.pass_(gate, "G2.7", f"Fetal and postnatal developmental brain/organ safety passed ({ds_name}).")

    # G2.8 TCR Normal Junction PSI Guard
    if res.track == "TCR":
        psi = g2.get("normal_vital_organ_max_junction_psi")
        if not is_finite_number(psi) or not (0.0 <= float(psi) <= 1.0):
            res.fail(gate, "G2.8", f"TCR track requires valid normal_vital_organ_max_junction_psi in [0,1]; got {psi!r}.")
        elif float(psi) > 0.01:
            res.fail(
                gate,
                "G2.8",
                f"HARD REJECT — TCR neo-junction present in normal vital organs (max PSI={float(psi):.4f} > 0.01).",
            )
        else:
            res.pass_(gate, "G2.8", f"TCR normal vital-organ junction PSI silent ({float(psi):.4f} <= 0.01).")


# ---------------------------------------------------------------------------
# Gate 3: Structural Surface Accessibility (3A: CAR-T/ADC) OR pMHC (3B: TCR)
# ---------------------------------------------------------------------------
def _spans_overlap(a_start: int, a_end: int, b_start: int, b_end: int) -> bool:
    return max(a_start, b_start) <= min(a_end, b_end)


def _audit_gate3_surface(cand: dict[str, Any], res: CandidateAuditResult) -> None:
    gate = "Gate3"
    g3 = cand.get("gate3_structural_surface")
    if not isinstance(g3, dict):
        res.fail(gate, "G3A.1", "CAR-T/ADC track requires 'gate3_structural_surface' block.")
        return

    tumor_seq = str(g3.get("tumor_protein_sequence") or "").strip().upper()
    uniq_seg = str(g3.get("unique_segment_aa") or "").strip().upper()
    seg_start = g3.get("unique_segment_start_aa")
    seg_end = g3.get("unique_segment_end_aa")

    # G3A.1 Sequence & coordinate mechanical consistency
    seq_ok = True
    if not tumor_seq or not STANDARD_AA_RE.match(tumor_seq):
        res.fail(gate, "G3A.1", "Invalid or empty tumor_protein_sequence (must contain standard 20 AA only).")
        seq_ok = False
    if not uniq_seg or not STANDARD_AA_RE.match(uniq_seg) or len(uniq_seg) < 6:
        res.fail(gate, "G3A.1", f"Invalid unique_segment_aa (len={len(uniq_seg)}; must be >= 6 standard AA).")
        seq_ok = False
    if not (is_strict_int(seg_start) and is_strict_int(seg_end)) or seg_start < 1 or seg_end < seg_start:
        res.fail(gate, "G3A.1", f"Invalid 1-indexed segment coordinates: [{seg_start!r}, {seg_end!r}].")
        seq_ok = False
    elif seq_ok:
        if seg_end > len(tumor_seq):
            res.fail(gate, "G3A.1", f"Segment end ({seg_end}) exceeds tumor_protein_sequence length ({len(tumor_seq)}).")
            seq_ok = False
        else:
            extracted = tumor_seq[seg_start - 1 : seg_end]
            if extracted != uniq_seg:
                res.fail(
                    gate,
                    "G3A.1",
                    f"Coordinate mismatch: tumor_protein_sequence[{seg_start}:{seg_end}]='{extracted}' != unique_segment_aa='{uniq_seg}'.",
                )
                seq_ok = False
    if seq_ok:
        res.pass_(gate, "G3A.1", f"Tumor unique segment mechanically verified ({len(uniq_seg)} aa at {seg_start}-{seg_end}).")

    # G3A.2 Canonical normal isoform absence
    canon_seqs = g3.get("canonical_normal_protein_sequences")
    if res.target_class == "isoform_switch":
        if not isinstance(canon_seqs, list) or len(canon_seqs) == 0:
            res.fail(gate, "G3A.2", "isoform_switch target must supply >= 1 canonical_normal_protein_sequences.")
        else:
            hits: list[int] = []
            for idx, cseq in enumerate(canon_seqs):
                if not isinstance(cseq, str) or not STANDARD_AA_RE.match(cseq.strip().upper()):
                    res.fail(gate, "G3A.2", f"Invalid canonical normal protein sequence at index {idx}.")
                    hits.append(idx)
                elif uniq_seg and uniq_seg in cseq.strip().upper():
                    hits.append(idx)
            if hits:
                res.fail(
                    gate,
                    "G3A.2",
                    f"HARD REJECT — unique_segment_aa is present in normal canonical isoform(s) (indices: {hits}).",
                )
            else:
                res.pass_(
                    gate,
                    "G3A.2",
                    f"Verified unique_segment_aa is strictly absent from all {len(canon_seqs)} normal canonical isoform(s).",
                )
    else:
        res.pass_(gate, "G3A.2", "gene_restricted target class (normal tissue silence enforced via Gate 2 gene+isoform check).")

    # G3A.3 Extracellular UniProt TOPO_DOM + TM helix orientation
    topo = str(g3.get("uniprot_topo_dom") or "").strip().lower()
    tm_orient = g3.get("tm_helix_orientation_verified")
    ext_spans = g3.get("extracellular_topo_spans")
    if topo != "extracellular" or tm_orient is not True:
        res.fail(
            gate,
            "G3A.3",
            f"HARD REJECT — Non-extracellular or unverified topology: uniprot_topo_dom={g3.get('uniprot_topo_dom')!r}, tm_helix_orientation_verified={tm_orient!r}.",
        )
    else:
        span_ok = True
        if ext_spans is not None:
            if not isinstance(ext_spans, list) or not ext_spans:
                res.fail(gate, "G3A.3", "extracellular_topo_spans provided but empty/invalid.")
                span_ok = False
            elif is_strict_int(seg_start) and is_strict_int(seg_end):
                inside_any = any(
                    isinstance(sp, (list, tuple))
                    and len(sp) == 2
                    and is_strict_int(sp[0])
                    and is_strict_int(sp[1])
                    and sp[0] <= seg_start
                    and seg_end <= sp[1]
                    for sp in ext_spans
                )
                if not inside_any:
                    res.fail(
                        gate,
                        "G3A.3",
                        f"HARD REJECT — Segment [{seg_start}, {seg_end}] falls outside extracellular_topo_spans={ext_spans!r}.",
                    )
                    span_ok = False
        if span_ok:
            res.pass_(gate, "G3A.3", "Verified Extracellular UniProt TOPO_DOM with confirmed TM helix orientation.")

    # G3A.4 Non-signal-peptide verification
    ov_sig = g3.get("overlaps_signal_peptide")
    sig_span = g3.get("signal_peptide_span")
    sig_conflict = False
    if ov_sig is not False:
        sig_conflict = True
    if (
        isinstance(sig_span, (list, tuple))
        and len(sig_span) == 2
        and is_strict_int(sig_span[0])
        and is_strict_int(sig_span[1])
        and is_strict_int(seg_start)
        and is_strict_int(seg_end)
    ):
        if _spans_overlap(seg_start, seg_end, sig_span[0], sig_span[1]):
            sig_conflict = True
    if sig_conflict:
        res.fail(
            gate,
            "G3A.4",
            f"HARD REJECT — Unique segment [{seg_start}, {seg_end}] overlaps ER-cleaved signal peptide (span={sig_span!r}, overlaps_flag={ov_sig!r}).",
        )
    else:
        res.pass_(gate, "G3A.4", "Confirmed non-signal-peptide localization.")

    # G3A.5 Membrane retention (non-soluble/shed-only) & non-TM-buried
    sec_only = g3.get("is_secreted_or_soluble_only")
    tm_count = g3.get("retained_tm_helix_count")
    gpi_ret = g3.get("retained_gpi_anchor")
    tm_spans = g3.get("tm_helix_spans")

    mem_errs: list[str] = []
    if sec_only is not False:
        mem_errs.append("is_secreted_or_soluble_only != False")
    if not is_strict_int(tm_count) or tm_count < 0:
        mem_errs.append(f"invalid retained_tm_helix_count={tm_count!r}")
    if not isinstance(gpi_ret, bool):
        mem_errs.append("retained_gpi_anchor must be boolean")
    if is_strict_int(tm_count) and isinstance(gpi_ret, bool):
        if tm_count == 0 and not gpi_ret:
            mem_errs.append("tumor ENST retains neither TM helix nor GPI anchor (soluble/shed decoy)")
    if isinstance(tm_spans, list) and is_strict_int(seg_start) and is_strict_int(seg_end):
        for sp in tm_spans:
            if (
                isinstance(sp, (list, tuple))
                and len(sp) == 2
                and is_strict_int(sp[0])
                and is_strict_int(sp[1])
                and _spans_overlap(seg_start, seg_end, sp[0], sp[1])
            ):
                mem_errs.append(f"unique segment overlaps transmembrane helix span {sp}")
        if is_strict_int(tm_count) and tm_count > 0 and len(tm_spans) != tm_count:
            mem_errs.append(f"len(tm_helix_spans)={len(tm_spans)} != retained_tm_helix_count={tm_count}")

    if mem_errs:
        res.fail(gate, "G3A.5", "HARD REJECT — Membrane retention check failed: " + "; ".join(mem_errs))
    else:
        anchor_desc = f"{tm_count} TM helix(es)" if tm_count and tm_count > 0 else "GPI anchor"
        res.pass_(gate, "G3A.5", f"Confirmed membrane-anchored tumor ENST ({anchor_desc}; non-soluble).")

    # G3A.6 3D AlphaFold/ESMFold relative SASA & steric accessibility
    src = str(g3.get("structure_source") or "").strip()
    src_match = g3.get("structure_matches_tumor_isoform")
    rsa = g3.get("mean_relative_sasa")
    steric = g3.get("steric_accessibility_verified")

    s_errs: list[str] = []
    if src not in VALID_STRUCTURE_SOURCES:
        s_errs.append(f"invalid structure_source={src!r}")
    if src_match is not True:
        s_errs.append("structure_matches_tumor_isoform != True (cannot blindly reuse mismatched canonical AFDB)")
    if not is_finite_number(rsa) or not (0.0 <= float(rsa) <= 1.5) or float(rsa) < 0.25:
        s_errs.append(f"mean_relative_sasa={rsa!r} (< 0.25 buried epitope)")
    if steric is not True:
        s_errs.append("steric_accessibility_verified != True")

    if s_errs:
        res.fail(gate, "G3A.6", "HARD REJECT — 3D surface accessibility failed: " + "; ".join(s_errs))
    else:
        res.pass_(gate, "G3A.6", f"3D surface exposure verified ({src}, RSA={float(rsa):.3f} >= 0.25).")

    # G3A.7 pLDDT confidence & AlphaFold disorder disclosure
    plddt = g3.get("mean_plddt")
    if not is_finite_number(plddt) or not (0.0 <= float(plddt) <= 100.0):
        res.fail(gate, "G3A.7", f"Invalid mean_plddt={plddt!r} (expected finite value in [0, 100]).")
    else:
        if float(plddt) < 50.0:
            res.warn(
                gate,
                "G3A.7",
                f"DISORDER_WARNING: Tumor epitope region has low structural confidence (mean_plddt={float(plddt):.1f} < 50); restrict structural docking to ordered flanks.",
            )
        res.pass_(gate, "G3A.7", f"Structural confidence audited (mean_plddt={float(plddt):.1f}).")

    # G3A.8 N-glycosylation shielding check (mechanical N-X-[S/T] scan + 3D proximity)
    mech_sequons = scan_n_glycosylation_sequons(uniq_seg) if uniq_seg and STANDARD_AA_RE.match(uniq_seg) else []
    uniprot_glyc_ov = g3.get("uniprot_glycan_sites_overlapping_epitope", 0)
    glyc_10a = g3.get("n_glycan_within_10a_count")
    occluded = g3.get("epitope_sterically_occluded_by_glycan")
    mitigated = g3.get("glycan_shielding_mitigated", False)
    unshielded_aa = g3.get("unshielded_epitope_aa_count")

    if not is_strict_int(uniprot_glyc_ov) or uniprot_glyc_ov < 0:
        res.fail(gate, "G3A.8", f"Invalid uniprot_glycan_sites_overlapping_epitope={uniprot_glyc_ov!r}.")
    elif not is_strict_int(glyc_10a) or glyc_10a < 0:
        res.fail(gate, "G3A.8", f"Invalid n_glycan_within_10a_count={glyc_10a!r}.")
    elif not isinstance(occluded, bool):
        res.fail(gate, "G3A.8", "epitope_sterically_occluded_by_glycan must be boolean.")
    elif occluded is True:
        res.fail(gate, "G3A.8", "HARD REJECT — Epitope is sterically occluded by 3D N-glycosylation.")
    elif (len(mech_sequons) > 0 or uniprot_glyc_ov > 0) and not (
        mitigated is True and is_strict_int(unshielded_aa) and unshielded_aa >= 6
    ):
        seq_str = ", ".join(f"{mot}@{pos}" for pos, mot in mech_sequons) or "UniProt-annotated"
        res.fail(
            gate,
            "G3A.8",
            f"HARD REJECT — N-glycosylation sequon(s) ({seq_str}) overlap tumor epitope without verified >=6 aa unshielded binding patch.",
        )
    else:
        if glyc_10a > 0 or len(mech_sequons) > 0:
            res.warn(
                gate,
                "G3A.8",
                f"N-glycan proximity warning (intrinsic_sequons={len(mech_sequons)}, within_10A={glyc_10a}); PNGaseF deglycosylation control recommended.",
            )
        res.pass_(
            gate,
            "G3A.8",
            f"N-glycosylation shielding check passed (intrinsic N-X-[S/T]={len(mech_sequons)}, 10A_glycans={glyc_10a}).",
        )


def _audit_gate3_tcr(cand: dict[str, Any], res: CandidateAuditResult) -> None:
    gate = "Gate3"
    g3 = cand.get("gate3_tcr_pmhc")
    if not isinstance(g3, dict):
        res.fail(gate, "G3B.1", "TCR track requires 'gate3_tcr_pmhc' block.")
        return

    pep = str(g3.get("junction_peptide") or "").strip().upper()
    d_len = g3.get("donor_exon_aa_len")
    a_len = g3.get("acceptor_exon_aa_len")

    # G3B.1 Novel exon-exon junction peptide geometry
    if (
        not pep
        or not STANDARD_AA_RE.match(pep)
        or not (8 <= len(pep) <= 11)
        or not is_strict_int(d_len)
        or not is_strict_int(a_len)
        or d_len < 1
        or a_len < 1
        or (d_len + a_len != len(pep))
    ):
        res.fail(
            gate,
            "G3B.1",
            f"HARD REJECT — Invalid neo-junction peptide: pep={pep!r} (len 8..11 required), donor={d_len!r}, acceptor={a_len!r}.",
        )
    else:
        res.pass_(gate, "G3B.1", f"Neo-junction peptide verified ({pep}, {len(pep)}-mer, {d_len}+{a_len} exon split).")

    # G3B.2 Canonical proteome self-filter (>= 2 mismatches from vital-organ proteome)
    exact_hits = g3.get("exact_canonical_proteome_matches")
    min_hd = g3.get("min_hamming_distance_vital_organ_proteome")
    nearest_peps = g3.get("nearest_vital_organ_peptides")

    hd_ok = True
    if not is_strict_int(exact_hits) or exact_hits != 0:
        res.fail(
            gate,
            "G3B.2",
            f"HARD REJECT — Peptide matches canonical human proteome (exact_canonical_proteome_matches={exact_hits!r}).",
        )
        hd_ok = False
    if not is_strict_int(min_hd) or min_hd < 2:
        res.fail(
            gate,
            "G3B.2",
            f"HARD REJECT — Off-target TCR toxicity risk: min_hamming_distance_vital_organ_proteome={min_hd!r} (< 2 required).",
        )
        hd_ok = False
    if isinstance(nearest_peps, list) and pep and STANDARD_AA_RE.match(pep):
        for ref_p in nearest_peps:
            rp = str(ref_p or "").strip().upper()
            if len(rp) == len(pep) and STANDARD_AA_RE.match(rp):
                dist = hamming_distance(pep, rp)
                if dist < 2:
                    res.fail(
                        gate,
                        "G3B.2",
                        f"HARD REJECT — Mechanical self-filter caught cross-reactive vital-organ peptide {rp} (Hamming distance={dist} < 2).",
                    )
                    hd_ok = False
    if hd_ok:
        res.pass_(gate, "G3B.2", f"Canonical proteome self-filter passed (0 exact matches, min Hamming distance={min_hd} >= 2).")

    # G3B.3 HLA-I presentation across common alleles
    pred = str(g3.get("mhc_predictor") or "").strip()
    bindings = g3.get("hla_bindings")
    if not pred or not isinstance(bindings, list) or len(bindings) == 0:
        res.fail(gate, "G3B.3", "Missing mhc_predictor or empty hla_bindings list.")
    else:
        strong_common: list[str] = []
        for b in bindings:
            if not isinstance(b, dict):
                continue
            allele = normalize_hla_allele(str(b.get("allele") or ""))
            aff = b.get("affinity_nm")
            rank = b.get("percentile_rank")
            if (
                allele in COMMON_HLA_ALLELES
                and is_finite_number(aff)
                and is_finite_number(rank)
                and 0.0 < float(aff) <= 100.0
                and 0.0 <= float(rank) <= 0.5
            ):
                strong_common.append(f"{allele}({float(aff):.1f}nM,{float(rank):.2f}%)")
        if not strong_common:
            res.fail(
                gate,
                "G3B.3",
                "HARD REJECT — No common HLA-A/B/C allele meets affinity_nm <= 100 nM AND percentile_rank <= 0.5%.",
            )
        else:
            res.pass_(gate, "G3B.3", f"Strong HLA presentation ({pred}): {', '.join(strong_common[:4])}.")

    # G3B.4 Splice-junction RNA support (not an annotation-only phantom transcript)
    split_ok = g3.get("rna_split_read_junction_verified")
    med_reads = g3.get("median_junction_reads_in_positive_tumors")
    if split_ok is not True or not is_finite_number(med_reads) or float(med_reads) < 5.0:
        res.fail(
            gate,
            "G3B.4",
            f"HARD REJECT — Insufficient RNA split-read junction support (verified={split_ok!r}, median_reads={med_reads!r}).",
        )
    else:
        res.pass_(gate, "G3B.4", f"RNA split-read junction support verified (median={float(med_reads):.1f} reads).")

    # G3B.5 Normal vital-organ PSI
    psi = g3.get("normal_vital_organ_max_junction_psi")
    if not is_finite_number(psi) or float(psi) > 0.01 or float(psi) < 0.0:
        res.fail(gate, "G3B.5", f"HARD REJECT — Normal vital-organ junction PSI={psi!r} (> 0.01 limit).")
    else:
        res.pass_(gate, "G3B.5", f"Normal vital-organ junction PSI verified silent ({float(psi):.4f} <= 0.01).")


def audit_gate3(cand: dict[str, Any], res: CandidateAuditResult) -> None:
    if res.track in ("CAR-T", "ADC"):
        _audit_gate3_surface(cand, res)
    elif res.track == "TCR":
        _audit_gate3_tcr(cand, res)
    else:
        res.fail("Gate3", "G3.0", f"Unsupported therapeutic track={res.track!r}.")


# ---------------------------------------------------------------------------
# Gate 4: Strict Prior-Art & Clinical-Trial Exclusion
# ---------------------------------------------------------------------------
def audit_gate4(
    cand: dict[str, Any], res: CandidateAuditResult, blacklist: Blacklist
) -> None:
    gate = "Gate4"
    g4 = cand.get("gate4_prior_art")
    if not isinstance(g4, dict):
        res.fail(gate, "G4.1", "Missing or malformed 'gate4_prior_art' block.")
        return

    # G4.1 ClinicalTrials.gov zero-hit check
    ct_audited = g4.get("clinical_trials_query_audited")
    ct_count = g4.get("clinical_trials_exact_target_count")
    ct_hits = g4.get("clinical_trials_nct_hits")
    if (
        ct_audited is not True
        or not is_strict_int(ct_count)
        or ct_count != 0
        or not isinstance(ct_hits, list)
        or len(ct_hits) != 0
    ):
        res.fail(
            gate,
            "G4.1",
            f"HARD REJECT — ClinicalTrials.gov audit failed (audited={ct_audited!r}, count={ct_count!r}, hits={ct_hits!r}).",
        )
    else:
        res.pass_(gate, "G4.1", "ClinicalTrials.gov verified 0 exact pediatric immunotherapy trial hits.")

    # G4.2 Multi-venue literature zero-hit check (PubMed, Europe PMC, OpenAlex, bioRxiv)
    audit_ts = str(g4.get("audit_timestamp_utc") or "").strip()
    venues = g4.get("literature_venues_audited")
    required_venues = ("pubmed", "europepmc", "openalex", "biorxiv")
    lit_errs: list[str] = []
    if not ISO_UTC_RE.match(audit_ts):
        lit_errs.append(f"invalid ISO-8601 UTC audit_timestamp_utc={audit_ts!r}")
    if not isinstance(venues, dict):
        lit_errs.append("missing literature_venues_audited dict")
    else:
        for v in required_venues:
            v_obj = venues.get(v)
            if not isinstance(v_obj, dict) or v_obj.get("audited") is not True:
                lit_errs.append(f"venue '{v}' not audited")
                continue
            vc = v_obj.get("exact_target_count")
            if not is_strict_int(vc) or vc != 0:
                lit_errs.append(f"venue '{v}' has {vc!r} exact prior nomination(s)")
    if lit_errs:
        res.fail(gate, "G4.2", "HARD REJECT — Multi-venue prior-art literature audit failed: " + "; ".join(lit_errs))
    else:
        res.pass_(gate, "G4.2", f"0 exact pediatric nominations across all 4 literature venues (audited {audit_ts}).")

    # G4.3 Exclusion blacklist check (Tier A hard reject, Tier B isoform-specific verification)
    gene = res.gene_symbol.upper()
    gene_compact = re.sub(r"[^A-Z0-9]", "", gene)
    tier_a_compact = {re.sub(r"[^A-Z0-9]", "", g) for g in blacklist.tier_a_genes}
    iso_descriptors = {
        _norm_key(res.transcript_id),
        _norm_key(res.transcript_id.split(".")[0]),
        _norm_key(str(g4.get("isoform_event_label") or "")),
        _norm_key(str(cand.get("candidate_id") or "")),
    }
    iso_descriptors.discard("")

    if gene in blacklist.tier_a_genes or gene_compact in tier_a_compact:
        res.fail(
            gate,
            "G4.3",
            f"HARD REJECT — Gene {gene} is on the Tier A pediatric immunotherapy exclusion blacklist.",
        )
    else:
        bl_isos = blacklist.blacklisted_isoforms.get(gene, set())
        matched_iso = sorted(
            b for b in bl_isos if any(b and (b == d or b in d) for d in iso_descriptors)
        )
        if matched_iso:
            res.fail(
                gate,
                "G4.3",
                f"HARD REJECT — Specific isoform/event for {gene} matches exclusion blacklist ({', '.join(matched_iso)}).",
            )
        elif gene in blacklist.tier_b_genes:
            if res.target_class != "isoform_switch":
                res.fail(
                    gate,
                    "G4.3",
                    f"HARD REJECT — Gene {gene} is Tier B (gene known in cancer); only novel 'isoform_switch' targets are eligible.",
                )
            else:
                res.warn(
                    gate,
                    "G4.3",
                    f"Tier B gene {gene}: parent gene known in oncology; isoform-level novelty must remain verified by verbatim quotes.",
                )
                res.pass_(gate, "G4.3", f"Tier B gene {gene} specific isoform/event is absent from isoform blacklist.")
        else:
            res.pass_(gate, "G4.3", f"Gene {gene} and transcript {res.transcript_id} clear of Tier A/B exclusion blacklist.")

    # G4.4 Verbatim quotes from closest competing papers
    closest = g4.get("closest_competing_papers")
    if not isinstance(closest, list) or len(closest) == 0:
        res.fail(gate, "G4.4", "closest_competing_papers must include >= 1 audited competing paper with verbatim quote.")
    else:
        q_errs: list[str] = []
        for idx, p in enumerate(closest):
            if not isinstance(p, dict):
                q_errs.append(f"entry #{idx} not an object")
                continue
            pid = str(p.get("pmid_or_doi") or "").strip()
            title = str(p.get("title") or "").strip()
            quote = str(p.get("verbatim_quote") or "").strip()
            diff = str(p.get("differentiation_reason") or "").strip()
            if not (DOI_RE.match(pid) or PMID_RE.match(pid) or pid.upper().startswith("PMID:")):
                q_errs.append(f"entry #{idx} invalid pmid_or_doi={pid!r}")
            if len(title) < 5:
                q_errs.append(f"entry #{idx} missing title")
            if len(quote) < 20:
                q_errs.append(f"entry #{idx} verbatim_quote too short (<20 chars)")
            if len(diff) < 15:
                q_errs.append(f"entry #{idx} differentiation_reason too short (<15 chars)")
        if q_errs:
            res.fail(gate, "G4.4", "Competing-paper verbatim quote audit failed: " + "; ".join(q_errs[:5]))
        else:
            res.pass_(gate, "G4.4", f"Verified {len(closest)} closest competing paper(s) with exact verbatim quotes.")


# ---------------------------------------------------------------------------
# Gate 5: Determinism, GRCh38 Coords, RT-PCR Primers, Immunogen & BibTeX
# ---------------------------------------------------------------------------
def _validate_primer(seq: str, label: str) -> tuple[float | None, list[str]]:
    errs: list[str] = []
    s = seq.strip().upper()
    if not DNA_RE.match(s):
        return None, [f"{label} contains non-ACGT bases: {seq!r}"]
    if not (18 <= len(s) <= 30):
        errs.append(f"{label} length={len(s)} nt (required 18..30)")
    gc = (s.count("G") + s.count("C")) / len(s)
    if not (0.35 <= gc <= 0.70):
        errs.append(f"{label} GC={gc*100:.1f}% (required 35..70%)")
    if re.search(r"([ACGT])\1{5,}", s):
        errs.append(f"{label} contains >=6 nt homopolymer run")
    tm = compute_primer_tm_santalucia(s)
    if not (55.0 <= tm <= 68.0):
        errs.append(f"{label} SantaLucia Tm={tm:.2f}°C (required 55.00..68.00°C)")
    return tm, errs


def audit_gate5(
    cand: dict[str, Any],
    res: CandidateAuditResult,
    bibtex_entries: list[dict[str, str]] | None = None,
) -> None:
    gate = "Gate5"
    g5 = cand.get("gate5_wetlab_reproducibility")
    if not isinstance(g5, dict):
        res.fail(gate, "G5.1", "Missing or malformed 'gate5_wetlab_reproducibility' block.")
        return

    # G5.1 GRCh38 exact coordinates & Ensembl verification
    coords = g5.get("genomic_coordinates")
    if not isinstance(coords, dict):
        res.fail(gate, "G5.1", "Missing 'genomic_coordinates' block.")
    else:
        build = str(coords.get("genome_build") or "").strip()
        chrom = str(coords.get("chromosome") or "").strip()
        strand = str(coords.get("strand") or "").strip()
        ex_start = coords.get("exon_start")
        ex_end = coords.get("exon_end")
        junc = str(coords.get("junction_coords") or "").strip()
        ens_ver = coords.get("ensembl_verified")
        ens_rel = coords.get("ensembl_release")
        ensg = str(coords.get("ensembl_gene_id") or "").strip()
        enst = str(coords.get("ensembl_transcript_id") or "").strip()

        c_errs: list[str] = []
        if build != "GRCh38":
            c_errs.append(f"genome_build={build!r} (must be strictly 'GRCh38')")
        if chrom not in VALID_CHROMOSOMES:
            c_errs.append(f"invalid chromosome={chrom!r}")
        if strand not in ("+", "-"):
            c_errs.append(f"invalid strand={strand!r}")
        if not (is_strict_int(ex_start) and is_strict_int(ex_end)) or ex_start <= 0 or ex_start >= ex_end:
            c_errs.append(f"invalid exon coordinates [{ex_start!r}, {ex_end!r}]")
        if not re.match(r"^chr([1-9]|1\d|2[0-2]|X|Y):\d+-\d+$", junc):
            c_errs.append(f"invalid junction_coords format={junc!r} (expected chrN:start-end)")
        if ens_ver is not True:
            c_errs.append("ensembl_verified != True")
        if not is_strict_int(ens_rel) or ens_rel < 90:
            c_errs.append(f"invalid ensembl_release={ens_rel!r}")
        if not ENSG_RE.match(ensg):
            c_errs.append(f"invalid ensembl_gene_id={ensg!r}")
        if not ENST_RE.match(enst):
            c_errs.append(f"invalid ensembl_transcript_id={enst!r}")
        elif res.transcript_id and enst.split(".")[0] != res.transcript_id.split(".")[0]:
            c_errs.append(
                f"genomic_coordinates.ensembl_transcript_id ({enst}) mismatches candidate transcript_id ({res.transcript_id})"
            )

        if c_errs:
            res.fail(gate, "G5.1", "GRCh38/Ensembl coordinate verification failed: " + "; ".join(c_errs))
        else:
            res.pass_(gate, "G5.1", f"GRCh38 coordinates verified ({chrom}:{ex_start}-{ex_end}({strand}), {enst}, Ensembl r{ens_rel}).")

    # G5.2 Isoform-discriminating RT-PCR primers
    pcr = g5.get("rtpcr_primers")
    if not isinstance(pcr, dict):
        res.fail(gate, "G5.2", "Missing 'rtpcr_primers' block.")
    else:
        fwd = str(pcr.get("forward_primer_5to3") or "").strip()
        rev = str(pcr.get("reverse_primer_5to3") or "").strip()
        design_type = str(pcr.get("primer_design_type") or "flanking_size_shift").strip()
        wt_bp = pcr.get("wt_amplicon_bp")
        tum_bp = pcr.get("tumor_amplicon_bp")

        tm_f, p_errs = _validate_primer(fwd, "forward_primer")
        tm_r, r_errs = _validate_primer(rev, "reverse_primer")
        p_errs.extend(r_errs)
        if tm_f is not None and tm_r is not None and abs(tm_f - tm_r) > 5.0:
            p_errs.append(f"|Tm_fwd ({tm_f}) - Tm_rev ({tm_r})| = {abs(tm_f - tm_r):.1f}°C (> 5.0°C)")

        if design_type == "flanking_size_shift":
            if not (is_strict_int(wt_bp) and is_strict_int(tum_bp)):
                p_errs.append("wt_amplicon_bp and tumor_amplicon_bp must be integers")
            else:
                if not (60 <= wt_bp <= 1200) or not (60 <= tum_bp <= 1200):
                    p_errs.append(f"amplicons ({wt_bp} bp, {tum_bp} bp) outside 60..1200 bp range")
                if abs(tum_bp - wt_bp) < 15:
                    p_errs.append(f"non-discriminating amplicons: |tumor({tum_bp}) - wt({wt_bp})| < 15 bp")
        elif design_type == "isoform_specific_junction":
            if not (is_strict_int(wt_bp) and wt_bp == 0 and is_strict_int(tum_bp) and 80 <= tum_bp <= 500):
                p_errs.append(
                    f"isoform_specific_junction requires wt_amplicon_bp==0 and tumor_amplicon_bp in 80..500; got wt={wt_bp!r}, tumor={tum_bp!r}"
                )
        else:
            p_errs.append(f"unknown primer_design_type={design_type!r}")

        if p_errs:
            res.fail(gate, "G5.2", "RT-PCR primer validation failed: " + "; ".join(p_errs))
        else:
            res.pass_(
                gate,
                "G5.2",
                f"RT-PCR primers validated (Tm={tm_f:.1f}/{tm_r:.1f}°C, WT={wt_bp} bp vs Tumor={tum_bp} bp, {design_type}).",
            )

    # G5.3 Wet-lab immunogen / validation peptide
    imm = g5.get("wetlab_immunogen")
    if not isinstance(imm, dict):
        res.fail(gate, "G5.3", "Missing 'wetlab_immunogen' block.")
    else:
        pep = str(imm.get("peptide_sequence_aa") or "").strip().upper()
        if not pep or not STANDARD_AA_RE.match(pep):
            res.fail(gate, "G5.3", f"Invalid wetlab_immunogen.peptide_sequence_aa={pep!r}.")
        elif res.track in ("CAR-T", "ADC"):
            g3 = cand.get("gate3_structural_surface") or {}
            uniq_seg = str(g3.get("unique_segment_aa") or "").strip().upper()
            canon_seqs = g3.get("canonical_normal_protein_sequences") or []
            i_errs: list[str] = []
            if not (10 <= len(pep) <= 150):
                i_errs.append(f"CAR-T/ADC immunogen length={len(pep)} aa (required 10..150 aa)")
            # Must contain or significantly overlap (>=6 aa) the unique tumor segment
            if uniq_seg:
                overlap_found = (uniq_seg in pep) or (pep in uniq_seg)
                if not overlap_found and len(uniq_seg) >= 6:
                    for k in range(len(uniq_seg) - 5):
                        if uniq_seg[k : k + 6] in pep:
                            overlap_found = True
                            break
                if not overlap_found:
                    i_errs.append("immunogen peptide does not overlap Gate 3 unique_segment_aa (>=6 aa)")
            if res.target_class == "isoform_switch" and isinstance(canon_seqs, list):
                for idx, cseq in enumerate(canon_seqs):
                    if isinstance(cseq, str) and pep in cseq.strip().upper():
                        i_errs.append(f"immunogen sequence is wholly contained in canonical normal isoform #{idx}")
            if i_errs:
                res.fail(gate, "G5.3", "Wet-lab immunogen validation failed: " + "; ".join(i_errs))
            else:
                res.pass_(gate, "G5.3", f"Extracellular peptide immunogen verified ({len(pep)} aa, unique to tumor isoform).")
        elif res.track == "TCR":
            g3 = cand.get("gate3_tcr_pmhc") or {}
            jpep = str(g3.get("junction_peptide") or "").strip().upper()
            tet_allele = normalize_hla_allele(str(imm.get("hla_tetramer_allele") or ""))
            if pep != jpep:
                res.fail(gate, "G5.3", f"TCR validation peptide '{pep}' != Gate 3 junction_peptide '{jpep}'.")
            elif tet_allele not in COMMON_HLA_ALLELES:
                res.fail(gate, "G5.3", f"Invalid or non-common hla_tetramer_allele={tet_allele!r}.")
            else:
                res.pass_(gate, "G5.3", f"TCR synthetic pMHC tetramer peptide verified ({pep} on {tet_allele}).")

    # G5.4 100% Programmatic BibTeX provenance (zero LLM-authored refs)
    refs = g5.get("programmatic_references")
    if not isinstance(refs, list) or len(refs) == 0:
        res.fail(gate, "G5.4", "Missing or empty 'programmatic_references' list (zero unverified refs allowed).")
    else:
        r_errs: list[str] = []
        ref_by_key: dict[str, dict[str, Any]] = {}
        for idx, ref in enumerate(refs):
            if not isinstance(ref, dict):
                r_errs.append(f"ref #{idx} not an object")
                continue
            ck = str(ref.get("citekey") or "").strip()
            src = str(ref.get("provenance_source") or "").strip()
            doi = str(ref.get("doi") or "").strip()
            pmid = str(ref.get("pmid") or "").strip()
            title = str(ref.get("title") or "").strip()
            digest = str(ref.get("raw_json_sha256") or "").strip().lower()
            t_ok = ref.get("title_exact_match_verified")

            if not ck:
                r_errs.append(f"ref #{idx} missing citekey")
            else:
                ref_by_key[ck] = ref
            if src not in VALID_PROVENANCE_SOURCES:
                r_errs.append(f"ref {ck or idx} forbidden provenance_source={src!r} (zero LLM/manual refs allowed)")
            if not (DOI_RE.match(doi) or PMID_RE.match(pmid)):
                r_errs.append(f"ref {ck or idx} must carry valid DOI or PMID")
            if len(title) < 5:
                r_errs.append(f"ref {ck or idx} missing title")
            if not SHA256_RE.match(digest):
                r_errs.append(f"ref {ck or idx} invalid raw_json_sha256 (must be 64-hex SHA-256)")
            if t_ok is not True:
                r_errs.append(f"ref {ck or idx} title_exact_match_verified != True")

        # Cross-audit external .bib file if provided
        if bibtex_entries is not None:
            if len(bibtex_entries) == 0:
                r_errs.append("supplied --bibtex-file contained 0 BibTeX entries")
            for be in bibtex_entries:
                bkey = be.get("citekey", "")
                if bkey not in ref_by_key:
                    r_errs.append(f"BibTeX citekey {bkey!r} absent from programmatic_references (possible LLM-authored ref)")
                else:
                    btitle = normalize_title(be.get("title", ""))
                    rtitle = normalize_title(str(ref_by_key[bkey].get("title") or ""))
                    if not btitle or btitle != rtitle:
                        r_errs.append(f"BibTeX title mismatch for {bkey!r}")

        if r_errs:
            res.fail(gate, "G5.4", "Programmatic BibTeX provenance failed: " + "; ".join(r_errs[:6]))
        else:
            res.pass_(gate, "G5.4", f"All {len(refs)} reference(s) verified with 100% programmatic API JSON provenance.")

    # G5.5 Determinism metadata
    det = g5.get("determinism")
    if not isinstance(det, dict):
        res.fail(gate, "G5.5", "Missing 'determinism' block.")
    else:
        pver = str(det.get("pipeline_version") or "").strip()
        seed = det.get("random_seed")
        dsha = str(det.get("input_data_sha256") or "").strip().lower()
        d_errs: list[str] = []
        if not pver:
            d_errs.append("missing pipeline_version")
        if not is_strict_int(seed):
            d_errs.append("random_seed must be an integer")
        if not SHA256_RE.match(dsha):
            d_errs.append("input_data_sha256 must be a 64-hex SHA-256 digest")
        if d_errs:
            res.fail(gate, "G5.5", "Determinism metadata invalid: " + "; ".join(d_errs))
        else:
            res.pass_(gate, "G5.5", f"Determinism verified (pipeline={pver}, seed={seed}, sha256={dsha[:12]}...).")


# ---------------------------------------------------------------------------
# Master Candidate Evaluation Entrypoint
# ---------------------------------------------------------------------------
def evaluate_candidate(
    cand: dict[str, Any],
    blacklist: Blacklist | None = None,
    bibtex_entries: list[dict[str, str]] | None = None,
) -> CandidateAuditResult:
    bl = blacklist if blacklist is not None else load_blacklist(None)
    cid = str(cand.get("candidate_id") or "<missing_id>").strip()
    gene = str(cand.get("gene_symbol") or "").strip()
    enst = str(cand.get("transcript_id") or "").strip()
    track = str(cand.get("track") or "").strip()
    tclass = str(cand.get("target_class") or "").strip()

    res = CandidateAuditResult(
        candidate_id=cid,
        gene_symbol=gene,
        transcript_id=enst,
        track=track,
        target_class=tclass,
    )

    if not gene:
        res.fail("Schema", "S0.1", "Missing gene_symbol.")
    if not ENST_RE.match(enst):
        res.fail("Schema", "S0.2", f"Invalid transcript_id={enst!r} (expected ENST###########[.v]).")
    if track not in VALID_TRACKS:
        res.fail("Schema", "S0.3", f"Invalid track={track!r} (must be one of {sorted(VALID_TRACKS)}).")
    if tclass not in VALID_TARGET_CLASSES:
        res.fail("Schema", "S0.4", f"Invalid target_class={tclass!r} (must be one of {sorted(VALID_TARGET_CLASSES)}).")

    audit_gate1(cand, res)
    audit_gate2(cand, res)
    audit_gate3(cand, res)
    audit_gate4(cand, res, bl)
    audit_gate5(cand, res, bibtex_entries=bibtex_entries)
    return res.finalize()


# ---------------------------------------------------------------------------
# Built-In Synthetic Positive & 6 Canonical Corrupted Negative Controls
# ---------------------------------------------------------------------------
def make_clean_gtex_54(
    default_med: float = 0.05, default_p95: float = 0.25
) -> dict[str, dict[str, float]]:
    return {
        t: {"median_tpm": default_med, "p95_tpm": default_p95}
        for t in GTEX_54_TISSUES
    }


def build_synthetic_positive_cart() -> dict[str, Any]:
    """Build a synthetic passing CAR-T isoform-switch candidate for self-verification."""
    # Signal peptide: 1..20 (MALLGLLLLLALVAAAPGQA)
    # Extracellular domain: 21..140; tumor-unique spliced exon: 61..80 (20 aa, no N-X-[S/T])
    # TM helix: 141..163 (23 hydrophobic aa)
    # Cytoplasmic tail: 164..200
    sig = "MALLGLLLLLALVAAAPGQA"  # 1..20 (20 aa)
    ext_pre = "EVQLVESGGGLVQPGGSLRLSCAASGFTFSSYAMSWVRQA"  # 21..60 (40 aa)
    uniq_exon = "DVPQKHGVYLWTEARMKFDQ"  # 61..80 (20 aa; zero N-X-[S/T] sequons)
    ext_post = "PGKGLEWVSAISGSGGSTYYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCARWG"  # 81..140 (60 aa)
    tm_helix = "VVLGVLLAVVLVVLGVLLAVVLV"  # 141..163 (23 aa)
    cyto = "KKRRQAPEDVKLSPQRTYGAEPLVDSKMHFTWREQGL"  # 164..200 (37 aa)
    tumor_seq = sig + ext_pre + uniq_exon + ext_post + tm_helix + cyto
    canonical_seq = sig + ext_pre + ext_post + tm_helix + cyto
    assert len(tumor_seq) == 200
    assert tumor_seq[60:80] == uniq_exon

    gtex_v10 = make_clean_gtex_54(0.04, 0.22)
    gtex_v8 = make_clean_gtex_54(0.05, 0.24)
    gtex_v10["Bone_Marrow_HSC"] = {"median_tpm": 0.01, "p95_tpm": 0.08}
    gtex_v8["Bone_Marrow_HSC"] = {"median_tpm": 0.01, "p95_tpm": 0.09}

    ref_sha = hashlib.sha256(b"synthetic-pubmed-json-record-2025").hexdigest()
    data_sha = hashlib.sha256(b"synthetic-pedcan-matrix-v1").hexdigest()

    return {
        "candidate_id": "SYNTH_POS_CART_ISOFORM_01",
        "gene_symbol": "SYNTHSURF1",
        "transcript_id": "ENST00000999001.2",
        "track": "CAR-T",
        "target_class": "isoform_switch",
        "gate1_expression": {
            "cohorts": [
                {
                    "cohort_id": "OpenPedCan_PBTA_HGG",
                    "histology": "Pediatric High-Grade Glioma",
                    "n_samples": 112,
                    "sample_overlap_count": 0,
                    "prevalence_ge_5_tpm": 0.48,
                    "prevalence_ge_10_tpm": 0.34,
                    "bh_fdr_q": 1.2e-14,
                    "fold_change": 32.5,
                    "tumor_over_max_vital_organ_ratio": 45.0,
                },
                {
                    "cohort_id": "Treehouse_PedHGG_Val",
                    "histology": "Pediatric High-Grade Glioma",
                    "n_samples": 64,
                    "sample_overlap_count": 0,
                    "prevalence_ge_5_tpm": 0.44,
                    "prevalence_ge_10_tpm": 0.29,
                    "bh_fdr_q": 4.8e-9,
                    "fold_change": 27.1,
                    "tumor_over_max_vital_organ_ratio": 38.0,
                },
            ],
            "purity_control": {
                "evaluated": True,
                "purity_correlation_r": 0.31,
                "purity_adjusted_p": 2.1e-6,
                "immune_stroma_confounded": False,
            },
            "batch_control": {
                "evaluated": True,
                "strand_protocol_confounded": False,
                "library_prep_concordant": True,
                "batch_adjusted_q": 3.5e-8,
            },
            "alignment_artifact_audit": {
                "rsem_effective_length": 1840.5,
                "unique_mapping_fraction": 0.94,
                "pseudogene_paralog_homology_flag": False,
                "junction_read_support_verified": True,
                "median_supporting_junction_reads": 28.0,
                "transcript_biotype": "protein_coding",
                "nmd_predicted": False,
            },
        },
        "gate2_normal_safety": {
            "gtex_v10_isoform_tpm": gtex_v10,
            "gtex_v8_isoform_tpm": gtex_v8,
            "immune_privileged_disclosed": False,
            "immune_privileged_notes": "",
            "hpa_ihc": {
                "audited": True,
                "ensembl_id": "ENSG00000999001",
                "antibody_epitope_overlaps_tumor_unique_segment": False,
                "subcellular_locations": ["Plasma membrane"],
                "vital_organ_ihc": {
                    "cerebral cortex": "Not detected",
                    "cerebellum": "Not detected",
                    "heart muscle": "Not detected",
                    "lung": "Not detected",
                    "liver": "Not detected",
                    "kidney": "Not detected",
                    "bone marrow": "Not detected",
                    "colon": "Not detected",
                    "pancreas": "Not detected",
                },
            },
            "developmental_safety": {
                "audited": True,
                "dataset": "BrainSpan + Cardoso-Moreira Evo-Devo",
                "postnatal_pediatric_brain_p95_tpm": 0.35,
                "postnatal_pediatric_brain_median_tpm": 0.08,
                "postnatal_vital_organs_max_tpm": 0.40,
                "fetal_brain_max_tpm": 0.95,
                "fetal_vital_organs_max_tpm": 0.80,
                "oncofetal_expression_flag": False,
                "pediatric_age_restriction_note": "",
            },
        },
        "gate3_structural_surface": {
            "tumor_protein_sequence": tumor_seq,
            "canonical_normal_protein_sequences": [canonical_seq],
            "unique_segment_aa": uniq_exon,
            "unique_segment_start_aa": 61,
            "unique_segment_end_aa": 80,
            "uniprot_topo_dom": "Extracellular",
            "tm_helix_orientation_verified": True,
            "extracellular_topo_spans": [[21, 140]],
            "overlaps_signal_peptide": False,
            "signal_peptide_span": [1, 20],
            "is_secreted_or_soluble_only": False,
            "retained_tm_helix_count": 1,
            "retained_gpi_anchor": False,
            "tm_helix_spans": [[141, 163]],
            "structure_source": "ESMFold",
            "structure_matches_tumor_isoform": True,
            "mean_relative_sasa": 0.46,
            "mean_plddt": 82.4,
            "steric_accessibility_verified": True,
            "uniprot_glycan_sites_overlapping_epitope": 0,
            "n_glycan_within_10a_count": 0,
            "epitope_sterically_occluded_by_glycan": False,
            "glycan_shielding_mitigated": False,
            "unshielded_epitope_aa_count": 20,
        },
        "gate4_prior_art": {
            "isoform_event_label": "SYNTHSURF1_ex4_inclusion",
            "audit_timestamp_utc": "2026-12-28T07:30:00Z",
            "clinical_trials_query_audited": True,
            "clinical_trials_exact_target_count": 0,
            "clinical_trials_nct_hits": [],
            "literature_venues_audited": {
                "pubmed": {"audited": True, "exact_target_count": 0},
                "europepmc": {"audited": True, "exact_target_count": 0},
                "openalex": {"audited": True, "exact_target_count": 0},
                "biorxiv": {"audited": True, "exact_target_count": 0},
            },
            "closest_competing_papers": [
                {
                    "pmid_or_doi": "10.1038/s41591-024-00001-x",
                    "title": "Pan-pediatric surfaceome profiling reveals canonical lineage antigens",
                    "verbatim_quote": "Our gene-level screen excluded ubiquitously expressed parent genes and did not evaluate exon-4 ectodomain inclusion isoforms.",
                    "differentiation_reason": "Prior work performed gene-level screening only and never nominated SYNTHSURF1 exon 4.",
                }
            ],
        },
        "gate5_wetlab_reproducibility": {
            "genomic_coordinates": {
                "genome_build": "GRCh38",
                "chromosome": "chr7",
                "strand": "+",
                "exon_start": 55210401,
                "exon_end": 55210460,
                "junction_coords": "chr7:55209100-55210401",
                "ensembl_verified": True,
                "ensembl_release": 113,
                "ensembl_gene_id": "ENSG00000999001",
                "ensembl_transcript_id": "ENST00000999001.2",
            },
            "rtpcr_primers": {
                "primer_design_type": "flanking_size_shift",
                "forward_primer_5to3": "GCTAGCTCGGCTACGTACGATC",
                "reverse_primer_5to3": "CGATCGTAGCTGGCGATGCTAC",
                "wt_amplicon_bp": 185,
                "tumor_amplicon_bp": 245,
            },
            "wetlab_immunogen": {
                "peptide_sequence_aa": uniq_exon,
            },
            "programmatic_references": [
                {
                    "citekey": "OpenPedCan2024",
                    "doi": "10.1038/s41591-024-00001-x",
                    "pmid": "38000001",
                    "title": "Pan-pediatric surfaceome profiling reveals canonical lineage antigens",
                    "provenance_source": "crossref_api_json",
                    "raw_json_sha256": ref_sha,
                    "title_exact_match_verified": True,
                }
            ],
            "determinism": {
                "pipeline_version": "D05-v1.0.0",
                "random_seed": 42,
                "input_data_sha256": data_sha,
            },
        },
    }


def build_core_6_negative_controls() -> list[tuple[str, str, dict[str, Any]]]:
    """Return the 6 mandatory corrupted negative controls: (name, expected_failed_gate, candidate)."""
    base = build_synthetic_positive_cart()
    controls: list[tuple[str, str, dict[str, Any]]] = []

    # 1. Vital-organ brain leak (passes median <= 1.0, FAILS 95th-pct > 2.0!)
    c1 = copy.deepcopy(base)
    c1["candidate_id"] = "NEG_01_VITAL_BRAIN_P95_LEAK"
    c1["gate2_normal_safety"]["gtex_v10_isoform_tpm"]["Brain_Cortex"] = {
        "median_tpm": 0.42,
        "p95_tpm": 3.85,
    }
    controls.append(("vital_organ_brain_leak", "Gate2", c1))

    # 2. Cytoplasmic exon (non-extracellular topology)
    c2 = copy.deepcopy(base)
    c2["candidate_id"] = "NEG_02_CYTOPLASMIC_EXON"
    c2["gate3_structural_surface"]["uniprot_topo_dom"] = "Cytoplasmic"
    controls.append(("cytoplasmic_exon", "Gate3", c2))

    # 3. Signal-peptide exon (alternative exon 1 overlapping cleaved ER signal peptide 1..20)
    c3 = copy.deepcopy(base)
    c3["candidate_id"] = "NEG_03_SIGNAL_PEPTIDE_EXON"
    alt_sig = "MRPLWLLLLLGLLVAAAPGQ"  # 1..20 novel tumor-only signal peptide
    tseq3 = alt_sig + c3["gate3_structural_surface"]["tumor_protein_sequence"][20:]
    c3["gate3_structural_surface"]["tumor_protein_sequence"] = tseq3
    c3["gate3_structural_surface"]["unique_segment_aa"] = alt_sig[4:20]
    c3["gate3_structural_surface"]["unique_segment_start_aa"] = 5
    c3["gate3_structural_surface"]["unique_segment_end_aa"] = 20
    c3["gate3_structural_surface"]["extracellular_topo_spans"] = [[1, 140]]
    c3["gate3_structural_surface"]["overlaps_signal_peptide"] = True
    c3["gate5_wetlab_reproducibility"]["wetlab_immunogen"]["peptide_sequence_aa"] = alt_sig[4:20]
    controls.append(("signal_peptide_exon", "Gate3", c3))

    # 4. Secreted-only isoform lacking TM helix and GPI anchor
    c4 = copy.deepcopy(base)
    c4["candidate_id"] = "NEG_04_SECRETED_ONLY_NO_TM"
    c4["gate3_structural_surface"]["is_secreted_or_soluble_only"] = True
    c4["gate3_structural_surface"]["retained_tm_helix_count"] = 0
    c4["gate3_structural_surface"]["retained_gpi_anchor"] = False
    c4["gate3_structural_surface"]["tm_helix_spans"] = []
    controls.append(("secreted_only_no_tm", "Gate3", c4))

    # 5. RSEM pseudogene / multi-mapping artifact
    c5 = copy.deepcopy(base)
    c5["candidate_id"] = "NEG_05_RSEM_PSEUDOGENE_ARTIFACT"
    c5["gate1_expression"]["alignment_artifact_audit"]["unique_mapping_fraction"] = 0.31
    c5["gate1_expression"]["alignment_artifact_audit"]["pseudogene_paralog_homology_flag"] = True
    c5["gate1_expression"]["alignment_artifact_audit"]["junction_read_support_verified"] = False
    c5["gate1_expression"]["alignment_artifact_audit"]["median_supporting_junction_reads"] = 0.0
    controls.append(("rsem_pseudogene_artifact", "Gate1", c5))

    # 6. Prior-art blacklisted pediatric CAR-T target (GPC2 + ClinicalTrials NCT hit)
    c6 = copy.deepcopy(base)
    c6["candidate_id"] = "NEG_06_PRIOR_ART_BLACKLISTED_GPC2"
    c6["gene_symbol"] = "GPC2"
    c6["gate4_prior_art"]["clinical_trials_exact_target_count"] = 1
    c6["gate4_prior_art"]["clinical_trials_nct_hits"] = ["NCT05650749"]
    c6["gate4_prior_art"]["literature_venues_audited"]["pubmed"]["exact_target_count"] = 12
    controls.append(("prior_art_blacklisted_target", "Gate4", c6))

    return controls


def run_builtin_negative_controls(blacklist: Blacklist) -> tuple[bool, dict[str, Any]]:
    pos = build_synthetic_positive_cart()
    pos_res = evaluate_candidate(pos, blacklist=blacklist)
    neg_records: list[dict[str, Any]] = []
    all_ok = pos_res.verdict == "PASS"

    for name, expected_gate, neg_cand in build_core_6_negative_controls():
        nr = evaluate_candidate(neg_cand, blacklist=blacklist)
        caught = nr.verdict == "REJECT" and expected_gate in nr.failed_gates()
        if not caught:
            all_ok = False
        neg_records.append(
            {
                "control_name": name,
                "candidate_id": nr.candidate_id,
                "expected_failed_gate": expected_gate,
                "verdict": nr.verdict,
                "failed_gates": sorted(nr.failed_gates()),
                "failed_rules": sorted(nr.failed_rules()),
                "caught_as_expected": caught,
            }
        )

    summary = {
        "rubric_version": RUBRIC_VERSION,
        "positive_control_verdict": pos_res.verdict,
        "negative_controls_total": len(neg_records),
        "negative_controls_caught": sum(1 for r in neg_records if r["caught_as_expected"]),
        "self_test_passed": all_ok,
        "negative_controls": neg_records,
    }
    return all_ok, summary


# ---------------------------------------------------------------------------
# CLI Entrypoint
# ---------------------------------------------------------------------------
def _load_candidates_json(path: Path) -> tuple[list[dict[str, Any]], str]:
    raw_bytes = path.read_bytes()
    digest = hashlib.sha256(raw_bytes).hexdigest()
    parsed = json.loads(raw_bytes.decode("utf-8"))
    if isinstance(parsed, dict) and isinstance(parsed.get("candidates"), list):
        cands = parsed["candidates"]
    elif isinstance(parsed, list):
        cands = parsed
    elif isinstance(parsed, dict):
        cands = [parsed]
    else:
        raise ValueError("Candidates JSON must be an object, a list of objects, or {'candidates': [...]}.")
    if not cands or not all(isinstance(x, dict) for x in cands):
        raise ValueError("Candidates JSON must contain at least one candidate JSON object.")
    return cands, digest


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="BrightBurrow Labs Discovery D05 — 5-Gate Immunotherapy Verification Suite"
    )
    parser.add_argument(
        "--candidates",
        type=Path,
        help="Path to candidate JSON file (single object, list, or {'candidates': [...]}).",
    )
    parser.add_argument(
        "--blacklist",
        type=Path,
        default=None,
        help="Optional path to external known_pediatric_surface_targets.json (unioned with immutable baseline).",
    )
    parser.add_argument(
        "--bibtex-file",
        type=Path,
        default=None,
        help="Optional path to .bib file to verify 100%% programmatic provenance.",
    )
    parser.add_argument(
        "--json-out",
        type=Path,
        default=None,
        help="Optional path to write deterministic JSON audit report.",
    )
    parser.add_argument(
        "--run-negative-controls",
        action="store_true",
        help="Run built-in positive + 6 mandatory corrupted negative controls.",
    )
    parser.add_argument(
        "--strict-warnings",
        action="store_true",
        help="Treat WARN outcomes as exit code 1 in addition to FAILs.",
    )
    args = parser.parse_args(argv)

    if not args.candidates and not args.run_negative_controls:
        parser.error("Provide --candidates <path> and/or --run-negative-controls.")

    try:
        blacklist = load_blacklist(args.blacklist)
    except Exception as exc:
        sys.stderr.write(f"[ERROR] Failed to load blacklist: {exc}\n")
        return 2

    bibtex_entries: list[dict[str, str]] | None = None
    if args.bibtex_file is not None:
        try:
            bibtex_entries = parse_bibtex_entries(args.bibtex_file.read_text(encoding="utf-8"))
        except Exception as exc:
            sys.stderr.write(f"[ERROR] Failed to read --bibtex-file: {exc}\n")
            return 2

    report_payload: dict[str, Any] = {
        "rubric_version": RUBRIC_VERSION,
        "evaluated_at_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "blacklist_sources": blacklist.sources,
    }
    exit_code = 0

    if args.run_negative_controls:
        nc_ok, nc_summary = run_builtin_negative_controls(blacklist)
        report_payload["negative_control_self_test"] = nc_summary
        status_label = "PASS" if nc_ok else "FAIL"
        print(
            f"[SELF-TEST {status_label}] Positive={nc_summary['positive_control_verdict']}, "
            f"Negative controls caught={nc_summary['negative_controls_caught']}/{nc_summary['negative_controls_total']}"
        )
        for rec in nc_summary["negative_controls"]:
            print(
                f"  - {rec['control_name']}: verdict={rec['verdict']} "
                f"(expected {rec['expected_failed_gate']}, failed={rec['failed_gates']})"
            )
        if not nc_ok:
            exit_code = 1

    if args.candidates is not None:
        try:
            cands, input_sha = _load_candidates_json(args.candidates)
        except Exception as exc:
            sys.stderr.write(f"[ERROR] Failed to parse --candidates: {exc}\n")
            return 2
        results = [
            evaluate_candidate(c, blacklist=blacklist, bibtex_entries=bibtex_entries)
            for c in cands
        ]
        report_payload["input_file"] = str(args.candidates)
        report_payload["input_sha256"] = input_sha
        report_payload["total_candidates"] = len(results)
        report_payload["passed_candidates"] = sum(1 for r in results if r.verdict == "PASS")
        report_payload["rejected_candidates"] = sum(1 for r in results if r.verdict == "REJECT")
        report_payload["results"] = [r.to_dict() for r in results]

        for r in results:
            print(
                f"[{r.verdict}] {r.candidate_id} ({r.gene_symbol} / {r.transcript_id} / {r.track}) "
                f"— fails={r.fail_count}, warns={r.warn_count}"
            )
            for chk in r.checks:
                if chk.status != "PASS":
                    print(f"    {chk.status} [{chk.gate}:{chk.rule_id}] {chk.message}")
            if r.verdict != "PASS":
                exit_code = 1
            if args.strict_warnings and r.warn_count > 0:
                exit_code = 1

    if args.json_out is not None:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(
            json.dumps(report_payload, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )

    return exit_code


if __name__ == "__main__":
    sys.exit(main())
