"""ACMG PS1 and PM5 from ClinVar: pathogenic missense variants at the same amino-acid residue.

PS1  the same amino-acid change as an established pathogenic variant, made by a different nucleotide
     change (Strong, 4 points; PS1_Moderate, 2 points, when that variant is only likely pathogenic);
PM5  a different missense change at a residue where a missense change is established as pathogenic
     (Moderate, 2 points; PM5_Supporting, 1 point, when only likely pathogenic ones are known).
The lower strengths for likely pathogenic reference variants follow several ClinGen expert panel
specifications (e.g. glaucoma, HNF4A). Only one of the two is given (the stronger), never both.

Reference variants are ClinVar germline classifications Pathogenic, Pathogenic/Likely pathogenic
(counted as pathogenic) or Likely pathogenic with review criteria (>= 1 star, no conflicts). A
reference with a single review star (one submitter, not reviewed by anyone else) counts one step lower:
a pathogenic one like a likely pathogenic one, and a likely pathogenic one not at all. References are
matched on the reported transcript (MANE Select RefSeq, as in ClinVar's variant names), the protein
position and the reference amino acid; the variant itself never counts. When the variant may act on
splicing (SpliceAI >= 0.2), PS1/PM5 are not given: its effect need not be the amino-acid change; with
no SpliceAI score, the evidence says so.

Not checked automatically: whether the reference variant's classification is independent of PS1/PM5,
and whether the reference variant itself acts on splicing (check it for codons at exon edges).
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Any

from ._types import Row
from .aa import to_one_letter

TITLE = re.compile(r"^(N[MR]_\d+)(?:\.\d+)?\([^)]*\):(c\.\S+) \(p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)$")
PATHOGENIC = {"Pathogenic": "P", "Pathogenic/Likely pathogenic": "P", "Likely pathogenic": "LP"}
REVIEWED = {
    "practice guideline": 4,
    "reviewed by expert panel": 3,
    "criteria provided, multiple submitters, no conflicts": 2,
    "criteria provided, single submitter": 1,
}
SPLICE_CAUTION = 0.2
POINTS = {"PS1": 4, "PS1_Moderate": 2, "PM5": 2, "PM5_Supporting": 1}
WINDOW = 2  # bases on each side of the variant: covers its whole codon on either strand


@dataclass
class Reference:
    """A pathogenic or likely pathogenic ClinVar missense variant at the row's residue.

    Attributes:
        accession: ClinVar variation accession (VCV...).
        cdna: c. change of the reference variant
        protein: p.Arg156His
        level: P or LP
        stars: ClinVar review stars (1-4).
        same_change: True: same amino-acid change (PS1); False: another change here (PM5)
    """

    accession: str
    cdna: str
    protein: str
    level: str
    stars: int
    same_change: bool


def window(row: Row) -> tuple[str, int, int] | None:
    """Return the genomic window to search for a missense SNV or single-codon MNV, or None when PS1/PM5 do not apply.

    Single-codon multi-nucleotide substitutions (e.g. ``BRAF`` c.1798_1799delinsAA, p.Val600Lys) alter one
    amino acid and can satisfy PS1/PM5 against SNV ClinVar references in the same codon.

    Args:
        row: One results row; reads ``consequence``, ``protein_position``, ``chrom``, ``pos``, ``ref``, ``alt``,
            ``ref_aa`` and ``alt_aa``.

    Returns:
        ``(chrom, start, end)``, 1-based and inclusive: :data:`WINDOW` bases on each side of the variant.
    """
    if "missense_variant" not in str(row.get("consequence") or "") or not row.get("protein_position"):
        return None
    ref, alt, pos = str(row.get("ref") or ""), str(row.get("alt") or ""), row.get("pos")
    if not pos or not ref or len(ref) != len(alt) or not 1 <= len(ref) <= 3:
        return None
    ref_aa, alt_aa = str(row.get("ref_aa") or ""), str(row.get("alt_aa") or "")
    if (ref_aa and len(ref_aa) != 1) or (alt_aa and len(alt_aa) != 1):
        return None
    return str(row.get("chrom")), int(pos) - WINDOW, int(pos) + len(ref) - 1 + WINDOW


def references(row: Row, records: dict[str, dict[str, Any]], assembly: str) -> list[Reference]:
    """Return the pathogenic or likely pathogenic ClinVar missense variants at the row's residue.

    Args:
        row: One results row (a missense SNV with ``mane_select``, ``protein_position``, ``ref_aa``,
            ``alt_aa`` and ``hgvsc``).
        records: ClinVar records near the variant, by accession (from :func:`missensexplorer.clinvar.fetch`).
        assembly: ``"GRCh38"`` or ``"GRCh37"``; the variant itself is recognised by its SPDI on GRCh38
            only (by its c. change on either).

    Returns:
        The reference variants, PS1 candidates first, then by level (P before LP), stars and accession.
    """
    nm = str(row.get("mane_select") or row.get("mane_plus_clinical") or "").split(".")[0]
    pos, ref_aa, alt_aa = row.get("protein_position"), row.get("ref_aa"), row.get("alt_aa")
    own = (str(row.get("chrom")), int(row.get("pos") or 0), str(row.get("ref")), str(row.get("alt")))
    own_cdna = str(row.get("hgvsc") or "").split(":")[-1]  # MANE: Ensembl and RefSeq share c. numbering
    out = []
    for acc, rec in records.items():
        level = PATHOGENIC.get(rec.get("classification") or "")
        stars = REVIEWED.get(rec.get("review_status") or "", 0)
        m = TITLE.match(rec.get("title") or "")
        if not level or not stars or not m or m.group(1) != nm or int(m.group(4)) != pos:
            continue
        r_aa, a_aa = to_one_letter(m.group(3)), to_one_letter(m.group(5))
        if r_aa != ref_aa or not a_aa or a_aa in (r_aa, "*"):
            continue  # another residue, synonymous or nonsense
        if m.group(2) == own_cdna or _same_allele(rec, own, assembly):
            continue  # the variant itself
        out.append(Reference(acc, m.group(2), f"p.{m.group(3)}{m.group(4)}{m.group(5)}", level, stars, a_aa == alt_aa))
    return sorted(out, key=lambda x: (not x.same_change, -rank(x), x.level != "P", -x.stars, x.accession))


def rank(x: Reference) -> int:
    """How strongly a reference variant counts.

    2: full strength (pathogenic, >= 2 stars); 1: one step lower (pathogenic with 1 star, or likely
    pathogenic with >= 2 stars); 0: not used (likely pathogenic with 1 star).
    """
    if x.level == "P" and x.stars >= 2:
        return 2
    return 1 if x.level == "P" or x.stars >= 2 else 0


def _same_allele(rec: dict[str, Any], own: tuple[str, int, str, str], assembly: str) -> bool:
    """Whether a ClinVar record is the row's own allele, by its canonical SPDI (GRCh38 only)."""
    spdi = rec.get("spdi")
    if not spdi or assembly != "GRCh38":
        return False
    from .clinvar import _parse_spdi

    p = _parse_spdi(spdi)
    return p is not None and (p[0], p[1] + 1, p[2], p[3]) == own


def evidence(row: Row, refs: list[Reference] | None) -> tuple[str | None, int | None]:
    """Return the PS1/PM5 evidence of a row and its points.

    ('PM5 (p.Arg156His: Pathogenic, 2★, VCV000012345)', 2), ('none (...)', 0), or (None, None)
    when PS1/PM5 do not apply to the row or were not checked (`refs` None).

    Args:
        row: One results row; reads ``spliceai_max``.
        refs: The row's reference variants, from :func:`references`.
    """
    if refs is None:
        return None, None
    if (row.get("spliceai_max") or 0) >= SPLICE_CAUTION:
        return f"not applied (SpliceAI {row['spliceai_max']:.2f}: the variant may act on splicing)", 0
    if not refs:
        msg = "none (no pathogenic missense variant at this residue in ClinVar)"
        if "splice_region_variant" in str(row.get("consequence") or ""):
            msg += "; codon near exon boundary: split-codon references in the adjacent exon are not searched"
        return msg, 0
    usable = [x for x in refs if rank(x) > 0]
    if not usable:
        return f"none (only single-star likely pathogenic variants at this residue: {_describe(refs[0])})", 0
    same = sorted((x for x in usable if x.same_change), key=lambda x: -rank(x))
    other = sorted((x for x in usable if not x.same_change), key=lambda x: -rank(x))
    options = []
    if same:
        options.append(("PS1" if rank(same[0]) == 2 else "PS1_Moderate", same))
    if other:
        options.append(("PM5" if rank(other[0]) == 2 else "PM5_Supporting", other))
    code, used = max(options, key=lambda o: POINTS[o[0]])  # PS1 first on a tie (the more specific)
    shown = "; ".join(_describe(x) for x in used[:2]) + (f"; and {len(used) - 2} more" if len(used) > 2 else "")
    sp = row.get("spliceai_max")
    if sp is None or sp != sp:  # PS1/PM5 assume that neither variant acts on splicing (Walker et al. 2023)
        shown += "; no SpliceAI score: check that neither variant acts on splicing"
    return f"{code} ({shown})", POINTS[code]


def _describe(x: Reference) -> str:
    """Return one reference variant as shown in the evidence text."""
    level = "Pathogenic" if x.level == "P" else "Likely pathogenic"
    what = f"same change by {x.cdna}" if x.same_change else x.protein
    return f"{what}: {level}, {x.stars}★, {x.accession}"
