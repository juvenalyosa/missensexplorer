"""ClinGen expert panel (VCEP) specifications of the ACMG/AMP criteria, by gene.

ClinGen's Variant Curation Expert Panels specify the ACMG/AMP criteria for their genes, and Pejaver et
al. (2022) note that laboratories could follow a panel's recommended tool and thresholds where one exists.
The panels' thresholds are free text; what is used here comes from ClinGen's Criteria Specification
Registry (CSpec; vcep_params.py, built by benchmarks/make_vcep_table.py):

- the strengths each panel allows for each criterion, and the PP3/BP4 it does not use for missense
  variants although CSpec marks them applicable (the text says so);
- its BA1 allele-frequency threshold, read from the text;
- its conditions the tool cannot check, quoted;
- for the ten panels whose PP3/BP4, PM2 and BA1 rules were encoded by hand (vcep_rules.py), what those
  rules give for the variant.

For a variant in a gene with a released specification, the output names the specification (with its
disease and link) and gives one note per specification with every point where the tool's evidence differs
from what the panel allows. The tool's PP3/BP4 is its own calibration, not the panel's rule: the note says
so whenever the tool gives PP3 or BP4.
"""

from __future__ import annotations

import re
from numbers import Real
from typing import Any, cast

from . import vcep_rules
from ._types import Row
from .vcep_params import VCEP as _VCEP

VCEP = cast(dict[str, Any], _VCEP)

POINTS = {"Supporting": 1, "Moderate": 2, "Strong": 4, "Very Strong": 8, "Stand Alone": 8}
NAMES = {1: "Supporting", 2: "Moderate", 3: "Moderate+", 4: "Strong", 8: "Very Strong"}
CODE_POINTS = {
    "PS1": 4,
    "PS1_Moderate": 2,
    "PM5": 2,
    "PM5_Supporting": 1,
    "PM2_Supporting": 1,
}
SEP = " | "  # between the notes of different specifications in the acmg_notes column
MAX_QUOTES = 4  # conditions quoted per criterion; the rest are counted


def specifications(gene: str | None) -> list[dict[str, Any]]:
    """The released specifications that cover `gene`, once each (empty when none does)."""
    seen: set[str] = set()
    out = []
    for s in VCEP["genes"].get(str(gene or ""), []):
        if s["id"] not in seen:
            seen.add(s["id"])
            out.append(s)
    return out


def _short(panel: str) -> str:
    return " ".join(panel.replace("Variant Curation Expert Panel", "VCEP").split())


def _diseases(s: dict[str, Any], n: int) -> str:
    """The specification's diseases, with 'X type 2A', 'X type 2B' as 'X types 2A, 2B', cut to `n` characters."""
    order: list[str] = []
    types: dict[str, list[str]] = {}
    for d in s.get("diseases") or []:
        m = re.match(r"^(.*\btype) (\S+)$", d)
        key = m[1] if m else d
        if key not in types:
            order.append(key)
            types[key] = []
        if m:
            types[key].append(m[2])
    parts = [
        f"{k}s {', '.join(types[k])}" if len(types[k]) > 1 else f"{k} {types[k][0]}" if types[k] else k for k in order
    ]
    return _cut(", ".join(parts), n)


def _name(s: dict[str, Any], several: bool) -> str:
    """'Congenital Myopathies VCEP v2.0' plus, when the gene has several specifications, what tells them apart."""
    name = f"{_short(s['panel'])} v{s['version']}"
    if several:
        what = ", ".join(x for x in (_diseases(s, 60), s.get("inheritance")) if x)
        name += f" ({what}; {s['id']})" if what else f" ({s['id']})"
    return name


def _cut(text: str, n: int) -> str:
    """`text` cut to at most `n` characters at a word boundary."""
    return text if len(text) <= n else text[:n].rsplit(" ", 1)[0].rstrip(",;") + "…"


def describe(gene: str | None) -> str | None:
    """'Familial Hypercholesterolemia VCEP v1.2, hypercholesterolemia, familial, 1 (https://...)' per specification."""
    specs = specifications(gene)
    out = []
    for s in specs:
        dis = _diseases(s, 80)
        inh = f", {s['inheritance']}" if s.get("inheritance") else ""
        out.append(f"{_short(s['panel'])} v{s['version']}{', ' + dis if dis else ''}{inh} ({s['url']})")
    return "; ".join(out) or None


def _tool_evidence(row: Row) -> list[tuple[str, str, int]]:
    """(criterion, code as written, points) of the ACMG criteria the tool gave this row."""
    out = []
    pts = _num(row.get("acmg_points"))
    if pts is not None and int(pts):
        p = int(pts)
        crit = "PP3" if p > 0 else "BP4"
        out.append((crit, f"{crit}_{NAMES.get(abs(p), str(abs(p)))}", abs(p)))
    for col in ("acmg_ps1_pm5", "acmg_pm2"):
        code = str(row.get(col) or "").split(" ")[0]
        if code in CODE_POINTS:
            out.append((code.split("_")[0], code, CODE_POINTS[code]))
    return out


def _num(x: Any) -> float | None:
    """A finite number (NumPy numbers too), or None."""
    if isinstance(x, bool) or not isinstance(x, Real):
        return None
    v = float(x)
    return v if v == v else None


def _pct(x: float) -> str:
    return f"{100 * x:.3g}%"


def _conditions(b: dict[str, Any]) -> str:
    """'“…”; “…”; BA1 exclusion variants (NM_…: …)' for a BA1 text with further conditions, else ''."""
    parts = [f"“{c}”" for c in b.get("conditions") or []]
    if ex := b.get("excluded"):
        parts.append(f"{'BA1/BS1' if ex.get('bs1') else 'BA1'} exclusion variants ({ex['text']})")
    return "; ".join(parts)


def _protein_forms(p: str) -> set[str]:
    """'p.Arg41*' and 'p.Arg41Ter' alike (a listed 'p.Asp181fs' matches any frameshift at that residue: `_excluded`)."""
    return {p, p.replace("*", "Ter"), p.replace("Ter", "*")}


def _excluded(b: dict[str, Any], row: Row) -> bool:
    """True when the row, on MANE Select, is a variant of the panel's own BA1 exclusion list."""
    ex = b.get("excluded")
    if not ex or not str(row.get("mane_select") or "").startswith(("NM_", "NC_")):
        return False  # the lists are numbered on MANE Select (or mapped to it): other transcripts would not match
    c = str(row.get("hgvsc") or "").split(":")[-1]
    p = str(row.get("hgvsp") or "").split(":")[-1].replace("%3D", "=")
    for x in ex.get("match") or []:
        if x == c or (
            x.startswith("p.")
            and p
            and (
                p in _protein_forms(x)
                or (x.endswith("fs") and "fs" in p and re.match(re.escape(x[:-2]) + r"(?!\d)", p))
            )
        ):
            return True
    return False


def _ba1(s: dict[str, Any], row: Row) -> str | None:
    """Where the panel's BA1 threshold and the tool's BA1 (grpmax above 5%) disagree."""
    from .acmg import ba1_exception, ba1_grpmax  # BA1's grpmax (groups with >= 2,000 alleles when known)

    b = s.get("ba1")
    if not b:
        return None
    if ba1_exception(row):
        return "on ClinGen's BA1 exception list (Ghosh et al. 2018): BA1 does not apply, whatever the panel's threshold"
    if _excluded(b, row):
        which = "BA1 and BS1 do not apply" if (b.get("excluded") or {}).get("bs1") else "BA1 does not apply"
        return f"on the panel's BA1 exclusion list (well-known pathogenic variants): {which}"
    g = _num(ba1_grpmax(row))
    if g is None:
        g = _num(row.get("gnomad_popmax_af"))
    if g is None:
        return None
    tool = str(row.get("population_frequency") or "").startswith("common: BA1")
    if b.get("value") is None:
        return f"its own BA1 rule: “{_cut(b['quote'], 120)}”" if tool or g >= 0.001 else None
    t, op = float(b["value"]), b.get("op") or ">"
    met = g >= t if op == ">=" else g > t
    if tool and not met:
        return f"BA1 only {op} {_pct(t)}: grpmax {_pct(g)} does not meet it"
    if met and not tool and b.get("faf"):
        # the grpmax allele frequency is at least the filtering allele frequency: "met" is not established
        conds = _conditions(b)
        return (
            f"grpmax allele frequency {_pct(g)} is above its BA1 threshold ({op} {_pct(t)}), which it applies to the "
            "filtering allele frequency (not computed here): check the filtering allele frequency"
            + (f" and its other BA1 conditions before BA1: {conds}" if conds else " before BA1")
        )
    if met and not tool:
        conds = _conditions(b)
        return f"grpmax {_pct(g)} is at or above its BA1 threshold ({op} {_pct(t)}): check its other BA1 conditions" + (
            f": {conds}" if conds else ""
        )
    return None


def is_ba1_excluded(row: Row) -> bool:
    """Return True when ``row`` matches any released expert panel's BA1 exclusion list for its gene."""
    return any(_excluded(s["ba1"], row) for s in specifications(row.get("gene")) if s.get("ba1"))


def ba1_above_5pct(gene: str | None) -> float | None:
    """The BA1 threshold when every specification of the gene sets it above 5% (VWF, ABCA4), else None.

    BA1 at 5% applies to genes without a gene-specific BA1 rule (Ghosh et al. 2018); these panels set it
    higher, so a variant between 5% and their threshold does not meet BA1.
    """
    vals = [_num((s.get("ba1") or {}).get("value")) for s in specifications(gene)]
    nums = [v for v in vals if v is not None]
    if vals and len(nums) == len(vals) and all(v > 0.05 for v in nums):
        return min(nums)
    return None


def note(s: dict[str, Any], row: Row, several: bool = False) -> str | None:
    """One specification's note on the row: where the tool's evidence differs from what the panel allows."""
    parts: list[str] = []
    tool = _tool_evidence(row)
    for crit, code, pts in tool:
        if crit in s.get("not_missense", {}):
            parts.append(f"does not use {crit} for missense variants (“{_cut(s['not_missense'][crit], 100)}”)")
            continue
        allowed = s["allowed"].get(crit)
        if allowed is None:
            continue
        if not allowed:
            parts.append(f"does not use {crit}")
            continue
        levels = sorted(POINTS[a] for a in allowed)
        if pts > levels[-1]:
            parts.append(f"allows {crit} up to {NAMES[levels[-1]]}: the tool's {code} ({pts} points) is stronger")
        elif pts < levels[0] and crit == "PM2":
            # confirmed absence meets a moderate PM2 threshold
            parts.append(f"uses PM2 only at {', '.join(allowed)}: the tool's {code} is weaker")
        elif pts < levels[0] and crit in ("PS1", "PM5"):
            # the tool lowered the strength because the reference is likely pathogenic or has one review star
            parts.append(
                f"has no {crit} below {allowed[0]}: the tool lowered {crit} because the ClinVar reference is likely "
                "pathogenic or has one review star, and the panel judges the reference under its own specification"
            )
        elif pts < levels[0]:
            parts.append(f"uses {crit} only at {', '.join(allowed)} (its own thresholds)")
        elif pts not in levels:
            parts.append(f"has no {pts}-point {crit} ({', '.join(allowed)}): the tool's {code} is not one of them")
    rule = vcep_rules.RULES.get(str(row.get("gene") or ""))
    if rule and rule.get("spec") in (s["id"], "RASopathy") and str(s["panel"]).startswith(rule["panel"]):
        if got := vcep_rules.describe(row):
            parts.append(f"its rules give {got}")
    elif any(
        c in ("PP3", "BP4") and c not in s.get("not_missense", {}) and s["allowed"].get(c) != [] for c, _, _ in tool
    ):
        parts.append("it sets its own predictor and thresholds for PP3/BP4 (the tool's PP3/BP4 is its own calibration)")
    if b := _ba1(s, row):
        parts.append(b)
    for crit, _code, _ in tool:
        quotes = s.get("conditions", {}).get(crit, [])
        for q in quotes[:MAX_QUOTES]:
            parts.append(f"on {crit}: “{q}”")
        if len(quotes) > MAX_QUOTES:
            parts.append(f"on {crit}: {len(quotes) - MAX_QUOTES} more conditions in the specification")
    if not parts:
        return None
    return f"{_name(s, several)}: {'; '.join(parts)} ({s['url']})"


def notes(row: Row) -> list[str]:
    """One note per specification covering the row's gene, on what differs from the tool's evidence."""
    specs = specifications(row.get("gene"))
    return [n for s in specs if (n := note(s, row, len(specs) > 1))]


def _panel_pm2_code(spec: dict[str, Any] | None) -> str:
    """Return 'PM2_Moderate' if the specification uses PM2 only at Moderate, else 'PM2_Supporting'."""
    allowed = (spec or {}).get("allowed", {}).get("PM2") or []
    return "PM2_Moderate" if allowed == ["Moderate"] else "PM2_Supporting"


def _step_down(pts: int, allowed_points: list[int]) -> int:
    """Return the highest allowed strength <= ``pts``, or 0 when none is allowed."""
    ok = [p for p in allowed_points if p <= pts]
    return max(ok) if ok else 0


def apply(row: Row) -> bool:
    """Apply ClinGen expert-panel (VCEP) specifications directly to a row's ACMG evidence in place.

    For the ten panels whose PP3/BP4, PM2 and BA1 rules are encoded in :mod:`missensexplorer.vcep_rules`
    (35 genes covering 55% of ClinGen eRepo missense classifications), those rules replace the generic
    PP3/BP4, PM2 and (for non-FAF thresholds) BA1 evidence. For all other covered genes (138 genes across
    127 released ClinGen CSpec specifications), PP3/BP4 are withheld when every specification forbids them
    for missense variants, and capped to the highest strength allowed when every specification agrees on a
    stricter cap (eliminating uncapped PP3_Strong over-calling).

    Args:
        row: One results row with ``gene``, ``acmg_pp3_bp4``, ``acmg_points``, ``acmg_pm2`` and
            ``population_frequency`` already populated.

    Returns:
        True when any ACMG field on ``row`` was modified by a VCEP specification.
    """
    from . import acmg

    gene = str(row.get("gene") or "")
    specs = specifications(gene)
    if not specs:
        return False
    changed = False
    rule = vcep_rules.RULES.get(gene)
    if rule is not None:
        spec = next(
            (
                s
                for s in specs
                if rule.get("spec") in (s["id"], "RASopathy") and str(s["panel"]).startswith(rule["panel"])
            ),
            specs[0],
        )
        changed = _apply_encoded_rule(row, rule, spec, acmg) or changed
        score_col = rule.get("score")
        if score_col and _num(row.get(score_col)) is None:
            # e.g. open-licence mode (no REVEL): still enforce the specification's PP3/BP4 cap
            changed = _apply_cspec_caps(row, specs) or changed
        return changed
    return _apply_cspec_caps(row, specs)


def _apply_encoded_rule(row: Row, rule: dict[str, Any], spec: dict[str, Any], acmg_mod: Any) -> bool:
    """Apply a hand-encoded VCEP rule (vcep_rules.RULES) to PP3/BP4, PM2 and non-FAF BA1."""
    changed = False
    panel = f"{rule['panel']} VCEP"
    c = vcep_rules.panel_rule_codes(row, rule)
    is_missense = "missense_variant" in str(row.get("consequence") or "") or row.get("acmg_pp3_bp4") is not None
    if is_missense:
        score_col = rule.get("score")
        s = _num(row.get(score_col)) if score_col else None
        sp = _num(row.get("spliceai_max"))
        if score_col is None:
            row["acmg_pp3_bp4"] = f"none (withheld: {panel} does not use PP3/BP4 for missense variants)"
            row["acmg_points"] = 0
            changed = True
        elif c["PP3"]:
            pts = int(c["PP3"])
            if s is not None and not (
                rule.get("pp3_spliceai") is not None
                and sp is not None
                and sp >= rule["pp3_spliceai"]
                and all(s < t for t, *_ in rule.get("pp3", []))
            ):
                basis = f"REVEL {s:.3f}"
            else:
                basis = f"SpliceAI {sp:.2f}" if sp is not None else "panel rule"
            row["acmg_pp3_bp4"] = f"PP3_{NAMES[pts]} ({panel}; {basis})"
            row["acmg_points"] = pts
            changed = True
        elif c["BP4"] and s is not None:
            pts = int(c["BP4"])
            row["acmg_pp3_bp4"] = f"BP4_{NAMES[pts]} ({panel}; REVEL {s:.3f})"
            row["acmg_points"] = -pts
            changed = True
        elif s is not None:
            row["acmg_pp3_bp4"] = f"none ({panel}; REVEL {s:.3f}, indeterminate)"
            row["acmg_points"] = 0
            changed = True
    if rule.get("pm2"):
        pm2_text = str(row.get("acmg_pm2") or "")
        af = _num(row.get("gnomad_popmax_af"))
        no_data = af is None and "absent from gnomAD" not in pm2_text
        if c["PM2"]:
            code = _panel_pm2_code(spec)
            why = "absent from gnomAD" if af is None else f"grpmax {_pct(af)}"
            if "few reads there" in pm2_text:
                why += "; few reads there: check"
            row["acmg_pm2"] = f"{code} ({panel}; {why})"
            changed = True
        elif not no_data:
            why = (
                "absent from gnomAD, but panel requires 20x coverage"
                if "few reads there" in pm2_text and rule.get("pm2_coverage")
                else f"grpmax {_pct(af)}"
                if af is not None
                else "threshold not met"
            )
            row["acmg_pm2"] = f"not met ({panel}; {why})"
            changed = True
    if c["BA1"] and not acmg_mod.ba1_exception(row) and not is_ba1_excluded(row):
        af = _num(row.get("gnomad_popmax_af"))
        if af is not None and not vcep_rules._ba1_on_faf(row, rule):
            row["population_frequency"] = f"common: BA1 ({panel}; grpmax {_pct(af)})"
            changed = True
    return changed


def _apply_cspec_caps(row: Row, specs: list[dict[str, Any]]) -> bool:
    """Apply unambiguous CSpec PP3/BP4 exclusions and strength caps when all specs for a gene agree."""
    pts_val = _num(row.get("acmg_points"))
    if pts_val is None or int(pts_val) == 0:
        return False
    pts = int(pts_val)
    crit = "PP3" if pts > 0 else "BP4"
    mag = abs(pts)
    text = str(row.get("acmg_pp3_bp4") or "")
    shown = text.split("(", 1)[1].rstrip(")") if "(" in text else text
    # All specifications for this gene forbid this criterion for missense variants
    if all(crit in s.get("not_missense", {}) or s["allowed"].get(crit) == [] for s in specs):
        label = _short(specs[0]["panel"]) if len(specs) == 1 else "gene VCEPs"
        row["acmg_pp3_bp4"] = f"none ({shown}; withheld: {label} does not use {crit} for missense variants)"
        row["acmg_points"] = 0
        return True
    # Only cap when every specification defines allowed levels for this criterion (and none forbids it)
    allowed_sets: list[list[int]] = []
    for s in specs:
        if crit in s.get("not_missense", {}):
            return False
        al = s["allowed"].get(crit)
        if not al:
            return False
        allowed_sets.append(sorted(POINTS[a] for a in al))
    # Conservative cap across specs: allow only up to the maximum permitted by every spec
    capped_each = [_step_down(mag, lvls) for lvls in allowed_sets]
    new_mag = min(capped_each)
    if new_mag < mag:
        label = _short(specs[0]["panel"]) if len(specs) == 1 else "gene VCEPs"
        if new_mag == 0:
            row["acmg_pp3_bp4"] = f"none ({shown}; withheld by {label})"
            row["acmg_points"] = 0
        else:
            row["acmg_pp3_bp4"] = f"{crit}_{NAMES[new_mag]} ({shown}; capped by {label})"
            row["acmg_points"] = new_mag if pts > 0 else -new_mag
        return True
    return False
