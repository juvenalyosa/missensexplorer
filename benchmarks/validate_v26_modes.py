"""Offline evaluation of the v2.6 modes (`--apply-vcep`, `--open-licence`, splicing safety).

    python benchmarks/validate_v26_modes.py

Reads the existing held-out per-variant tables in benchmarks/results/:
  - erepo_validation_variants.csv.gz (6,310 ClinGen expert-panel classifications, 48 panels, 133 genes)
  - clinvar_benchmark_variants.csv.gz (1,972 held-out ClinVar germline missense variants, 1,181 unseen genes)
  - proteingym_variants.csv.gz (27,012 DMS variants, 71 assays, 61 human proteins)

Writes benchmarks/results/v26_modes_validation.{json,md}.
"""

from __future__ import annotations

import json
import re
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import cohen_kappa_score, roc_auc_score

from missensexplorer import __version__, vcep
from missensexplorer.predict import classify

OUT = Path(__file__).resolve().parent / "results"
PLP, BLB = {"Pathogenic", "Likely Pathogenic"}, {"Benign", "Likely Benign"}
DEFAULT_PTS = {"PVS": 8, "PS": 4, "PM": 2, "PP": 1, "BS": 4, "BP": 1}
SUFFIX_PTS = {"Supporting": 1, "Moderate": 2, "Strong": 4, "Very": 8, "Very Strong": 8, "VeryStrong": 8}


def _met_points(text: str) -> dict[str, int]:
    out: dict[str, int] = {}
    for c in (x.strip() for x in re.split(r"[,;]", text or "")):
        if not c:
            continue
        base, _, mod = c.partition("_")
        if base.startswith("BA"):
            out["BA1"] = 8
            continue
        kind = re.match(r"^[A-Z]+", base)
        pts = SUFFIX_PTS.get(mod.strip()) if mod else None
        out[base] = max(out.get(base, 0), pts or DEFAULT_PTS.get(kind.group(0) if kind else "", 0))
    return out


def _tier(points: float, ba1: bool) -> str:
    if ba1:
        return "Benign"
    if points >= 10:
        return "Pathogenic"
    if points >= 6:
        return "Likely Pathogenic"
    if points >= 0:
        return "Uncertain Significance"
    return "Likely Benign" if points >= -6 else "Benign"


def _signed_points(met: dict[str, int], drop: tuple[str, ...] = ()) -> tuple[float, bool]:
    total = 0.0
    for code, pts in met.items():
        if code in drop or code == "BA1":
            continue
        total += -pts if code.startswith("B") else pts
    return total, "BA1" in met


def _extract_signed_pp3_bp4(text: Any) -> int:
    s = str(text or "")
    if not s or s.startswith(("none", "nan")):
        return 0
    code = s.split(" ", 1)[0]
    if code.startswith("PP3_"):
        return {"Supporting": 1, "Moderate": 2, "Moderate+": 3, "Strong": 4}.get(code[4:], 0)
    if code.startswith("BP4_"):
        return -{"Supporting": 1, "Moderate": 2, "Moderate+": 3, "Strong": 4}.get(code[4:], 0)
    return 0


def _agreement(exp: pd.Series, got: pd.Series) -> dict[str, Any]:
    mask = exp.notna()
    e = exp[mask].astype(bool)
    g = got[mask].astype(bool)
    tp = int((e & g).sum())
    fn = int((e & ~g).sum())
    fp = int((~e & g).sum())
    tn = int((~e & ~g).sum())
    return {
        "evaluated": int(mask.sum()),
        "panel_met": tp + fn,
        "positive_agreement": round(tp / (tp + fn), 4) if (tp + fn) else None,
        "negative_agreement": round(tn / (tn + fp), 4) if (tn + fp) else None,
        "ppv": round(tp / (tp + fp), 4) if (tp + fp) else None,
    }


def evaluate_apply_vcep() -> dict[str, Any]:
    """Compare generic v2.5 ACMG evidence vs. --apply-vcep across all 6,310 ClinGen eRepo classifications."""
    df = pd.read_csv(OUT / "erepo_validation_variants.csv.gz")
    gen_pts = []
    vcep_pts = []
    vcep_pp3 = []
    vcep_bp4 = []
    vcep_pm2 = []
    vcep_ba1 = []
    for rec in df.to_dict("records"):
        pts0 = _extract_signed_pp3_bp4(rec.get("tool_pp3_bp4"))
        gen_pts.append(pts0)
        row = {
            "gene": rec["gene"],
            "consequence": "missense_variant",
            "revel": rec.get("revel"),
            "alphamissense": rec.get("alphamissense"),
            "spliceai_max": rec.get("spliceai_max"),
            "gnomad_popmax_af": rec.get("grpmax"),
            "acmg_pp3_bp4": rec.get("tool_pp3_bp4") if pd.notna(rec.get("tool_pp3_bp4")) else None,
            "acmg_points": pts0,
            "acmg_pm2": rec.get("tool_pm2") if pd.notna(rec.get("tool_pm2")) else None,
            "population_frequency": rec.get("population_frequency")
            if pd.notna(rec.get("population_frequency"))
            else None,
        }
        vcep.apply(row)
        pts1 = int(row.get("acmg_points") or 0)
        vcep_pts.append(pts1)
        vcep_pp3.append(pts1 > 0)
        vcep_bp4.append(pts1 < 0)
        pm2_txt = str(row.get("acmg_pm2") or "")
        vcep_pm2.append(pm2_txt.startswith("PM2"))
        freq_txt = str(row.get("population_frequency") or "")
        vcep_ba1.append(freq_txt.startswith("common: BA1"))

    df["gen_signed"] = gen_pts
    df["vcep_signed"] = vcep_pts
    df["vcep_PP3"] = vcep_pp3
    df["vcep_BP4"] = vcep_bp4
    df["vcep_PM2"] = vcep_pm2
    df["vcep_BA1"] = vcep_ba1

    # Panel signed PP3/BP4 points
    panel_signed = []
    rebuilt_ok = []
    shifts_gen: dict[str, int] = {}
    shifts_vcep: dict[str, int] = {}
    for i, rec in enumerate(df.to_dict("records")):
        mp = _met_points(str(rec.get("panel_codes") or ""))
        p_pts = mp.get("PP3", 0) - mp.get("BP4", 0)
        panel_signed.append(p_pts)
        tot, ba1 = _signed_points(mp)
        ok = _tier(tot, ba1) == rec["assertion"]
        rebuilt_ok.append(ok)
        if ok:
            base, ba1 = _signed_points(mp, drop=("PP3", "BP4"))
            c_gen = _tier(base + gen_pts[i], ba1)
            c_vcep = _tier(base + vcep_pts[i], ba1)
            if c_gen != rec["assertion"]:
                k = f"{rec['assertion']} -> {c_gen}"
                shifts_gen[k] = shifts_gen.get(k, 0) + 1
            if c_vcep != rec["assertion"]:
                k = f"{rec['assertion']} -> {c_vcep}"
                shifts_vcep[k] = shifts_vcep.get(k, 0) + 1
    df["panel_signed"] = panel_signed

    ev = df["exp_PP3"].notna() | df["exp_BP4"].notna()
    pp3_met = df["exp_PP3"].fillna(0) > 0
    criteria: dict[str, Any] = {}
    for code in ("PP3", "BP4", "PM2", "BA1"):
        criteria[code] = {
            "generic": _agreement(df[f"exp_{code}"], df[f"tool_{code}"]),
            "apply_vcep": _agreement(df[f"exp_{code}"], df[f"vcep_{code}"]),
        }

    return {
        "n_classifications": len(df),
        "n_panels": int(df["panel"].nunique()),
        "n_genes": int(df["gene"].nunique()),
        "criteria": criteria,
        "strength_agreement": {
            "evaluated_n": int(ev.sum()),
            "generic_exact": round(float((df.loc[ev, "panel_signed"] == df.loc[ev, "gen_signed"]).mean()), 4),
            "apply_vcep_exact": round(float((df.loc[ev, "panel_signed"] == df.loc[ev, "vcep_signed"]).mean()), 4),
            "generic_kappa_linear": round(
                float(cohen_kappa_score(df.loc[ev, "panel_signed"], df.loc[ev, "gen_signed"], weights="linear")), 4
            ),
            "apply_vcep_kappa_linear": round(
                float(cohen_kappa_score(df.loc[ev, "panel_signed"], df.loc[ev, "vcep_signed"], weights="linear")), 4
            ),
            "panel_pp3_met_n": int(pp3_met.sum()),
            "panel_pp3_met_generic_exact": round(
                float((df.loc[pp3_met, "panel_signed"] == df.loc[pp3_met, "gen_signed"]).mean()), 4
            ),
            "panel_pp3_met_apply_vcep_exact": round(
                float((df.loc[pp3_met, "panel_signed"] == df.loc[pp3_met, "vcep_signed"]).mean()), 4
            ),
        },
        "class_shifts_on_rebuilt": {
            "rebuilt_n": int(sum(rebuilt_ok)),
            "generic": dict(sorted(shifts_gen.items())),
            "apply_vcep": dict(sorted(shifts_vcep.items())),
        },
    }


def _clinvar_metrics(sub: pd.DataFrame, *, open_licence: bool) -> dict[str, Any]:
    y = (sub["label"] == 1).to_numpy()
    score_col = "alphamissense" if open_licence else "model_score"
    valid = sub[score_col].notna().to_numpy()
    auc = float(roc_auc_score(y[valid], sub.loc[valid, score_col]))
    calls = []
    for rec in sub.to_dict("records"):
        row = {
            "alphamissense": rec.get("alphamissense"),
            "alphamissense_class": (
                "likely_pathogenic"
                if pd.notna(rec.get("alphamissense")) and rec["alphamissense"] >= 0.564
                else "likely_benign"
                if pd.notna(rec.get("alphamissense")) and rec["alphamissense"] <= 0.340
                else None
            ),
            "revel": rec.get("revel"),
            "cadd_phred": rec.get("cadd_phred"),
            "popeve": rec.get("popeve"),
            "eve": rec.get("eve"),
            "spliceai_max": rec.get("spliceai_max"),
        }
        lbl, _, _ = classify(row, {"missense_variant"}, open_licence=open_licence)
        calls.append(lbl)
    s_calls = pd.Series(calls, index=sub.index)
    is_dmg = s_calls.str.startswith(("Likely damaging", "Likely splice-altering"))
    is_ben = s_calls.str.startswith("Likely benign")
    pos = sub["label"] == 1
    neg = sub["label"] == 0
    dec = is_dmg | is_ben
    right = (pos & is_dmg) | (neg & is_ben)
    return {
        "n": len(sub),
        "coverage_score": round(float(valid.mean()), 4),
        "auc": round(auc, 4),
        "sensitivity": round(float(is_dmg[pos].mean()), 4),
        "specificity": round(float(is_ben[neg].mean()), 4),
        "benign_called_damaging": round(float(is_dmg[neg].mean()), 4),
        "pathogenic_called_benign": round(float(is_ben[pos].mean()), 4),
        "decisive_coverage": round(float(dec.mean()), 4),
        "decisive_accuracy": round(float(right[dec].mean()), 4) if dec.any() else None,
    }


def evaluate_open_licence() -> dict[str, Any]:
    """Compare --open-licence (AlphaMissense CC BY 4.0) vs. full v2.5 model across ClinVar, ProteinGym and eRepo."""
    cv = pd.read_csv(OUT / "clinvar_benchmark_variants.csv.gz")
    rare = cv[cv["grpmax"].isna() | (cv["grpmax"] < 0.001)]
    recent = cv[cv["year"] >= 2024]

    clinvar = {}
    for name, sub in (("all", cv), ("rare", rare), ("since_2024", recent)):
        clinvar[name] = {
            "full_v25": _clinvar_metrics(sub, open_licence=False),
            "open_licence": _clinvar_metrics(sub, open_licence=True),
        }

    # ProteinGym mean per-protein Spearman correlation
    pg = pd.read_csv(OUT / "proteingym_variants.csv.gz")
    pg_out: dict[str, float] = {}
    for label, col in (
        ("full_v25", "MissensExplorer v2.5"),
        ("open_licence_alphamissense", "AlphaMissense"),
        ("revel", "REVEL"),
        ("metarnn", "MetaRNN"),
    ):
        assay_corrs = []
        for (prot, _assay), grp in pg.groupby(["protein", "assay"]):
            g = grp[[col, "dms"]].dropna()
            if len(g) >= 10:
                r = float(spearmanr(g[col], -g["dms"]).statistic)
                if np.isfinite(r):
                    assay_corrs.append((prot, r))
        adf = pd.DataFrame(assay_corrs, columns=["protein", "rho"])
        pg_out[label] = round(float(adf.groupby("protein")["rho"].mean().mean()), 4)

    # eRepo P/LP vs B/LB AUC
    er = pd.read_csv(OUT / "erepo_validation_variants.csv.gz")
    er_bin = er[er["assertion"].isin(PLP | BLB)].copy()
    y_er = er_bin["assertion"].isin(PLP).to_numpy()
    er_auc = {}
    for name, col in (("full_v25", "model_score"), ("open_licence_alphamissense", "alphamissense"), ("revel", "revel")):
        m = er_bin[col].notna().to_numpy()
        er_auc[name] = round(float(roc_auc_score(y_er[m], er_bin.loc[m, col])), 4)

    return {"clinvar_held_out": clinvar, "proteingym_spearman": pg_out, "erepo_auc": er_auc}


def evaluate_splicing_safety() -> dict[str, Any]:
    """Count benign-protein missense variants with SpliceAI >= 0.2 / >= 0.5 protected from Likely benign."""
    out: dict[str, Any] = {}
    cv = pd.read_csv(OUT / "clinvar_benchmark_variants.csv.gz")
    cv_ben_prot = cv[(cv["model_score"] <= 0.30) & (cv["spliceai_max"] >= 0.2)]
    out["clinvar_held_out"] = {
        "n_protected_ge_02": len(cv_ben_prot),
        "pathogenic_ge_02": int((cv_ben_prot["label"] == 1).sum()),
        "benign_ge_02": int((cv_ben_prot["label"] == 0).sum()),
        "n_elevated_ge_05": int((cv_ben_prot["spliceai_max"] >= 0.5).sum()),
        "pathogenic_ge_05": int(((cv_ben_prot["spliceai_max"] >= 0.5) & (cv_ben_prot["label"] == 1)).sum()),
        "benign_ge_05": int(((cv_ben_prot["spliceai_max"] >= 0.5) & (cv_ben_prot["label"] == 0)).sum()),
    }
    er = pd.read_csv(OUT / "erepo_validation_variants.csv.gz")
    er_ben_prot = er[(er["model_score"] <= 0.30) & (er["spliceai_max"] >= 0.2)]
    out["erepo_panels"] = {
        "n_protected_ge_02": len(er_ben_prot),
        "by_panel_class_ge_02": er_ben_prot["assertion"].value_counts().to_dict(),
        "n_elevated_ge_05": int((er_ben_prot["spliceai_max"] >= 0.5).sum()),
        "by_panel_class_ge_05": er_ben_prot[er_ben_prot["spliceai_max"] >= 0.5]["assertion"].value_counts().to_dict(),
    }
    return out


def format_md(res: dict[str, Any]) -> str:
    """Format the validation summary as Markdown."""
    ev = res["apply_vcep"]
    st = ev["strength_agreement"]
    ol = res["open_licence"]
    sp = res["splicing_safety"]
    sh = ev["class_shifts_on_rebuilt"]
    g_sh, v_sh = sh["generic"], sh["apply_vcep"]

    def pct(v: float | None) -> str:
        return "—" if v is None else f"{100 * v:.1f}%"

    lines = [
        "# v2.6 Modes Validation (`--apply-vcep`, `--open-licence`, splicing safety)",
        "",
        f"Generated offline by `benchmarks/validate_v26_modes.py` on {res['generated']} "
        f"with MissensExplorer {res['version']}.",
        "",
        "## 1. Executable ClinGen VCEP mode (`--apply-vcep`) on all 6,310 eRepo classifications (48 panels)",
        "",
        "| Criterion | Evaluated | Generic pos / neg agreement | `--apply-vcep` pos / neg agreement |",
        "|---|---|---|---|",
    ]
    for code in ("PP3", "BP4", "PM2", "BA1"):
        g = ev["criteria"][code]["generic"]
        v = ev["criteria"][code]["apply_vcep"]
        lines.append(
            f"| {code} | {g['evaluated']:,} | {pct(g['positive_agreement'])} / {pct(g['negative_agreement'])} | "
            f"**{pct(v['positive_agreement'])} / {pct(v['negative_agreement'])}** |"
        )
    lines += [
        "",
        "| PP3/BP4 strength concordance (all 48 panels) | Generic v2.5 | `--apply-vcep` |",
        "|---|---|---|",
        f"| Exact signed-point agreement (n = {st['evaluated_n']:,}) | {pct(st['generic_exact'])} | "
        f"**{pct(st['apply_vcep_exact'])}** |",
        f"| Linear-weighted Cohen's kappa | {st['generic_kappa_linear']:.3f} | "
        f"**{st['apply_vcep_kappa_linear']:.3f}** |",
        f"| Exact strength where panel met PP3 (n = {st['panel_pp3_met_n']:,}) | "
        f"{pct(st['panel_pp3_met_generic_exact'])} | **{pct(st['panel_pp3_met_apply_vcep_exact'])}** |",
        "",
        f"Class shifts when replacing panel PP3/BP4 on {sh['rebuilt_n']:,} rebuilt classifications:",
        f"- Generic v2.5: `VUS -> LP` = {g_sh.get('Uncertain Significance -> Likely Pathogenic', 0)}, "
        f"`VUS -> LB` = {g_sh.get('Uncertain Significance -> Likely Benign', 0)}",
        f"- `--apply-vcep`: `VUS -> LP` = {v_sh.get('Uncertain Significance -> Likely Pathogenic', 0)}, "
        f"`VUS -> LB` = {v_sh.get('Uncertain Significance -> Likely Benign', 0)}",
        "",
        "## 2. Commercial-safe open-licence mode (`--open-licence`: AlphaMissense CC BY 4.0 only)",
        "",
        "| Held-out ClinVar | Mode | AUC | Sensitivity | Specificity | Benign damaging | Decisive acc |",
        "|---|---|---|---|---|---|---|",
    ]
    subsets = (("all", "All (1,972)"), ("rare", "Rare < 0.1% (1,163)"), ("since_2024", "Evaluated >= 2024 (1,542)"))
    modes = (("full_v25", "Full model (academic)"), ("open_licence", "`--open-licence` (commercial-safe)"))
    for sub_name, label in subsets:
        for mode_key, mode_lbl in modes:
            m = ol["clinvar_held_out"][sub_name][mode_key]
            lines.append(
                f"| {label} | {mode_lbl} | {m['auc']:.3f} | {pct(m['sensitivity'])} | {pct(m['specificity'])} | "
                f"{pct(m['benign_called_damaging'])} | {pct(m['decisive_accuracy'])} |"
            )
    pg = ol["proteingym_spearman"]
    ea = ol["erepo_auc"]
    cv_sp = sp["clinvar_held_out"]
    er_sp = sp["erepo_panels"]
    lines += [
        "",
        f"- **ProteinGym DMS (61 proteins, 27,012 variants, mean Spearman):** Full model **{pg['full_v25']:.3f}**, "
        f"`--open-licence` **{pg['open_licence_alphamissense']:.3f}**, REVEL {pg['revel']:.3f}, "
        f"MetaRNN {pg['metarnn']:.3f}.",
        f"- **ClinGen eRepo (P/LP vs B/LB AUC):** Full model **{ea['full_v25']:.3f}**, "
        f"`--open-licence` **{ea['open_licence_alphamissense']:.3f}**, REVEL {ea['revel']:.3f}.",
        "",
        "## 3. Splicing-safety override on missense variants (`model_score <= 0.30` with `SpliceAI >= 0.2`)",
        "",
        f"- **Held-out ClinVar:** {cv_sp['n_protected_ge_02']} variants protected from `Likely benign` "
        f"({cv_sp['pathogenic_ge_02']} Pathogenic, {cv_sp['benign_ge_02']} Benign); "
        f"{cv_sp['n_elevated_ge_05']} elevated to `Likely splice-altering` "
        f"({cv_sp['pathogenic_ge_05']} Pathogenic, {cv_sp['benign_ge_05']} Benign).",
        f"- **ClinGen eRepo:** {er_sp['n_protected_ge_02']} variants protected from `Likely benign` "
        f"({er_sp['by_panel_class_ge_02']}); "
        f"{er_sp['n_elevated_ge_05']} elevated to `Likely splice-altering` "
        f"({er_sp['by_panel_class_ge_05']}).",
        "",
    ]
    return "\n".join(lines)


def main() -> None:
    """Run all offline v2.6 mode evaluations and write JSON and Markdown summaries."""
    res = {
        "generated": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "version": __version__,
        "apply_vcep": evaluate_apply_vcep(),
        "open_licence": evaluate_open_licence(),
        "splicing_safety": evaluate_splicing_safety(),
    }
    (OUT / "v26_modes_validation.json").write_text(json.dumps(res, indent=2) + "\n")
    (OUT / "v26_modes_validation.md").write_text(format_md(res))
    print(format_md(res))


if __name__ == "__main__":
    main()
