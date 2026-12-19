"""MissensExplorer web interface (Streamlit).

Run with:  missensexplorer web     (or)     streamlit run streamlit_app.py
"""

from __future__ import annotations

import html
import numbers
from typing import TYPE_CHECKING, Any, cast
from urllib.parse import quote

import altair as alt
import httpx
import pandas as pd
import streamlit as st

from missensexplorer import __version__, acmg, protein, vcep
from missensexplorer.aa import AA_NAMES
from missensexplorer.cache import Cache
from missensexplorer.inputs import vcf_samples
from missensexplorer.predict import PredictOptions, predict, prediction_status
from missensexplorer.report import run_info, to_bytes, to_fasta

if TYPE_CHECKING:
    from missensexplorer.predict import PredictionResult

st.set_page_config(page_title="MissensExplorer", page_icon="🧬", layout="wide")

EXAMPLE = """BRAF V600E
TP53: R175H, R248Q, R273H, P72R
KRAS:p.G12D
BRCA1:c.5096G>A
chr17:7675088 C>T
rs113488022
CFTR p.Phe508del"""

FORMATS_HELP = """
| You write | Meaning |
|---|---|
| `BRAF V600E`, `BRAF:p.Val600Glu` | protein change in a gene |
| `TP53: R175H, R248Q` | several changes in one gene |
| `BRCA1:c.5096G>A`, `NM_004333.6:c.1799T>A` | cDNA (HGVS c.) |
| `chr7:140753336 A>T`, `7-140753336-A-T` | genomic position + alleles |
| `NC_000007.14:g.140753336A>T` | genomic HGVS |
| `rs113488022` | dbSNP id (all alleles) |
| `V600E` | bare change, when *Default gene* is set |
"""

# Status colours (fixed palette); always paired with a shape, a label and the y-position.
STATUS = {
    "Damaging": ("#d03b3b", "triangle-up", "🔴"),
    "Uncertain": ("#fab219", "diamond", "🟡"),
    "Benign / silent": ("#0ca30c", "circle", "🟢"),
    "Not assessed": ("#8a8986", "square", "⚪"),
}


def status_of(label: str | None) -> str:
    """Return the status group of a prediction label: a key of STATUS."""
    return prediction_status(label)


def _isnum(v: Any) -> bool:
    """Whether ``v`` is a real number (not a bool, not NaN)."""
    return isinstance(v, numbers.Real) and not isinstance(v, bool) and v == v


def _val(v: Any, default: Any = None) -> Any:
    """Return ``v``, or ``default`` when it is missing (None, NaN or '')."""
    if v is None or (isinstance(v, float) and v != v) or v == "":
        return default
    return v


# --------------------------------------------------------------------------- sidebar

with st.sidebar:
    st.header("Settings")
    assembly = st.selectbox(
        "Genome build",
        ["auto", "GRCh38", "GRCh37"],
        help="Used for genomic coordinates and VCF files. 'auto' reads the VCF header "
        "and checks REF alleles against both builds.",
    )
    predictors = st.toggle(
        "Pathogenicity predictors",
        True,
        help="AlphaMissense, REVEL, CADD, EVE/popEVE, SpliceAI, SIFT and PolyPhen-2 via the Ensembl VEP REST plugins.",
    )
    context = st.toggle("Protein context (UniProt + AlphaFold)", True)
    clinvar_on = st.toggle("ClinVar classification", True)
    noncoding = st.toggle(
        "Include non-coding variants",
        False,
        help="Also list intronic, UTR, upstream/downstream and intergenic consequences.",
    )
    somatic = st.toggle(
        "Somatic oncogenicity (tumours)",
        False,
        help="ClinGen/CGC/VICC oncogenicity points from cancerhotspots.org hotspots, the gene's role (IntOGen, or "
        "UniProt when IntOGen does not decide), ClinVar oncogenicity classifications, CIViC functional studies, "
        "gnomAD and the calibrated computational evidence.",
    )
    apply_vcep = st.toggle(
        "Apply ClinGen VCEP rules",
        False,
        help="Apply ClinGen expert-panel specifications directly to ACMG criteria (encoded rules for the 10 largest "
        "panels; CSpec exclusions and PP3/BP4 strength caps across all 138 covered genes).",
    )
    open_licence = st.toggle(
        "Open-licence mode (commercial-safe)",
        False,
        help="Omit non-commercial/restricted annotations (REVEL, CADD, SpliceAI, COSMIC, SIFT, PolyPhen-2) "
        "and use only open-licence AlphaMissense (CC BY 4.0) and EVE/popEVE.",
    )
    structure_3d = st.toggle(
        "3D structural metrics (AlphaFold PDB)",
        False,
        help="Download AlphaFold PDB coordinates and compute 3D residue burial and proximity (<= 8 Å) to "
        "UniProt functional sites.",
    )
    mane_plus = st.toggle(
        "Include MANE Plus Clinical transcripts",
        False,
        help="Also report secondary clinically relevant isoforms alongside MANE Select (e.g. CDKN2A p14ARF).",
    )
    freq_choices = {
        "> 5% in gnomAD → benign (BA1)": 0.05,
        "> 1% in gnomAD → benign (BS1)": 0.01,
        "Off (do not use frequency)": 0.0,
    }
    freq_label = st.selectbox(
        "Frequency rule",
        list(freq_choices),
        help="A common variant (gnomAD grpmax) becomes benign regardless of protein-level scores "
        "(ClinGen BA1 exceptions are kept).",
    )
    common_af = freq_choices[freq_label] or None
    acmg_choices = {
        "Model score (own calibration)": "model",
        "REVEL (ClinGen thresholds)": "revel",
        "AlphaMissense (ClinGen thresholds)": "alphamissense",
    }
    acmg_label = st.selectbox(
        "ACMG PP3/BP4 source",
        list(acmg_choices),
        index=2 if open_licence else 0,
        disabled=open_licence,
        help="Score used for PP3/BP4. Open-licence mode always uses AlphaMissense with ClinGen thresholds "
        "(Bergquist et al. 2025).",
    )
    acmg_source = "alphamissense" if open_licence else acmg_choices[acmg_label]
    workers = st.slider("Parallel requests", 1, 8, 4)
    if st.button("Clear cache", help="Cached API answers make repeated analyses instant (30 days)."):
        with Cache() as cache:
            cache.clear()
        st.toast("Cache cleared")
    st.divider()
    st.caption(
        f"MissensExplorer {__version__} · data: Ensembl VEP, AlphaMissense, REVEL, CADD, EVE, SpliceAI, "
        "UniProt, AlphaFold DB, ClinVar, gnomAD.\n\n"
        "**Research use only** — computational predictions are not a clinical diagnosis."
    )

# --------------------------------------------------------------------------- input

st.title("🧬 MissensExplorer")
st.markdown("Type mutations or upload VCF / CSV files and see **how each variant changes the protein**.")

# Shareable links: ?q=BRAF+V600E;TP53+R175H&gene=TP53 fills the box and runs once.
if "q" in st.query_params and not st.session_state.get("_q_done"):
    st.session_state["text"] = st.query_params["q"].replace(";", "\n")
    st.session_state["_auto_run"] = True
    st.session_state["_q_done"] = True

tab_text, tab_files = st.tabs(["✍️  Type mutations", "📁  Upload files"])
with tab_text:
    c1, c2 = st.columns([3, 1])
    with c2:
        gene = st.text_input(
            "Default gene (optional)",
            placeholder="e.g. TP53",
            value=st.query_params.get("gene", ""),
            help="Lets you type bare changes such as 'R175H' or 'c.524G>A'.",
        )
        st.button("Load example", on_click=lambda: st.session_state.update(text=EXAMPLE), width="stretch")
        with st.popover("Accepted formats", width="stretch"):
            st.markdown(FORMATS_HELP)
    with c1:
        text = st.text_area("Variants — one or more per line", key="text", height=190, placeholder=EXAMPLE)

with tab_files:
    uploads = st.file_uploader(
        "VCF, VCF.gz, CSV, TSV, XLSX or TXT",
        accept_multiple_files=True,
        type=["vcf", "gz", "bgz", "csv", "tsv", "tab", "txt", "xlsx"],
    )
    f1, f2, f3 = st.columns([2, 1.3, 1])
    genes_txt = f1.text_input(
        "Only these genes (optional)",
        placeholder="TP53, BRCA1, BRCA2",
        help="Keeps only variants inside these genes — much faster for exomes/genomes.",
    )
    samples: list[str] = []
    for up in uploads or []:
        try:
            for s in vcf_samples(up.name, up.getvalue()):
                if s not in samples:
                    samples.append(s)
        except Exception:  # not a VCF
            pass
    sample = None
    if samples:
        choice = f2.selectbox("Sample", ["All carriers", *samples], index=1 if len(samples) == 1 else 0)
        sample = None if choice == "All carriers" else choice
    pass_only = f3.checkbox("FILTER = PASS only")

run = st.button("Predict protein effect", type="primary", icon="🔬", width="stretch")
run = run or st.session_state.pop("_auto_run", False)

if run:
    files = [(u.name, u.getvalue()) for u in uploads or []]
    if not (text or "").strip() and not files:
        st.warning("Type at least one variant or upload a file.")
    else:
        bar = st.progress(0.0, text="Starting…")

        def cb(stage: str, done: int, total: int) -> None:
            """Show the pipeline's progress in the bar."""
            bar.progress(min(1.0, done / max(total, 1)), text=f"{stage} · {done}/{total}")

        opts = PredictOptions(
            assembly=assembly,
            default_gene=gene or None,
            genes=[g for g in genes_txt.replace(";", ",").split(",") if g.strip()] or None,
            sample=sample,
            pass_only=pass_only,
            include_noncoding=noncoding,
            predictors=predictors,
            protein_context=context,
            clinvar=clinvar_on,
            common_af=common_af,
            acmg_source=acmg_source,
            oncogenicity=somatic,
            apply_vcep=apply_vcep,
            open_licence=open_licence,
            structure_3d=structure_3d,
            mane_plus_clinical=mane_plus,
            workers=workers,
        )
        try:
            st.session_state["res"] = predict(text=text or "", files=files, options=opts, progress=cb)
        except Exception as e:  # show, don't crash the app
            st.error(f"Analysis failed: {e}")
        bar.empty()


# --------------------------------------------------------------------------- helpers for results


@st.cache_data(show_spinner=False, max_entries=64, ttl=86400)
def fetch_text(url: str) -> str | None:
    """Download a text file (an AlphaFold PDB file; cached for a day), or None if it cannot be fetched."""
    try:
        r = httpx.get(url, timeout=60, follow_redirects=True)
        return r.text if r.status_code == 200 else None
    except httpx.HTTPError:
        return None


def structure_html(
    pdb: str,
    pos: int,
    label: str,
    height: int = 600,
    *,
    uniprot_entry: dict[str, Any] | None = None,
    gene: str = "",
    af_entry_id: str = "",
    structural_3d_note: str = "",
) -> str:
    """Return the cinematic 3Dmol.js HTML viewer coloured by UniProt motifs with pLDDT > 80 default filter.

    Args:
        pdb: Structure in PDB format.
        pos: Residue number to highlight.
        label: Text shown at the residue.
        height: Viewer height in pixels (kept for compatibility; the HTML page fills its iframe).
        uniprot_entry: Compact UniProt entry with structural/functional features, or None.
        gene: Gene symbol shown in the studio header.
        af_entry_id: AlphaFold DB model identifier.
        structural_3d_note: Burial/proximity summary text.
    """
    from . import structure3d

    _ = height
    return structure3d.render_structure_html(
        pdb,
        pos,
        label,
        script_src="https://cdn.jsdelivr.net/npm/3dmol@2.4.2/build/3Dmol-min.js",
        uniprot_entry=uniprot_entry,
        gene=gene,
        af_entry_id=af_entry_id,
        structural_3d_note=structural_3d_note,
        lang="en",
        standalone=True,
    )


def lollipop(
    gdf: pd.DataFrame, length: int | None, domains: list[dict[str, Any]], selected: int | None
) -> alt.LayerChart:
    """Variants along the protein: x = residue, y = effect score, colour + shape = prediction.

    Args:
        gdf: The gene's rows of the results table.
        length: Protein length (the x axis); None to fit the variants.
        domains: Protein domains drawn under the axis: ``name``, ``start``, ``end``, ``mid`` and ``short``
            (the label shown, '' when the domain is too narrow).
        selected: Index of the row to label; None for none.
    """
    d = gdf.copy()
    d["status"] = d["prediction"].map(status_of)
    d["score"] = d["effect_score"].where(d["effect_score"].notna(), 0.5)
    d["zero"] = 0.0
    d["label"] = d["protein_change"].fillna("")
    d["sel"] = d.index == selected
    names = list(STATUS)
    color = alt.Color(
        "status:N",
        title=None,
        scale=alt.Scale(domain=names, range=[STATUS[k][0] for k in names]),
        legend=alt.Legend(orient="top", symbolSize=90),
    )
    shape = alt.Shape("status:N", scale=alt.Scale(domain=names, range=[STATUS[k][1] for k in names]), legend=None)
    xmax = length or int(d["protein_position"].max() * 1.05) + 1
    xs = alt.Scale(domain=[0, xmax], nice=False)
    ys = alt.Scale(domain=[-0.18, 1.15], nice=False)
    x = alt.X("protein_position:Q", title="Residue", scale=xs)
    y = alt.Y("score:Q", title="Effect score", scale=ys, axis=alt.Axis(values=[0, 0.5, 1], grid=True))
    tooltip = [
        alt.Tooltip("label:N", title="Change"),
        alt.Tooltip("prediction:N", title="Prediction"),
        alt.Tooltip("effect_score:Q", title="Effect score", format=".2f"),
        alt.Tooltip("alphamissense:Q", title="AlphaMissense", format=".2f"),
        alt.Tooltip("clinvar:N", title="ClinVar"),
        alt.Tooltip("input:N", title="Input"),
    ]
    base = alt.Chart(d)
    stems = base.mark_rule(strokeWidth=2, opacity=0.6).encode(
        x=x, y=alt.Y("zero:Q", scale=ys), y2="score:Q", color=color
    )
    dark = getattr(getattr(st.context, "theme", None), "type", None) == "dark"
    surface, ink = ("#0e1117", "#fafafa") if dark else ("#ffffff", "#262730")
    pts = base.mark_point(filled=True, size=110, stroke=surface, strokeWidth=2, opacity=1).encode(
        x=x, y=y, color=color, shape=shape, tooltip=tooltip
    )
    labels = (
        base.transform_filter(alt.datum.sel)
        .mark_text(dy=-14, fontSize=12, fontWeight="bold", color=ink)
        .encode(x=x, y=y, text="label:N")
    )
    layers = [stems, pts, labels]
    if domains:
        dd = pd.DataFrame(domains)
        dd["y0"], dd["y1"], dd["ym"] = -0.15, -0.05, -0.10
        band = (
            alt.Chart(dd)
            .mark_rect(cornerRadius=4, opacity=0.3, color="#7f7f7a")
            .encode(
                x=alt.X("start:Q", scale=xs),
                x2="end:Q",
                y=alt.Y("y0:Q", scale=ys),
                y2="y1:Q",
                tooltip=[
                    alt.Tooltip("name:N", title="Domain"),
                    alt.Tooltip("start:Q", title="From"),
                    alt.Tooltip("end:Q", title="To"),
                ],
            )
        )
        txt = (
            alt.Chart(dd)
            .mark_text(fontSize=10, color=ink)
            .encode(x=alt.X("mid:Q", scale=xs), y=alt.Y("ym:Q", scale=ys), text="short:N")
        )
        layers = [band, txt, *layers]
    return alt.layer(*layers).properties(height=230).configure_view(strokeWidth=0)


def link(label: str, url: str) -> str:
    """Return a Markdown link."""
    return f"[{label}]({url})"


def _summary(res: PredictionResult) -> None:
    """Show the run's metrics, warnings, skipped variants and provenance."""
    s = res.stats
    st.divider()
    m = st.columns(6)
    m[0].metric("Variants analysed", s.get("inputs", 0))
    m[1].metric("Protein-level results", s.get("rows", 0))
    m[2].metric("Likely damaging", s.get("likely_damaging", 0))
    m[3].metric("Not analysed", s.get("errors", 0))
    m[4].metric("Genome build", res.assembly)
    m[5].metric("Time", f"{s.get('seconds', 0)} s")
    for w in res.warnings:
        st.warning(w, icon="⚠️")
    skipped = [
        f"{s[k]} {lbl}"
        for k, lbl in [
            ("no_protein_effect", "without coding/splice consequence"),
            ("file_skipped_not_carried", "not carried by the sample(s)"),
            ("file_skipped_outside_genes", "outside the selected genes"),
            ("file_skipped_symbolic", "symbolic/structural alleles"),
            ("file_skipped_filter", "not passing FILTER"),
        ]
        if s.get(k)
    ]
    if skipped:
        st.caption("Skipped: " + " · ".join(skipped))
    run = getattr(res, "run", None) or {}
    with st.expander(f"Run information · {run.get('annotation', '')}"):
        st.dataframe(run_info(res), hide_index=True, width="stretch")


def _filtered(df: pd.DataFrame) -> pd.DataFrame:
    """Show the status filter and the search box; return the rows they keep."""
    fc1, fc2 = st.columns([2, 1])
    present = [k for k in STATUS if k in set(df["status"])]
    show = fc1.segmented_control(
        "Show", present, selection_mode="multi", default=present, format_func=lambda k: f"{STATUS[k][2]} {k}"
    )
    q = fc2.text_input("Search", placeholder="gene, change or input", label_visibility="collapsed")
    view = df[df["status"].isin(show or present)]
    if q:
        ql = q.lower()
        view = view[
            view[["gene", "protein_change", "input", "hgvsp"]]
            .astype(str)
            .apply(lambda c: c.str.lower().str.contains(ql, regex=False))
            .any(axis=1)
        ]
    return view


def _results_table(view: pd.DataFrame) -> Any:
    """Show the results table (one selectable row); return its selection state."""
    has_mane_plus = "mane_plus_clinical" in view.columns and view["mane_plus_clinical"].notna().any()
    tx_col = (
        view["transcript"].fillna("")
        + view.get("mane_plus_clinical", pd.Series("", index=view.index)).map(lambda x: " (MANE+)" if _val(x) else "")
        if has_mane_plus
        else pd.Series("", index=view.index)
    )
    disp = pd.DataFrame(
        {
            "Input": view["input"],
            "Gene": view["gene"],
            "Transcript": tx_col,
            "Change": view["protein_change"],
            "Consequence": view["consequence"].fillna("").str.replace("_variant", "").str.replace("_", " "),
            "Prediction": view["status"].map(lambda k: STATUS[k][2]) + " " + view["prediction"].fillna(""),
            "Effect": view["effect_score"],
            "With frequency": view["score_with_frequency"],
            "ACMG": view["acmg_codes"].fillna("")
            + view.get("acmg_notes", pd.Series("", index=view.index)).map(lambda x: " ⚠" if _val(x) else ""),
            "Oncogenicity": view.get("oncogenicity", pd.Series("", index=view.index)),
            "AlphaMissense": view["alphamissense"],
            "REVEL": view["revel"],
            "CADD": view["cadd_phred"],
            "pLDDT": view["plddt"],
            "3D structure": view.get("structural_3d", pd.Series("", index=view.index)),
            "ClinVar": view["clinvar"].fillna("")
            + view["clinvar_stars"].map(lambda x: " " + "★" * int(x) if _isnum(x) and x > 0 else ""),
            "gnomAD AF": view["gnomad_af"],
            "Zygosity": view["zygosity"] if view["zygosity"].notna().any() else view["carriers"],
        }
    )
    disp = disp.loc[:, [c for c in disp.columns if disp[c].notna().any() and (disp[c].astype(str) != "").any()]]
    return st.dataframe(
        disp,
        hide_index=True,
        on_select="rerun",
        selection_mode="single-row",
        key="grid",
        column_config={
            "Effect": st.column_config.ProgressColumn(
                "Effect",
                min_value=0,
                max_value=1,
                format="%.2f",
                help="Model score for missense variants (1 = loss of function)",
            ),
            "With frequency": st.column_config.ProgressColumn(
                "With frequency",
                min_value=0,
                max_value=1,
                format="%.2f",
                help="Model score combined with the gnomAD frequency, for ranking a sample's variants. Not ACMG "
                "evidence: frequency already counts in BA1, BS1 and PM2.",
            ),
            "AlphaMissense": st.column_config.ProgressColumn("AlphaMissense", min_value=0, max_value=1, format="%.2f"),
            "REVEL": st.column_config.ProgressColumn("REVEL", min_value=0, max_value=1, format="%.2f"),
            "CADD": st.column_config.NumberColumn("CADD", format="%.1f"),
            "pLDDT": st.column_config.NumberColumn("pLDDT", format="%.0f", help="AlphaFold confidence at the residue"),
            "gnomAD AF": st.column_config.NumberColumn("gnomAD AF", format="%.2e"),
        },
    )


def _downloads(res: PredictionResult) -> None:
    """Show the download buttons (CSV, Excel, JSON and, when there are sequences, protein FASTA)."""
    d1, d2, d3, d4, _ = st.columns([1, 1, 1, 1.3, 2])
    d1.download_button("CSV", to_bytes(res, "csv"), "missensexplorer.csv", "text/csv", icon="⬇️", on_click="ignore")
    d2.download_button(
        "Excel",
        to_bytes(res, "xlsx"),
        "missensexplorer.xlsx",
        "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
        icon="⬇️",
        on_click="ignore",
    )
    d3.download_button(
        "JSON", to_bytes(res, "json"), "missensexplorer.json", "application/json", icon="⬇️", on_click="ignore"
    )
    if res.sequences:
        d4.download_button(
            "Protein FASTA",
            to_fasta(res),
            "missensexplorer_proteins.fasta",
            "text/plain",
            icon="🧬",
            on_click="ignore",
            help="Wild-type and mutant protein sequences",
        )


def _why_and_acmg(r: pd.Series) -> None:
    """Show the basis of the prediction and the ACMG evidence."""
    if _val(r["prediction_basis"]):
        st.markdown(f"**Why:** {r['prediction_basis']}")
    acmg_bits = [
        f"**{k}:** {_val(r[c])}"
        for k, c in (
            ("ACMG criteria", "acmg_codes"),
            ("PP3/BP4", "acmg_pp3_bp4"),
            ("PS1/PM5", "acmg_ps1_pm5"),
            ("PM2", "acmg_pm2"),
            ("Population frequency", "population_frequency"),
            ("ClinGen expert panel specification", "vcep_specification"),
        )
        if c in r and _val(r[c])
    ]
    if acmg_bits:
        how = ACMG_THRESHOLDS[acmg.thresholds_used(_val(r["acmg_pp3_bp4"]))]
        st.markdown(
            " · ".join(acmg_bits) + f"  \n:gray[{how}One part of an ACMG classification, not a replacement for "
            "expert review.]"
        )
    if "acmg_notes" in r and _val(r["acmg_notes"]):
        st.warning("\n".join(f"- {x}" for x in str(r["acmg_notes"]).split(vcep.SEP)), icon="⚠️")
    if _val(r.get("oncogenicity")):
        pts = r.get("oncogenicity_points")
        head = f"**Somatic oncogenicity (automatic):** {r['oncogenicity']}" + (
            f" ({int(pts or 0):+d} points)" if _isnum(pts) else ""
        )
        if _val(r.get("oncogenicity_codes")):
            head += f" · {r['oncogenicity_codes']}"
        st.markdown(
            head + f"  \n:gray[{_val(r.get('oncogenicity_evidence')) or ''}. ClinGen/CGC/VICC standard with the "
            "criteria that can be computed; functional studies (OS2) only as curated in CIViC.]"
        )
    if _val(r.get("clinical_evidence")):
        st.markdown(f"**Clinical evidence (CIViC):** {r['clinical_evidence']}")


# How the PP3/BP4 thresholds were set (acmg.thresholds_used); nothing for rows without PP3/BP4.
ACMG_THRESHOLDS = {
    "vcep": "ClinGen expert-panel (VCEP) specification applied. ",
    "model": "Model score, thresholds calibrated by the ClinGen method (this project's calibration). ",
    "clingen": "ClinGen-calibrated thresholds. ",
    None: "",
}


def _predictors(r: pd.Series) -> None:
    """Show the predictor scores and calls, with their scales."""
    preds = []
    for name, val, extra, rng in [
        ("AlphaMissense", r["alphamissense"], r["alphamissense_class"], "0–1 · >0.56 likely pathogenic"),
        ("REVEL", r["revel"], None, "0–1 · ≥0.644 supports pathogenic"),
        ("CADD (phred)", r["cadd_phred"], None, "≥25.3 supports pathogenic"),
        ("EVE", r["eve"], r["eve_class"], "0–1 · evolutionary model"),
        ("popEVE", r["popeve"], None, "more negative = more deleterious"),
        ("SIFT", r["sift_score"], r["sift"], "≤0.05 deleterious"),
        ("PolyPhen-2", r["polyphen_score"], r["polyphen"], "≥0.85 probably damaging"),
        ("SpliceAI (max Δ)", r["spliceai_max"], r["spliceai_effect"], "≥0.2 possible · ≥0.5 likely"),
    ]:
        if _isnum(val) or _val(extra):
            preds.append(
                {
                    "Predictor": name,
                    "Score": val if _isnum(val) else None,
                    "Call": str(_val(extra, "")).replace("_", " "),
                    "Scale": rng,
                }
            )
    if preds:
        st.dataframe(
            pd.DataFrame(preds),
            hide_index=True,
            column_config={"Score": st.column_config.NumberColumn(format="%.3f")},
        )


def _amino_acid_change(r: pd.Series) -> None:
    """Show the physico-chemical change, the sequence around the residue and the NMD note."""
    ra, aa = _val(r["ref_aa"]), _val(r["alt_aa"])
    if _isnum(r["grantham"]) and ra and aa:
        st.markdown(
            f"**{AA_NAMES.get(ra, ra)} → {AA_NAMES.get(aa, aa)}** ({r['aa_class_change']}) · "
            f"Grantham {int(r['grantham'])} ({r['grantham_class']}) · BLOSUM62 {int(r['blosum62'])} · "
            f"Δhydropathy {r['hydropathy_change']:+.1f} · Δvolume {r['volume_change']:+.0f} Å³"
        )
        if _val(r["physchem_notes"]):
            st.caption(r["physchem_notes"])
    if _val(r["protein_window"]):
        w = html.escape(r["protein_window"])
        w = w.replace("[", "<span style='background:#d6008f;color:white;border-radius:4px;padding:0 4px'>").replace(
            "]", "</span>"
        )
        st.markdown(
            f"<div style='font-family:monospace;font-size:1.05rem;letter-spacing:.06em'>{w}</div>",
            unsafe_allow_html=True,
        )
        note = _val(r["mutant_protein"])
        if note and note != "ok":
            st.caption(note)
    if _val(r["nmd"]):
        st.caption(r["nmd"])


def _protein_context(r: pd.Series) -> None:
    """Show the UniProt and AlphaFold context of the residue."""
    st.markdown("##### Protein context")
    facts = []
    if _val(r["protein_name"]):
        facts.append(
            f"**{r['protein_name']}** · residue {int(r['protein_position'])}"
            + (f" of {int(r['protein_length'])}" if _isnum(r["protein_length"]) else "")
        )
    if _val(r["key_site"]):
        facts.append(f"🎯 **Functional site:** {r['key_site']}")
    if _val(r["protein_features"]):
        facts.append(f"**Region:** {r['protein_features']}")
    if _val(r.get("structural_3d")):
        facts.append(f"**3D structure:** {r['structural_3d']}")
    if _isnum(r["plddt"]):
        facts.append(f"**AlphaFold pLDDT:** {r['plddt']:.0f} ({r['plddt_class']})")
    st.markdown("\n\n".join(facts) or "_No UniProt context for this transcript._")
    if _val(r.get("notes")):
        raw_notes = str(r["notes"])
        if "same codon" in raw_notes or "does not match" in raw_notes:
            st.warning(raw_notes, icon="⚠️")
        else:
            st.caption(raw_notes)
    if _val(r["uniprot_variants_here"]):
        with st.expander("Known UniProt variants at this residue"):
            for item in str(r["uniprot_variants_here"]).split(" | "):
                st.markdown(f"- {item}")
    if _val(r["uniprot_mutagenesis_here"]):
        with st.expander("Experimental mutagenesis at this residue"):
            for item in str(r["uniprot_mutagenesis_here"]).split(" | "):
                st.markdown(f"- {item}")
    if _val(r["protein_function"]):
        with st.expander("Protein function (UniProt)"):
            st.write(r["protein_function"])


def _clinical(r: pd.Series) -> None:
    """Show ClinVar, gnomAD and the sample's genotype."""
    st.markdown("##### Clinical & population")
    cl = []
    if _val(r["clinvar"]):
        stars = "★" * int(r["clinvar_stars"]) if _isnum(r["clinvar_stars"]) else ""
        txt = f"**ClinVar:** {r['clinvar']} {stars}"
        if _val(r["clinvar_review"]):
            txt += f" — _{r['clinvar_review']}_"
        cl.append(txt)
    if _val(r["clinvar_oncogenicity"]):
        cl.append(f"**Somatic / oncogenicity:** {r['clinvar_oncogenicity']}")
    if _val(r["clinvar_conditions"]):
        cl.append(f"**Conditions:** {r['clinvar_conditions']}")
    if _isnum(r["gnomad_af"]):
        cl.append(
            f"**gnomAD allele frequency:** {r['gnomad_af']:.2e}"
            + (f" (highest population {r['gnomad_popmax_af']:.2e})" if _isnum(r["gnomad_popmax_af"]) else "")
        )
    else:
        cl.append("**gnomAD:** not observed")
    if _val(r["zygosity"]):
        cl.append(f"**Zygosity:** {r['zygosity']} ({r['genotype']}, {r['sample']})")
    elif _val(r["carriers"]):
        cl.append(f"**Carriers:** {r['carriers']}")
    st.markdown("\n\n".join(cl))


def _links(res: PredictionResult, r: pd.Series) -> None:
    """Show links to the variant in UniProt, AlphaFold, ClinVar, dbSNP, gnomAD, Ensembl and PubMed."""
    links = []
    if _val(r["uniprot"]):
        links += [
            link("UniProt", f"https://www.uniprot.org/uniprotkb/{r['uniprot']}/entry"),
            link("AlphaFold", f"https://alphafold.ebi.ac.uk/entry/{r['uniprot']}"),
        ]
    if _val(r["clinvar_ids"]):
        links.append(
            link(
                "ClinVar",
                f"https://www.ncbi.nlm.nih.gov/clinvar/variation/{int(str(r['clinvar_ids'])[3:])}/",
            )
        )
    if _val(r["rsid"]):
        rs = str(r["rsid"]).split(",")[0].strip()
        links.append(link("dbSNP", f"https://www.ncbi.nlm.nih.gov/snp/{rs}"))
    ref, altn = _val(r["ref"]), _val(r["alt"])
    if ref and altn and "-" not in (ref + altn) and res.assembly == "GRCh38":
        links.append(
            link(
                "gnomAD",
                f"https://gnomad.broadinstitute.org/variant/{r['chrom']}-{int(r['pos'])}-{ref}-{altn}?dataset=gnomad_r4",
            )
        )
    if _val(r["transcript"]):
        links.append(link("Ensembl", f"https://www.ensembl.org/Homo_sapiens/Transcript/Summary?t={r['transcript']}"))
    if _val(r["pubmed_ids"]):
        ids = str(r["pubmed_ids"]).replace(" ", "").split(",")
        links.append(
            link(
                f"PubMed ({int(r['pubmed_count'])})",
                "https://pubmed.ncbi.nlm.nih.gov/?term=" + quote(" OR ".join(ids[:25])),
            )
        )
    if links:
        st.markdown(" · ".join(links))


def _structure(res: PredictionResult, r: pd.Series) -> None:
    """Show the AlphaFold structure with the mutated residue highlighted (downloads the PDB file)."""
    acc = _val(r["uniprot"], "")
    af = res.alphafold.get(acc) if acc else None
    pos = int(r["protein_position"]) if _isnum(r["protein_position"]) else None
    if af and af.get("available") and pos and _isnum(r["plddt"]):
        with st.spinner("Loading AlphaFold structure…"):
            pdb = fetch_text(af["pdb_url"])
        if pdb:
            entry = res.uniprot.get(acc)
            m3d = protein.structure_metrics_at(pdb, pos, entry)
            lbl = str(_val(r["protein_change"], pos))
            gene = str(_val(r["gene"], "") or "")
            entry_id = str(af.get("entry_id") or "")
            page = structure_html(
                pdb,
                pos,
                lbl,
                600,
                uniprot_entry=entry,
                gene=gene,
                af_entry_id=entry_id,
                structural_3d_note=str(m3d.get("structural_3d") or ""),
            )
            st.iframe(page, height=620)
            extra = f" · **3D:** {m3d['structural_3d']}" if m3d.get("structural_3d") else ""
            st.caption(
                f"AlphaFold {entry_id} (wild type) · default pLDDT > 65 and UniProt structural motifs. "
                f"Magenta = mutated residue.{extra}"
            )
            fname = f"{gene or acc}_{lbl}_3D.html".replace(" ", "_").replace("/", "-")
            st.download_button(
                "Download standalone 3D viewer (.html)",
                data=page.encode("utf-8"),
                file_name=fname,
                mime="text/html",
            )
    else:
        st.info("No AlphaFold structure mapped to this residue.")


def _domains(r: pd.Series, entry: dict[str, Any], length: int | None) -> list[dict[str, Any]]:
    """Return the UniProt domains to draw under the lollipop chart (none if the protein context was skipped)."""
    doms = []
    if not _val(r["notes"]) or "skipped" not in str(r["notes"]):
        for f in entry.get("features", []):
            if f["type"] in ("Domain", "Zinc finger", "DNA binding", "Transmembrane"):
                name = f["description"] or f["type"]
                doms.append(
                    {
                        "name": name,
                        "start": f["start"],
                        "end": f["end"],
                        "mid": (f["start"] + f["end"]) / 2,
                        "short": name if (f["end"] - f["start"]) > (length or 1000) * 0.12 else "",
                    }
                )
    return doms


def _gene_chart(res: PredictionResult, df: pd.DataFrame, r: pd.Series, idx: int) -> None:
    """Show the lollipop chart of the variants in the selected row's gene."""
    gene_rows = df[(df["gene"] == r["gene"]) & df["protein_position"].notna()]
    if len(gene_rows):
        entry = res.uniprot.get(_val(r["uniprot"], "")) or {}
        length = int(r["protein_length"]) if _isnum(r["protein_length"]) else entry.get("length")
        doms = _domains(r, entry, length)
        st.markdown(f"##### Variants along {r['gene']}")
        st.altair_chart(lollipop(gene_rows, length, doms, idx), width="stretch")


def _variant(res: PredictionResult, df: pd.DataFrame, idx: int) -> None:
    """Show the details of one row: evidence and context on the left, structure and gene chart on the right."""
    r = cast("pd.Series[Any]", df.loc[idx])  # one row: the table index is unique
    st.divider()
    stt = status_of(r["prediction"])
    title = f"{_val(r['gene'], '')} {_val(r['hgvsp'], '') or ''}"
    st.subheader(f"{title}  ({_val(r['protein_change'], '—')})")
    mane_tag = (
        f"MANE Select ({r['mane_select']})"
        if _val(r.get("mane_select"))
        else f"MANE Plus Clinical ({r['mane_plus_clinical']})"
        if _val(r.get("mane_plus_clinical"))
        else None
    )
    meta = " · ".join(
        x
        for x in (
            str(_val(r["consequence"], "")).replace("_", " "),
            _val(r.get("transcript")),
            mane_tag,
            _val(r.get("hgvsc")),
            f"`{r['input']}`",
        )
        if x
    )
    st.markdown(f"{STATUS[stt][2]} **{r['prediction']}** · {meta}")
    left, right = st.columns([1.15, 1])

    with left:
        _why_and_acmg(r)
        _predictors(r)
        _amino_acid_change(r)
        _protein_context(r)
        _clinical(r)
        _links(res, r)

    with right:
        _structure(res, r)
        _gene_chart(res, df, r, idx)


def _show_results(res: PredictionResult) -> None:
    """Show the result of the last run: metrics, table, downloads, selected variant and inputs not analysed."""
    df = res.table
    _summary(res)

    if df.empty:
        st.info(
            "No protein-level consequences found. Turn on *Include non-coding variants* in the sidebar to "
            "see everything VEP reports."
        )
    else:
        df = df.copy()
        df["status"] = df["prediction"].map(status_of)
        view = _filtered(df)
        sel = _results_table(view)
        st.caption("Select a row to see the protein-level details.")
        _downloads(res)

        rows = sel.selection.rows if sel and sel.selection else []
        idx = view.index[rows[0]] if rows and rows[0] < len(view) else (view.index[0] if len(view) else None)

        if idx is not None:
            _variant(res, df, idx)

    if len(res.errors):
        with st.expander(f"⚠️ {len(res.errors)} input(s) could not be analysed"):
            st.dataframe(res.errors, hide_index=True)


# --------------------------------------------------------------------------- results

res = st.session_state.get("res")
if res is not None:
    _show_results(res)
