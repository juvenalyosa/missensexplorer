"""Clinical edge-case robustness, executable VCEP rules, open-licence mode and 3D AlphaFold metrics (offline)."""

from __future__ import annotations

import importlib
from pathlib import Path

import httpx
import pytest

from missensexplorer import acmg, protein, vcep
from missensexplorer import oncogenicity as onco
from missensexplorer.api import Http
from missensexplorer.cache import Cache
from missensexplorer.predict import PredictOptions, apply_frequency, classify, prediction_status

P = importlib.import_module("missensexplorer.predict")
DATA = Path(__file__).parent / "data"


# --------------------------------------------------------------------------- 1. Splicing safety


def test_splice_altering_missense_is_never_called_benign():
    benign_protein = {
        "alphamissense": 0.05,
        "alphamissense_class": "likely_benign",
        "revel": 0.12,
        "cadd_phred": 10.0,
    }
    # Strong SpliceAI (>= 0.5): elevated to Likely splice-altering (Damaging)
    label, score, basis = classify({**benign_protein, "spliceai_max": 0.85}, {"missense_variant"})
    assert label == "Likely splice-altering"
    assert prediction_status(label) == "Damaging"
    assert score == pytest.approx(0.85)
    assert "protein-level call: Likely benign" in basis
    assert "model score" in basis

    # Moderate SpliceAI (0.2 <= sp < 0.5): never Likely benign -> Uncertain (possible splice effect)
    label2, score2, basis2 = classify({**benign_protein, "spliceai_max": 0.32}, {"missense_variant"})
    assert label2 == "Uncertain (possible splice effect)"
    assert prediction_status(label2) == "Uncertain"
    assert score2 == pytest.approx(0.32)
    assert "protein-level call: Likely benign" in basis2

    # Already damaging at the protein level stays Likely damaging (with SpliceAI noted)
    damaging_protein = {"alphamissense": 0.99, "alphamissense_class": "likely_pathogenic", "revel": 0.95}
    label3, _, basis3 = classify({**damaging_protein, "spliceai_max": 0.85}, {"missense_variant"})
    assert label3 == "Likely damaging"
    assert "SpliceAI 0.85" in basis3


def test_splice_altering_inframe_indel_is_flagged():
    label, score, basis = classify({"cadd_phred": 15.0, "spliceai_max": 0.72}, {"inframe_deletion"})
    assert label == "Likely splice-altering"
    assert score == pytest.approx(0.72)
    assert "CADD 15.0" in basis

    label_mod, _, basis_mod = classify({"cadd_phred": 15.0, "spliceai_max": 0.30}, {"inframe_deletion"})
    assert label_mod == "Protein-altering in-frame"
    assert "possible splice effect" in basis_mod


def test_cterminal_nmd_escape_carries_caution():
    row = {
        "nmd": "NMD escape likely (last exon)",
        "protein_length": 1000,
        "protein_position": 960,
    }
    label, _, basis = classify(row, {"stop_gained"})
    assert label == "Loss of function (truncating)"
    assert "removes <= 10% of the protein" in basis


# --------------------------------------------------------------------------- 2. BA1 & VCEP exclusions


def test_apply_frequency_strict_threshold_and_vcep_ba1_exclusion():
    # Strictly > common_af (matches ClinGen BA1 > 5%)
    assert apply_frequency("Likely damaging", "basis", 0.05, 0.05) == ("Likely damaging", "basis")
    lbl, basis = apply_frequency("Likely damaging", "basis", 0.051, 0.05)
    assert lbl == "Likely benign (common in population)"
    assert "> 5%" in basis

    # VCEP exclusion list (RYR1 c.14524G>A / p.Val4842Met on MANE Select)
    ryr1_excl = {
        "gene": "RYR1",
        "mane_select": "NM_000540.3",
        "hgvsc": "ENST00000359596.8:c.14524G>A",
        "hgvsp": "ENSP00000352608.2:p.Val4842Met",
        "gnomad_popmax_af": 0.06,
    }
    assert vcep.is_ba1_excluded(ryr1_excl)
    assert P._population_frequency(ryr1_excl) == "frequent, but on an expert panel's BA1 exclusion list (grpmax 6%)"


# --------------------------------------------------------------------------- 3. Penultimate-exon 50-bp NMD & CHIP


def test_penultimate_exon_50bp_rule_downgrades_ovs1():
    # Plus-strand 3-exon gene: exon 2 ends at 2000, exon 3 is 3000..3200
    structure = {"exons": [[1000, 1200], [1800, 2000], [3000, 3200]], "cds": [1000, 3200], "length": 400}
    roles = {"TP53": onco.Role("LoF", "UniProt", 0.96, 212)}
    data = onco.Data(roles=roles, hotspots_ok=True, roles_ok=True)
    base = {
        "gene": "TP53",
        "exon": "2/3",
        "nmd": "NMD uncertain (penultimate exon; depends on distance to last junction)",
        "protein_length": 400,
        "gnomad_af": 0.0,
    }
    # 20 bp from exon 2 end (<= 50 bp) removing 5% of protein -> escapes NMD -> OVS1_Moderate
    near = {**base, "pos": 1980, "protein_position": 385}
    a_near = onco.assess(near, {"stop_gained"}, None, data, None, structure=structure)
    assert next(c for c, _ in a_near.ordered()) == "OVS1_Moderate"
    assert "within 50 bp" in a_near.evidence()

    # 20 bp from exon 2 end removing 25% of protein -> escapes NMD -> OVS1_Strong
    near_big = {**base, "pos": 1980, "protein_position": 300}
    a_big = onco.assess(near_big, {"stop_gained"}, None, data, None, structure=structure)
    assert next(c for c, _ in a_big.ordered()) == "OVS1_Strong"

    # 120 bp upstream of exon 2 end (> 50 bp) -> full OVS1
    far = {**base, "pos": 1880, "protein_position": 300}
    a_far = onco.assess(far, {"stop_gained"}, None, data, None, structure=structure)
    assert next(c for c, _ in a_far.ordered()) == "OVS1"

    # Minus-strand 3-exon gene (exons in 5'->3' transcript order): exon 2 3' boundary is 1800
    minus = {"exons": [[3000, 3200], [1800, 2000], [1000, 1200]], "cds": [1000, 3200], "length": 400}
    a_minus = onco.assess(
        {**base, "pos": 1830, "protein_position": 385}, {"frameshift_variant"}, None, data, None, structure=minus
    )
    assert next(c for c, _ in a_minus.ordered()) == "OVS1_Moderate"


def test_somatic_chip_caution_and_ba1_exception():
    hs = [
        {
            "hugoSymbol": "KRAS",
            "residue": "G12",
            "type": "single residue",
            "tumorCount": 900,
            "variantAminoAcid": {"D": 400},
            "transcriptId": "ENST00000256078",
        }
    ]
    res_hs, indels = onco.parse_hotspots(hs)
    data = onco.Data(
        residues=res_hs,
        indels=indels,
        roles={"KRAS": onco.Role("Act", "UniProt")},
        hotspots_ok=True,
        roles_ok=True,
    )
    kras = {
        "gene": "KRAS",
        "protein_change": "G12D",
        "protein_position": 12,
        "ref_aa": "G",
        "alt_aa": "D",
        "transcript": "ENST00000256078.10",
        "canonical": True,
        "gnomad_af": 2e-5,  # >= 1e-5, typical CHIP presence
        "gnomad_popmax_af": 3e-5,
    }
    a = onco.assess(kras, {"missense_variant"}, "damaging", data, [])
    assert "OP4" not in [c for c, _ in a.ordered()]
    assert "clonal haematopoiesis (CHIP)" in a.evidence()

    # BA1 exception (HFE C282Y) must not receive SBVS1/SBS1
    hfe = {
        "gene": "HFE",
        "rsid": "rs1800562",
        "alt": "A",
        "gnomad_af": 0.03,
        "gnomad_popmax_af": 0.071,
    }
    b = onco.assess(hfe, {"missense_variant"}, None, data, [])
    assert not {"SBVS1", "SBS1"} & {c for c, _ in b.ordered()}
    assert "BA1 exception/exclusion list" in b.evidence()


# --------------------------------------------------------------------------- 4. Executable VCEP mode


def test_vcep_apply_encoded_panel_and_cspec_caps():
    # Encoded panel (LDLR: REVEL >= 0.75 -> PP3_Supporting, PM2_Moderate when grpmax <= 0.0002)
    ldlr = {
        "gene": "LDLR",
        "consequence": "missense_variant",
        "revel": 0.96,
        "spliceai_max": 0.0,
        "gnomad_popmax_af": 0.0001,
        "acmg_pp3_bp4": "PP3_Strong (model 0.995)",
        "acmg_points": 4,
        "acmg_pm2": "depends on the disease (present in gnomAD)",
        "population_frequency": "rare (grpmax 0.01%)",
    }
    assert vcep.apply(ldlr) is True
    assert ldlr["acmg_points"] == 1
    assert ldlr["acmg_pp3_bp4"].startswith("PP3_Supporting (Familial Hypercholesterolemia VCEP")
    assert ldlr["acmg_pm2"].startswith("PM2_Moderate (Familial Hypercholesterolemia VCEP")
    assert acmg.codes(ldlr) == "PP3_Supporting +1, PM2_Moderate +2"

    # Encoded panel forbidding PP3/BP4 for missense (ADA - SCID)
    ada = {
        "gene": "ADA",
        "consequence": "missense_variant",
        "revel": 0.95,
        "acmg_pp3_bp4": "PP3_Strong (model 0.99)",
        "acmg_points": 4,
        "acmg_pm2": "PM2_Supporting (absent from gnomAD v4)",
        "population_frequency": "absent from gnomAD v4",
    }
    assert vcep.apply(ada) is True
    assert ada["acmg_points"] == 0
    assert "does not use PP3/BP4 for missense" in ada["acmg_pp3_bp4"]

    # Non-encoded CSpec gene with Supporting cap (MYH7 - Cardiomyopathy VCEP)
    myh7 = {
        "gene": "MYH7",
        "consequence": "missense_variant",
        "acmg_pp3_bp4": "PP3_Strong (model 0.994)",
        "acmg_points": 4,
    }
    assert vcep.apply(myh7) is True
    assert myh7["acmg_points"] == 1
    assert "PP3_Supporting" in myh7["acmg_pp3_bp4"]
    assert "capped by Cardiomyopathy VCEP" in myh7["acmg_pp3_bp4"]

    # Non-encoded CSpec gene forbidding PP3 for missense (PALB2)
    palb2 = {
        "gene": "PALB2",
        "consequence": "missense_variant",
        "acmg_pp3_bp4": "PP3_Moderate (model 0.950)",
        "acmg_points": 2,
    }
    assert vcep.apply(palb2) is True
    assert palb2["acmg_points"] == 0
    assert "withheld" in palb2["acmg_pp3_bp4"]


# --------------------------------------------------------------------------- 5. Open-licence mode


def test_open_licence_mode_omits_noncommercial_predictors(monkeypatch):
    from test_robustness import BRAF

    seen_params = []

    class FakeVep:
        def __init__(self, *a, **k):
            pass

        def annotate(self, queries, params, progress=None, stage="", source="Ensembl VEP"):
            seen_params.append(dict(params))
            return {(kind, q): {"results": BRAF} for kind, qs in queries.items() for q in set(qs)}

    monkeypatch.setattr(P, "ensembl_release", lambda http, cache, asm, **k: 116)
    monkeypatch.setattr(P, "_match_rate", lambda *a, **k: (1.0, {}))
    monkeypatch.setattr(P, "Vep", FakeVep)
    res = P.predict(
        text="7 140753336 A T",
        options=PredictOptions(
            open_licence=True,
            clinvar=False,
            gnomad_check=False,
            protein_context=False,
            sequences=False,
            cache=False,
        ),
    )
    assert seen_params
    assert "dbNSFP" not in seen_params[0]
    assert "CADD" not in seen_params[0]
    assert "SpliceAI" not in seen_params[0]
    assert seen_params[0]["AlphaMissense"] == 1
    r = res.table.iloc[0]
    assert P.pd.isna(r["revel"])
    assert P.pd.isna(r["cadd_phred"])
    assert P.pd.isna(r["spliceai_max"])
    assert P.pd.isna(r["spliceai_effect"])
    assert P.pd.isna(r["cosmic"])
    assert P.pd.isna(r["sift"])
    assert P.pd.isna(r["sift_score"])
    assert P.pd.isna(r["polyphen"])
    assert P.pd.isna(r["polyphen_score"])
    assert P.pd.isna(r["score_with_frequency"])
    assert r["prediction"] == "Likely damaging"
    assert "open-licence AlphaMissense" in r["prediction_basis"]
    assert "SIFT" not in r["prediction_basis"]
    assert "PolyPhen" not in r["prediction_basis"]
    assert "AlphaMissense" in r["acmg_pp3_bp4"]

    # Run provenance must include CC BY 4.0 / ODbL attributions and record open-licence status
    from missensexplorer.report import run_info

    info_map = dict(zip(run_info(res)["item"], run_info(res)["value"], strict=True))
    assert "CC BY 4.0" in info_map["attribution: AlphaMissense"]
    assert "CC BY 4.0" in info_map["attribution: AlphaFold DB"]
    assert "CC BY 4.0" in info_map["attribution: UniProtKB"]
    assert "ODbL 1.0" in info_map["attribution: cancerhotspots.org"]
    assert "open-licence mode active" in info_map["attribution: third-party terms"]

    # NCBI E-utilities helper attaches tool, email and optional API key
    from missensexplorer import clinvar as cv

    monkeypatch.setenv("MISSENSEXPLORER_NCBI_EMAIL", "test@example.org")
    monkeypatch.setenv("NCBI_API_KEY", "dummy-key")
    nc = cv._ncbi_params({"db": "clinvar"})
    assert nc["tool"] == "missensexplorer"
    assert nc["email"] == "test@example.org"
    assert nc["api_key"] == "dummy-key"

    # BP4 withheld clearly when SpliceAI is omitted in open-licence mode
    text, pts = acmg.computational({"alphamissense": 0.05}, "alphamissense", open_licence=True)
    assert pts == 0
    assert "open-licence mode" in text


# --------------------------------------------------------------------------- 6. 3D AlphaFold structural metrics


def _pdb_line(serial: int, atom: str, resseq: int, x: float, y: float, z: float) -> str:
    return f"ATOM  {serial:5d}  {atom:<3s} ALA A{resseq:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00 95.00           C  "


def test_3d_structure_metrics_burial_and_functional_site_proximity(tmp_path):
    # Residue 50 surrounded by 20 residues within 6 A (buried core), plus Active site at residue 120 4.0 A away in 3D
    lines = [_pdb_line(1, "CB", 50, 0.0, 0.0, 0.0)]
    serial = 2
    for i in range(1, 21):
        resseq = i * 3 if i * 3 != 50 else 99
        lines.append(_pdb_line(serial, "CB", resseq, float((i % 5) - 2), float((i // 5) - 2), 1.5))
        serial += 1
    lines.append(_pdb_line(serial, "CB", 120, 4.0, 0.0, 0.0))  # 70 residues away in 1D, 4.0 A away in 3D
    pdb_text = "\n".join(lines) + "\n"
    uniprot_entry = {
        "features": [
            {"type": "Active site", "start": 120, "end": 120, "description": "Proton acceptor"},
            {"type": "Domain", "start": 1, "end": 200, "description": "Kinase"},
        ]
    }
    m = protein.structure_metrics_at(pdb_text, 50, uniprot_entry)
    assert m["burial_class"] == "buried core"
    assert m["cb_contacts"] >= 18
    assert any("4.0 Å from Active site: Proton acceptor (120)" in s for s in m["nearby_sites_3d"])
    assert m["structural_3d"].startswith("buried core")

    # Fetch + cache test
    calls = []

    def handler(req):
        calls.append(str(req.url))
        return httpx.Response(200, text=pdb_text)

    http = Http()
    http.client = httpx.Client(transport=httpx.MockTransport(handler))
    af = {"P15056": {"available": True, "pdb_url": "https://alphafold.ebi.ac.uk/files/AF-P15056-F1-model_v4.pdb"}}
    with Cache(tmp_path / "c.sqlite") as cache:
        got1 = protein.fetch_alphafold_pdb(http, cache, af)
        got2 = protein.fetch_alphafold_pdb(http, cache, af)
    assert got1["P15056"] == pdb_text
    assert got2["P15056"] == pdb_text
    assert len(calls) == 1  # second call served from cache


# --------------------------------------------------------------------------- 7. MANE Plus Clinical


def test_mane_plus_clinical_recovers_secondary_coding_isoform(monkeypatch):
    # CDKN2A-like locus: intronic on MANE Select (p16INK4a), missense on MANE Plus Clinical (p14ARF), plus extra isoform
    vep_result = [
        {
            "seq_region_name": "9",
            "start": 21994200,
            "end": 21994200,
            "strand": 1,
            "allele_string": "C/T",
            "variant_class": "SNV",
            "transcript_consequences": [
                {
                    "gene_symbol": "CDKN2A",
                    "transcript_id": "ENST00000304494",
                    "mane_select": "NM_000077.5",
                    "canonical": 1,
                    "variant_allele": "T",
                    "consequence_terms": ["intron_variant"],
                    "impact": "MODIFIER",
                },
                {
                    "gene_symbol": "CDKN2A",
                    "transcript_id": "ENST00000579755",
                    "mane_plus_clinical": "NM_058195.4",
                    "variant_allele": "T",
                    "consequence_terms": ["missense_variant"],
                    "impact": "MODERATE",
                    "protein_start": 42,
                    "protein_end": 42,
                    "amino_acids": "R/H",
                    "hgvsc": "ENST00000579755.1:c.125G>A",
                    "hgvsp": "ENSP00000462950.1:p.Arg42His",
                    "alphamissense": {"am_pathogenicity": 0.92, "am_class": "likely_pathogenic"},
                    "revel": 0.88,
                },
                {
                    "gene_symbol": "CDKN2A",
                    "transcript_id": "ENST00000999999",
                    "variant_allele": "T",
                    "consequence_terms": ["missense_variant"],
                    "impact": "MODERATE",
                    "protein_start": 10,
                    "amino_acids": "A/V",
                },
            ],
        }
    ]
    seen_params = []

    class FakeVep:
        def __init__(self, *a, **k):
            pass

        def annotate(self, queries, params, progress=None, stage="", source="Ensembl VEP"):
            seen_params.append(dict(params))
            return {(kind, q): {"results": vep_result} for kind, qs in queries.items() for q in set(qs)}

    monkeypatch.setattr(P, "ensembl_release", lambda http, cache, asm, **k: 116)
    monkeypatch.setattr(P, "_match_rate", lambda *a, **k: (1.0, {}))
    monkeypatch.setattr(P, "Vep", FakeVep)
    res = P.predict(
        text="9 21994200 C T",
        options=PredictOptions(
            mane_plus_clinical=True,
            clinvar=False,
            gnomad_check=False,
            protein_context=False,
            sequences=False,
            cache=False,
        ),
    )
    assert seen_params
    assert "pick_allele_gene" not in seen_params[0]
    # Only MANE Plus Clinical coding row is kept (non-clinical isoform dropped, intronic MANE Select filtered)
    assert len(res.table) == 1
    r = res.table.iloc[0]
    assert r["transcript"] == "ENST00000579755"
    assert r["mane_plus_clinical"] == "NM_058195.4"
    assert r["protein_change"] == "R42H"
    assert r["prediction"] == "Likely damaging"


# --------------------------------------------------------------------------- 8. Germline PVS1, missing-predictor & MNV


def test_germline_pvs1_guidance_and_canonical_splice_frame_check():
    # Exon 2 has 90 bp coding (in-frame, 90/1000 = 9% <= 10% -> PVS1_Moderate); exon 1 has 100 bp (frameshift -> PVS1)
    structure = {"exons": [[1000, 1099], [2000, 2089], [3000, 3809]], "cds": [1000, 3809], "length": 333}
    donor_fs = {"gene": "BRCA1", "intron": "1/2"}
    assert "Very Strong +8" in (acmg.pvs1_guidance(donor_fs, {"splice_donor_variant"}, structure) or "")
    donor_inframe = {"gene": "BRCA1", "intron": "2/2"}
    g_inframe = acmg.pvs1_guidance(donor_inframe, {"splice_donor_variant"}, structure) or ""
    assert "PVS1_Moderate" in g_inframe
    assert "in frame" in g_inframe
    # Last-exon NMD escape > 10% vs <= 10%
    esc_big = {"gene": "TP53", "nmd": "NMD escape likely (last exon)", "protein_length": 400, "protein_position": 300}
    assert "PVS1_Strong" in (acmg.pvs1_guidance(esc_big, {"stop_gained"}) or "")
    esc_small = {**esc_big, "protein_position": 385}
    assert "PVS1_Moderate" in (acmg.pvs1_guidance(esc_small, {"stop_gained"}) or "")
    assert "PVS1_Moderate" in (acmg.pvs1_guidance({"gene": "TP53"}, {"start_lost"}) or "")


def test_missing_predictor_caution_and_single_predictor_warning():
    row = {"acmg_pp3_bp4": "PP3_Strong (model 0.990)", "acmg_points": 4, "alphamissense": 0.99, "revel": None}
    note = acmg.missing_predictor_note(row)
    assert note is not None
    assert "REVEL missing (mean-imputed)" in note
    assert acmg.missing_predictor_note({**row, "revel": 0.95}) is None
    assert acmg.missing_predictor_note({**row, "acmg_points": 1}) is None
    lbl, _, basis = classify({"cadd_phred": 30.0}, {"missense_variant"})
    assert lbl == "Likely damaging (single predictor)"
    assert "low specificity" in basis


def test_same_codon_adjacent_variants_and_split_codon_caution():
    from missensexplorer import residue

    rows = [
        {
            "sample": "S1",
            "gene": "BRAF",
            "transcript": "ENST00000646891",
            "protein_position": 600,
            "chrom": "7",
            "pos": 140753336,
            "ref": "A",
            "alt": "T",
            "hgvsc": "c.1799T>A",
            "notes": None,
        },
        {
            "sample": "S1",
            "gene": "BRAF",
            "transcript": "ENST00000646891",
            "protein_position": 600,
            "chrom": "7",
            "pos": 140753337,
            "ref": "C",
            "alt": "T",
            "hgvsc": "c.1798G>A",
            "notes": None,
        },
        {
            "sample": "S2",
            "gene": "BRAF",
            "transcript": "ENST00000646891",
            "protein_position": 600,
            "chrom": "7",
            "pos": 140753337,
            "ref": "C",
            "alt": "A",
            "hgvsc": "c.1798G>T",
            "notes": None,
        },
    ]
    P._flag_same_codon_variants(rows)
    assert "same codon (c.1798G>A)" in str(rows[0]["notes"])
    assert "same codon (c.1799T>A)" in str(rows[1]["notes"])
    assert rows[2]["notes"] is None  # different sample: not flagged

    # Split-codon exon-boundary caution in residue.evidence when no ClinVar references are found
    txt, pts = residue.evidence({"consequence": "missense_variant,splice_region_variant", "spliceai_max": 0.05}, [])
    assert pts == 0
    assert "split-codon references" in (txt or "")


# --------------------------------------------------------------------------- 9. Somatic OM1 & curated TSG fallback


def test_somatic_om1_and_curated_tsg_fallback():
    roles = onco.combine_roles({}, set(), set())
    assert roles["BRIP1"].role == "LoF"
    assert roles["BRIP1"].source == "curated"
    assert roles["MSH6"].role == "LoF"
    assert roles["SMARCA4"].role == "LoF"
    # Decisive IntOGen or UniProt role is never overridden by curated fallback
    roles_uni = onco.combine_roles({}, suppressors={"MSH6"}, oncogenes=set())
    assert roles_uni["MSH6"].source == "UniProt"

    # OM1 (+2) applies on critical UniProt functional sites when OS3/OM3 do not apply
    hs = [
        {
            "hugoSymbol": "TP53",
            "residue": "R175",
            "type": "single residue",
            "tumorCount": 400,
            "variantAminoAcid": {"H": 350},
            "transcriptId": "ENST00000269305",
        }
    ]
    res_hs, indels = onco.parse_hotspots(hs)
    data = onco.Data(
        residues=res_hs,
        indels=indels,
        roles={"TP53": onco.Role("LoF", "UniProt")},
        hotspots_ok=True,
        roles_ok=True,
    )
    non_hot = {
        "gene": "TP53",
        "protein_change": "C176F",
        "protein_position": 176,
        "ref_aa": "C",
        "alt_aa": "F",
        "transcript": "ENST00000269305.9",
        "canonical": True,
        "key_site": "Zinc finger: C2H2-type (176)",
        "gnomad_af": 0.0,
    }
    a = onco.assess(non_hot, {"missense_variant"}, "damaging", data, [])
    assert "OM1" in [c for c, _ in a.ordered()]
    # Benign computational prediction does not trigger OM1
    b = onco.assess(non_hot, {"missense_variant"}, "benign", data, [])
    assert "OM1" not in [c for c, _ in b.ordered()]
    # Hotspot OS3 blocks OM1 (Horak et al. 2022 Table 1)
    hot = {**non_hot, "protein_change": "R175H", "protein_position": 175, "ref_aa": "R", "alt_aa": "H"}
    c = onco.assess(hot, {"missense_variant"}, "damaging", data, [])
    assert "OS3" in [x for x, _ in c.ordered()]
    assert "OM1" not in [x for x, _ in c.ordered()]
    assert "OM1 not used" in c.evidence()
