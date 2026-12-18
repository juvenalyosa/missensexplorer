"""Tests for the cinematic 3D structural motif viewer (structure3d.py)."""

from __future__ import annotations

import json
import re

from missensexplorer import structure3d


def _make_pdb(residues: list[tuple[int, float, float, float, float]]) -> str:
    """Build a minimal AlphaFold-like PDB with CA atoms and B-factor = pLDDT."""
    lines = []
    for idx, (resi, x, y, z, plddt) in enumerate(residues, start=1):
        lines.append(f"ATOM  {idx:5d}  CA  ALA A{resi:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00{plddt:6.2f}           C  ")
    lines.append("END")
    return "\n".join(lines)


SAMPLE_PDB = _make_pdb(
    [
        (1, 0.0, 0.0, 0.0, 42.0),  # disordered tail (<= 65)
        (2, 3.8, 0.0, 0.0, 64.9),  # boundary <= 65
        (10, 10.0, 0.0, 0.0, 94.5),  # kinase domain
        (11, 13.8, 0.0, 0.0, 96.2),  # mutated residue (high pLDDT)
        (12, 16.5, 2.0, 0.0, 95.0),  # active site (~3.4 Å from res 11)
        (13, 20.0, 0.0, 0.0, 88.4),  # binding site
        (20, 45.0, 0.0, 0.0, 68.5),  # semi-structured motif (> 65)
        (25, 60.0, 0.0, 0.0, 58.0),  # low confidence (<= 65)
    ]
)

SAMPLE_UNIPROT = {
    "accession": "P15056",
    "name": "Serine/threonine-protein kinase B-raf",
    "function": (
        "Protein kinase involved in the transduction of mitogenic signals from the cell membrane to the nucleus."
    ),
    "length": 30,
    "features": [
        {"type": "Region", "start": 1, "end": 5, "description": "Disordered"},
        {"type": "Domain", "start": 10, "end": 15, "description": "Protein kinase"},
        {"type": "Active site", "start": 12, "end": 12, "description": "Proton acceptor"},
        {"type": "Binding site", "start": 10, "end": 10, "description": "ATP"},
        {"type": "Binding site", "start": 13, "end": 13, "description": "ATP"},
        {"type": "Modified residue", "start": 14, "end": 14, "description": "Phosphoserine"},
        {"type": "Cross-link", "start": 15, "end": 15, "description": "Glycyl lysine isopeptide"},
        {"type": "Site", "start": 18, "end": 19, "description": "Breakpoint for translocation"},
        {"type": "Motif", "start": 19, "end": 22, "description": "14-3-3 binding"},
        {
            "type": "Natural variant",
            "start": 11,
            "end": 11,
            "original": "V",
            "alternatives": ["E"],
            "description": "in melanoma",
        },
        {
            "type": "Mutagenesis",
            "start": 12,
            "end": 12,
            "original": "D",
            "alternatives": ["A"],
            "description": "Abolishes kinase activity",
        },
    ],
}


def test_pdb_plddt_stats_filters_strictly_above_65() -> None:
    stats = structure3d.pdb_plddt_stats(SAMPLE_PDB, pos=11)
    assert stats["cutoff"] == 65.0
    assert stats["total"] == 8
    assert stats["high_residues"] == [10, 11, 12, 13, 20]
    assert stats["high_count"] == 5
    assert stats["mut_plddt"] == 96.2
    assert stats["mut_below_cutoff"] is False

    # Boundary residue at 64.9 is below the > 65 cutoff
    low_stats = structure3d.pdb_plddt_stats(SAMPLE_PDB, pos=2)
    assert low_stats["mut_below_cutoff"] is True


def test_extract_structural_motifs_assigns_colors_roles_distances_and_popup_evidence() -> None:
    motifs = structure3d.extract_structural_motifs(SAMPLE_UNIPROT, SAMPLE_PDB, pos=11, lang="es")
    types = [m["type"] for m in motifs]
    assert "Natural variant" not in types
    assert "Mutagenesis" not in types
    assert "Modified residue" not in types
    assert "Cross-link" not in types
    assert "Site" not in types  # Breakpoint excluded
    assert "Region" not in types
    assert set(types) == {"Domain", "Active site", "Binding site", "Motif"}
    # Both single-residue ATP binding sites (10 and 13) are grouped into a single structural pocket
    atp = next(m for m in motifs if m["type"] == "Binding site")
    assert atp["name"] == "ATP"
    assert atp["residues"] == [10, 13]
    assert atp["length"] == 2

    colors = [m["color"] for m in motifs]
    assert len(set(colors)) == len(motifs)
    assert structure3d.MUTATION_COLOR not in colors

    # Domain containing the mutation is sorted first and carries overlapping UniProt variants/mutagenesis
    dom = motifs[0]
    assert dom["type"] == "Domain"
    assert dom["contains_mutation"] is True
    assert dom["distance_angstrom"] == 0.0
    assert dom["length"] == 6
    assert dom["plddt_min"] is not None
    assert dom["plddt_max"] is not None
    assert "mutación cae directamente" in dom["role"]
    assert "residuo 11" in dom["impact_analysis"]
    assert any("V11E: in melanoma" in v for v in dom["variants_in_motif"])
    assert any("D12A: Abolishes kinase activity" in m for m in dom["mutagenesis_in_motif"])

    # Active site at residue 12 is ~3.4 Å from residue 11
    active = next(m for m in motifs if m["type"] == "Active site")
    assert active["is_site"] is True
    assert active["distance_angstrom"] is not None
    assert 3.0 <= active["distance_angstrom"] <= 3.6
    assert "Proton acceptor" in active["role"]
    assert "Contacto 3D inmediato" in active["impact_analysis"]


def test_render_structure_html_defaults_to_plddt_65_ghost_protein_and_motif_popup() -> None:
    page = structure3d.render_structure_html(
        SAMPLE_PDB,
        11,
        "V600E</script>",
        script_src="3Dmol-2.4.2-min.js",
        uniprot_entry=SAMPLE_UNIPROT,
        gene="BRAF",
        af_entry_id="AF-P15056-F1",
        structural_3d_note="núcleo enterrado (22 contactos ≤ 10 Å)",
        lang="es",
        standalone=True,
    )
    assert "V600E</script>" not in page
    assert "V600E<\\/script>" in page

    m = re.search(r"const CFG = (\{.*?\});\n", page)
    assert m is not None
    cfg = json.loads(m.group(1).replace("<\\/", "</"))
    assert cfg["defaultMode"] == "motifs"
    assert cfg["defaultShowAll"] is False
    assert cfg["cutoff"] == 65.0
    assert cfg["ghostColor"] == structure3d.GHOST_COLOR
    assert cfg["stats"]["high_residues"] == [10, 11, 12, 13, 20]
    assert len(cfg["motifs"]) == 4
    assert "mitogenic signals" in cfg["proteinFunction"]

    assert "Mostrar toda la proteína" in page
    assert "Solo pLDDT > 65" in page
    assert 'id="motif-popup"' in page
    assert "openMotifPopup" in page
    assert "setClickable" in page
    assert 'class="panel"' in page


def test_render_structure_html_compact_and_disordered_fallbacks() -> None:
    disordered_pdb = _make_pdb([(1, 0.0, 0.0, 0.0, 45.0), (2, 3.8, 0.0, 0.0, 52.0)])
    page = structure3d.render_structure_html(
        disordered_pdb,
        1,
        "M1V",
        script_src="3Dmol-2.4.2-min.js",
        uniprot_entry=None,
        lang="en",
        standalone=False,
    )
    m = re.search(r"const CFG = (\{.*?\});\n", page)
    assert m is not None
    cfg = json.loads(m.group(1))
    assert cfg["defaultMode"] == "plddt"
    assert cfg["defaultShowAll"] is True
    assert 'class="panel collapsed"' in page
