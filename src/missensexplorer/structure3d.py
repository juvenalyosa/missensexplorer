"""Cinematic 3D structural motif mapping and interactive 3Dmol.js page builder.

Extracts UniProt structural/functional motifs with per-motif 3D distances to the mutated
residue, experimental mutagenesis/variants overlapping each motif, and AlphaFold pLDDT
confidence masks (defaulting to pLDDT > 65 to hide disordered noise). Builds a
self-contained dark-studio 3Dmol.js HTML viewer shared by the Qt desktop 3D window and
the Streamlit web app.
"""

from __future__ import annotations

import html
import json
import math
from typing import Any

from . import protein

DEFAULT_PLDDT_CUTOFF = 65.0

# High-contrast, colorblind-aware palette tuned for dark studio backgrounds.
# Neon magenta (#FF1F8F) is reserved exclusively for the mutated residue.
MOTIF_PALETTE: tuple[str, ...] = (
    "#38BDF8",  # electric sky
    "#F59E0B",  # warm amber
    "#10B981",  # emerald
    "#A78BFA",  # luminous violet
    "#FB7185",  # coral rose
    "#2DD4BF",  # vivid teal
    "#A3E635",  # lime green
    "#FB923C",  # tangerine
    "#818CF8",  # soft indigo
    "#FACC15",  # gold
    "#60A5FA",  # cobalt sky
    "#F472B6",  # orchid pink
)

MUTATION_COLOR = "#FF1F8F"
UNASSIGNED_COLOR = "#64748B"
GHOST_COLOR = "#CBD5E1"
GHOST_SURFACE_COLOR = "#94A3B8"

# UniProt structural and functional motif types shown in the 3D motif view.
# Individual post-translational modifications (Modified residue, Glycosylation, Lipidation,
# Cross-link) and whole-protein topological domains are intentionally excluded so the motif
# list stays focused on true structural domains, motifs, and catalytic/binding pockets.
# layer 1 = broad structural domains/regions (painted first)
# layer 2 = specific sequence/structural motifs (painted over domains)
# layer 3 = catalytic/ligand binding pockets and disulfide bridges (painted on top)
FEATURE_LAYER: dict[str, int] = {
    "Domain": 1,
    "Transmembrane": 1,
    "Intramembrane": 1,
    "Repeat": 1,
    "Coiled coil": 1,
    "Signal": 1,
    "Transit peptide": 1,
    "Propeptide": 1,
    "Region": 1,
    "Zinc finger": 2,
    "DNA binding": 2,
    "Motif": 2,
    "Active site": 3,
    "Binding site": 3,
    "Site": 3,
    "Disulfide bond": 3,
}

# Human-readable type names and concise explanations of what each UniProt feature type does.
_TYPE_INFO_ES: dict[str, tuple[str, str]] = {
    "Active site": (
        "Sitio activo",
        "Residuo directamente implicado en la catálisis enzimática.",
    ),
    "Binding site": (
        "Sitio de unión",
        "Interactúa directamente con un ligando, sustrato, cofactor o ion.",
    ),
    "Site": (
        "Sitio funcional",
        "Posición crítica para la actividad, escisión o regulación proteica.",
    ),
    "Disulfide bond": (
        "Puente disulfuro",
        "Enlace covalente entre cisteínas que estabiliza el plegamiento 3D.",
    ),
    "Modified residue": (
        "Residuo modificado",
        "Sitio de modificación postraduccional (fosforilación, acetilación, etc.).",
    ),
    "Cross-link": (
        "Entrecruzamiento",
        "Enlace covalente estructural o regulador entre residuos.",
    ),
    "Glycosylation": (
        "Glicosilación",
        "Sitio de unión de carbohidratos clave para plegamiento y tráfico.",
    ),
    "Lipidation": (
        "Lipidación",
        "Anclaje lipídico que dirige la localización en membranas.",
    ),
    "Zinc finger": (
        "Dedo de zinc",
        "Motivo coordinado por zinc que media unión a ADN, ARN o proteínas.",
    ),
    "DNA binding": (
        "Unión a ADN",
        "Región que reconoce y se une específicamente al ADN.",
    ),
    "Motif": (
        "Motivo funcional",
        "Secuencia corta conservada con una función biológica específica.",
    ),
    "Domain": (
        "Dominio estructural",
        "Unidad estructural y funcional plegada de forma autónoma.",
    ),
    "Transmembrane": (
        "Hélice transmembrana",
        "Segmento hidrofóbico que atraviesa la bicapa lipídica.",
    ),
    "Intramembrane": (
        "Región intramembrana",
        "Segmento inmerso en la membrana sin atravesarla por completo.",
    ),
    "Topological domain": (
        "Dominio topológico",
        "Región expuesta a un lado específico de la membrana (extracelular o citoplasmático).",
    ),
    "Repeat": (
        "Repetición estructural",
        "Módulo repetido que forma arquitectura de soporte o interacción.",
    ),
    "Coiled coil": (
        "Hélice superenrollada",
        "Motivo helicoidal que media oligomerización e interacciones proteína-proteína.",
    ),
    "Signal": (
        "Péptido señal",
        "Señal N-terminal que dirige la proteína a la vía secretora o membrana.",
    ),
    "Transit peptide": (
        "Péptido de tránsito",
        "Señal que dirige la proteína a un orgánulo (mitocondria, etc.).",
    ),
    "Propeptide": (
        "Propéptido",
        "Segmento escindido durante la maduración o activación proteica.",
    ),
    "Region": (
        "Región funcional",
        "Región de interés biológico o de interacción anotada en UniProt.",
    ),
}

_TYPE_INFO_EN: dict[str, tuple[str, str]] = {
    "Active site": (
        "Active site",
        "Residue directly involved in enzymatic catalysis.",
    ),
    "Binding site": (
        "Binding site",
        "Directly contacts a ligand, substrate, cofactor or ion.",
    ),
    "Site": (
        "Functional site",
        "Critical position for protein activity, cleavage or regulation.",
    ),
    "Disulfide bond": (
        "Disulfide bond",
        "Covalent bridge between cysteines stabilizing the 3D fold.",
    ),
    "Modified residue": (
        "Modified residue",
        "Post-translational modification site (phosphorylation, acetylation, etc.).",
    ),
    "Cross-link": (
        "Cross-link",
        "Covalent structural or regulatory linkage between residues.",
    ),
    "Glycosylation": (
        "Glycosylation",
        "Carbohydrate attachment site important for folding and trafficking.",
    ),
    "Lipidation": (
        "Lipidation",
        "Lipid anchor directing membrane localization.",
    ),
    "Zinc finger": (
        "Zinc finger",
        "Zinc-coordinated motif mediating DNA, RNA or protein binding.",
    ),
    "DNA binding": (
        "DNA binding",
        "Region that specifically recognizes and binds DNA.",
    ),
    "Motif": (
        "Functional motif",
        "Short conserved sequence carrying a specific biological function.",
    ),
    "Domain": (
        "Structural domain",
        "Autonomously folded structural and functional unit.",
    ),
    "Transmembrane": (
        "Transmembrane helix",
        "Hydrophobic segment spanning the lipid bilayer.",
    ),
    "Intramembrane": (
        "Intramembrane region",
        "Segment embedded in the membrane without fully crossing it.",
    ),
    "Topological domain": (
        "Topological domain",
        "Region exposed on one side of the membrane (extracellular or cytoplasmic).",
    ),
    "Repeat": (
        "Structural repeat",
        "Repeated structural module forming a scaffold or interaction interface.",
    ),
    "Coiled coil": (
        "Coiled coil",
        "Helical motif mediating oligomerization and protein-protein interactions.",
    ),
    "Signal": (
        "Signal peptide",
        "N-terminal signal directing the protein to the secretory pathway or membrane.",
    ),
    "Transit peptide": (
        "Transit peptide",
        "Targeting signal directing the protein to an organelle.",
    ),
    "Propeptide": (
        "Propeptide",
        "Segment cleaved during protein maturation or activation.",
    ),
    "Region": (
        "Functional region",
        "Biologically important interaction or regulatory region in UniProt.",
    ),
}


def parse_pdb_ca_and_plddt(pdb_text: str) -> tuple[dict[int, tuple[float, float, float]], dict[int, float]]:
    """Parse CA coordinates and per-residue AlphaFold pLDDT (B-factor) from a PDB string.

    Args:
        pdb_text: Raw PDB file contents (AlphaFold stores pLDDT 0-100 in columns 61-66).

    Returns:
        ``(ca_coords, plddt_by_residue)`` indexed by 1-based residue number.
    """
    ca: dict[int, tuple[float, float, float]] = {}
    plddt: dict[int, float] = {}
    for line in pdb_text.splitlines():
        if not line.startswith("ATOM  ") or len(line) < 66:
            continue
        atom = line[12:16].strip()
        if atom != "CA":
            continue
        alt = line[16]
        if alt not in (" ", "A"):
            continue
        try:
            resi = int(line[22:26])
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
            b = float(line[60:66])
        except ValueError:
            continue
        ca[resi] = (x, y, z)
        plddt[resi] = b
    return ca, plddt


def pdb_plddt_stats(pdb_text: str, pos: int, cutoff: float = DEFAULT_PLDDT_CUTOFF) -> dict[str, Any]:
    """Compute residue counts above/below ``cutoff`` pLDDT and the mutated residue's pLDDT.

    Args:
        pdb_text: Raw AlphaFold PDB text.
        pos: 1-based mutated residue number.
        cutoff: pLDDT threshold (default 65.0; strictly ``> cutoff``).

    Returns:
        Dict with ``total``, ``high_count``, ``cutoff``, ``mut_plddt``, ``mut_below_cutoff``,
        and ``high_residues`` (sorted list of residue numbers with ``pLDDT > cutoff``).
    """
    _, plddt = parse_pdb_ca_and_plddt(pdb_text)
    high = sorted(r for r, b in plddt.items() if b > cutoff)
    mut_b = plddt.get(pos)
    return {
        "total": len(plddt),
        "high_count": len(high),
        "cutoff": cutoff,
        "mut_plddt": round(mut_b, 1) if mut_b is not None else None,
        "mut_below_cutoff": bool(mut_b is not None and mut_b <= cutoff),
        "high_residues": high,
    }


def _motif_role_text(
    ftype: str,
    desc: str,
    *,
    contains_mutation: bool,
    distance: float | None,
    lang: str,
) -> str:
    """Build a concise explanation of what a structural motif does and how it relates to the mutation."""
    table = _TYPE_INFO_ES if lang == "es" else _TYPE_INFO_EN
    _, generic = table.get(ftype, (ftype, ""))
    clean_desc = desc.strip()
    parts: list[str] = []
    if clean_desc and clean_desc.lower() != ftype.lower():
        parts.append(f"{generic[:-1]} ({clean_desc})." if generic.endswith(".") else f"{generic} ({clean_desc}).")
    elif generic:
        parts.append(generic)
    if contains_mutation:
        parts.append(
            "La mutación cae directamente dentro de este motivo."
            if lang == "es"
            else "The mutation falls directly inside this motif."
        )
    elif distance is not None and distance <= 8.0:
        parts.append(
            f"Muy cerca de la mutación en 3D ({distance:.1f} Å): posible efecto alostérico o directo."
            if lang == "es"
            else f"Very close to the mutation in 3D ({distance:.1f} Å): potential direct or allosteric impact."
        )
    elif distance is not None and distance <= 15.0:
        parts.append(
            f"A {distance:.1f} Å en 3D del residuo mutado."
            if lang == "es"
            else f"{distance:.1f} Å in 3D from the mutated residue."
        )
    return " ".join(parts)


def _motif_impact_detail(
    ftype: str,
    start: int,
    end: int,
    pos: int,
    *,
    contains_mutation: bool,
    distance: float | None,
    closest_res: int | None,
    lang: str,
) -> str:
    """Build a detailed mutation-to-motif structural impact note for the motif popup."""
    if contains_mutation:
        if ftype in ("Active site", "Binding site", "Site", "Disulfide bond"):
            return (
                f"Impacto directo de alto riesgo: el residuo mutado ({pos}) forma parte directamente de este "
                "sitio funcional crítico, por lo que el cambio de aminoácido puede abolir o alterar la catálisis, "
                "la unión de ligandos o la estabilidad estructural."
                if lang == "es"
                else f"Direct high-risk impact: the mutated residue ({pos}) is part of this critical functional "
                "site; substituting it can directly disrupt catalysis, ligand binding or structural stability."
            )
        return (
            f"La mutación (residuo {pos}) se localiza dentro de este motivo ({start}–{end}). "
            "Puede perturbar el plegamiento local, las interacciones de superficie o la función de este módulo."
            if lang == "es"
            else f"The mutation (residue {pos}) lies directly inside this motif ({start}–{end}), "
            "where it may perturb local folding, interaction interfaces or module function."
        )
    if distance is not None and closest_res is not None:
        if distance <= 5.0:
            return (
                f"Contacto 3D inmediato: a solo {distance:.1f} Å del residuo {closest_res} de este motivo. "
                "Un cambio de volumen, carga o hidrofobicidad puede perturbar directamente la geometría del sitio."
                if lang == "es"
                else f"Immediate 3D contact: only {distance:.1f} Å from motif residue {closest_res}. "
                "Changes in side-chain volume, charge or polarity can directly distort this site."
            )
        if distance <= 10.0:
            return (
                f"Proximidad espacial estrecha: a {distance:.1f} Å en 3D del residuo {closest_res} de este motivo. "
                "Posible efecto indirecto o alostérico sobre su conformación o afinidad."
                if lang == "es"
                else f"Close 3D proximity: {distance:.1f} Å from motif residue {closest_res}. "
                "May exert an indirect or allosteric effect on its conformation or binding."
            )
        return (
            f"Separación espacial de {distance:.1f} Å (residuo más cercano del motivo: {closest_res}). "
            "A esta distancia un efecto suele ser indirecto (estabilidad global o dinámica alostérica)."
            if lang == "es"
            else f"Spatial distance is {distance:.1f} Å (nearest motif residue: {closest_res}). "
            "At this distance any effect is typically indirect (global stability or allostery)."
        )
    return (
        "No se dispone de coordenadas 3D para medir la distancia exacta a este motivo."
        if lang == "es"
        else "3D coordinates are unavailable to measure the exact distance to this motif."
    )


def _overlapping_annotations(
    features: list[dict[str, Any]],
    start: int,
    end: int,
    *,
    is_disulfide: bool,
    pos: int,
) -> tuple[list[str], list[str]]:
    """Collect up to 6 UniProt natural variants and 6 mutagenesis notes inside ``start..end``."""
    variants: list[tuple[int, str]] = []
    mutagen: list[tuple[int, str]] = []
    for f in features:
        ft = f.get("type")
        if ft not in ("Natural variant", "Mutagenesis"):
            continue
        fs, fe = f.get("start"), f.get("end")
        if not isinstance(fs, int) or not isinstance(fe, int):
            continue
        hit = (fs in (start, end) or fe in (start, end)) if is_disulfide else (fs <= end and fe >= start)
        if not hit:
            continue
        alts = "/".join(f.get("alternatives") or ["?"])
        orig = f.get("original") or ""
        desc = str(f.get("description") or "").strip()
        text = f"{orig}{fs}{alts}: {desc}" if desc else f"{orig}{fs}{alts}"
        dist_seq = abs(fs - pos)
        if ft == "Natural variant":
            variants.append((dist_seq, text))
        else:
            mutagen.append((dist_seq, text))
    variants.sort(key=lambda x: x[0])
    mutagen.sort(key=lambda x: x[0])
    return (
        list(dict.fromkeys(txt for _, txt in variants))[:6],
        list(dict.fromkeys(txt for _, txt in mutagen))[:6],
    )


def _skip_noisy_feature(ftype: str, start: int, end: int, desc: str, prot_len: int) -> bool:
    """Return True for UniProt annotations that are not structural motifs (disordered/giant/breakpoints)."""
    dlow = desc.lower()
    span_len = end - start + 1
    if ftype == "Region":
        if dlow == "disordered":
            return True
        if prot_len and span_len > 0.60 * prot_len:
            return True
        if span_len > 55 and dlow.startswith(("interaction with", "required for interaction")):
            return True
    return ftype == "Site" and "breakpoint" in dlow


def _enclosing_parent_name(start: int, end: int, parents: list[tuple[int, int, str]]) -> str:
    """Return the narrowest structural domain/motif containing ``start..end``, or empty string."""
    hits = [(pe - ps, name) for ps, pe, name in parents if ps <= start and end <= pe]
    if not hits:
        return ""
    hits.sort(key=lambda x: x[0])
    return hits[0][1]


def extract_structural_motifs(
    uniprot_entry: dict[str, Any] | None,
    pdb_text: str,
    pos: int,
    *,
    lang: str = "es",
    cutoff: float = DEFAULT_PLDDT_CUTOFF,
) -> list[dict[str, Any]]:
    """Extract UniProt structural/functional motifs annotated with colors, roles, popups, and 3D distances.

    Individual PTM residues (e.g. phosphorylation sites) are excluded, and multi-residue
    binding pockets reported as separate single-residue ``Binding site`` entries in UniProt
    are grouped into one structural pocket per ligand or enclosing domain.

    Args:
        uniprot_entry: Compact UniProt entry (from :func:`protein.fetch_uniprot`), or None.
        pdb_text: AlphaFold PDB text used to compute per-motif pLDDT and 3D distances.
        pos: 1-based mutated residue number.
        lang: ``"es"`` or ``"en"`` for localized labels and functional explanations.
        cutoff: pLDDT threshold used to mark whether a motif is visible in the default filtered view.

    Returns:
        List of motif dictionaries sorted by clinical relevance (motifs containing the mutation
        first, then nearby functional sites, then domains/motifs by residue start).
    """
    if not uniprot_entry:
        return []
    ca_coords, plddt = parse_pdb_ca_and_plddt(pdb_text)
    cb_coords = protein.parse_pdb_residues(pdb_text)
    target_cb = cb_coords.get(pos) or ca_coords.get(pos)
    type_table = _TYPE_INFO_ES if lang == "es" else _TYPE_INFO_EN
    all_features = list(uniprot_entry.get("features") or [])
    prot_len = int(uniprot_entry.get("length") or len(plddt) or 0)

    parents: list[tuple[int, int, str]] = []
    for f in all_features:
        ft = str(f.get("type") or "")
        s, e = f.get("start"), f.get("end")
        if (
            ft in ("Domain", "Zinc finger", "DNA binding", "Transmembrane")
            and isinstance(s, int)
            and isinstance(e, int)
        ):
            pname = str(f.get("description") or "").strip() or type_table.get(ft, (ft, ""))[0]
            parents.append((s, e, pname))

    grouped_pockets: dict[tuple[str, str, str], set[int]] = {}
    items: list[tuple[str, str, int, int, list[int], bool, int]] = []
    seen_keys: set[tuple[str, int, int, str]] = set()
    for f in all_features:
        ftype = str(f.get("type") or "")
        layer = FEATURE_LAYER.get(ftype)
        if layer is None:
            continue
        start = f.get("start")
        end = f.get("end")
        if not isinstance(start, int) or not isinstance(end, int) or start <= 0 or end < start:
            continue
        desc = str(f.get("description") or "").strip()
        if _skip_noisy_feature(ftype, start, end, desc, prot_len):
            continue
        if ftype == "Binding site":
            parent = _enclosing_parent_name(start, end, parents)
            gkey = (ftype, desc, parent)
            bucket = grouped_pockets.setdefault(gkey, set())
            bucket.update(range(start, end + 1))
            continue
        key = (ftype, start, end, desc)
        if key in seen_keys:
            continue
        seen_keys.add(key)
        is_disulfide = ftype == "Disulfide bond"
        residues = [start, end] if is_disulfide else list(range(start, end + 1))
        items.append((ftype, desc, start, end, residues, is_disulfide, layer))

    for (ftype, desc, parent), res_set in grouped_pockets.items():
        res_sorted = sorted(res_set)
        if desc:
            label_desc = desc
        elif parent:
            label_desc = f"Bolsillo de unión ({parent})" if lang == "es" else f"Binding pocket ({parent})"
        else:
            label_desc = ""
        items.append((ftype, label_desc, res_sorted[0], res_sorted[-1], res_sorted, False, FEATURE_LAYER[ftype]))

    raw: list[dict[str, Any]] = []
    for ftype, desc, start, end, residues, is_disulfide, layer in items:
        is_pocket = ftype == "Binding site" and len(residues) != (end - start + 1)
        is_site = layer == 3 or is_disulfide or len(residues) <= 10
        contains = (pos in residues) if (is_disulfide or is_pocket) else (start <= pos <= end)

        dist: float | None = 0.0 if contains else None
        closest_res: int | None = pos if contains else None
        if not contains and target_cb is not None:
            tx, ty, tz = target_cb
            best_d2 = float("inf")
            best_r: int | None = None
            for r in residues:
                pt = cb_coords.get(r) or ca_coords.get(r)
                if pt is None:
                    continue
                d2 = (pt[0] - tx) ** 2 + (pt[1] - ty) ** 2 + (pt[2] - tz) ** 2
                if d2 < best_d2:
                    best_d2 = d2
                    best_r = r
            if best_r is not None:
                dist = round(math.sqrt(best_d2), 1)
                closest_res = best_r

        b_vals = [plddt[r] for r in residues if r in plddt]
        plddt_mean = round(sum(b_vals) / len(b_vals), 1) if b_vals else None
        plddt_min = round(min(b_vals), 1) if b_vals else None
        plddt_max = round(max(b_vals), 1) if b_vals else None
        has_high_plddt = any(b > cutoff for b in b_vals)

        if is_pocket:
            res_preview = ", ".join(str(r) for r in residues[:6]) + ("…" if len(residues) > 6 else "")
            span_text = f"{len(residues)} res. ({res_preview})"
        elif is_disulfide:
            span_text = f"Cys{start}–Cys{end}"
        else:
            span_text = f"{start}–{end}" if start != end else str(start)

        type_label, type_explanation = type_table.get(ftype, (ftype, ""))
        display_name = desc or type_label
        closest_ca = ca_coords.get(closest_res) if closest_res is not None else None
        mid_res = residues[len(residues) // 2]
        anchor_ca = ca_coords.get(mid_res) or closest_ca
        variants_in, mutagen_in = _overlapping_annotations(all_features, start, end, is_disulfide=is_disulfide, pos=pos)

        raw.append(
            {
                "type": ftype,
                "type_label": type_label,
                "type_explanation": type_explanation,
                "name": display_name,
                "description": desc,
                "start": start,
                "end": end,
                "length": len(residues),
                "span": span_text,
                "residues": residues if (is_disulfide or is_pocket or len(residues) <= 25) else None,
                "is_disulfide": is_disulfide,
                "is_site": is_site,
                "layer": layer,
                "contains_mutation": contains,
                "distance_angstrom": dist,
                "closest_residue": closest_res,
                "closest_ca": list(closest_ca) if closest_ca is not None else None,
                "anchor_ca": list(anchor_ca) if anchor_ca is not None else None,
                "plddt_mean": plddt_mean,
                "plddt_min": plddt_min,
                "plddt_max": plddt_max,
                "visible_high_plddt": has_high_plddt or contains,
                "role": _motif_role_text(
                    ftype,
                    desc,
                    contains_mutation=contains,
                    distance=dist,
                    lang=lang,
                ),
                "impact_analysis": _motif_impact_detail(
                    ftype,
                    start,
                    end,
                    pos,
                    contains_mutation=contains,
                    distance=dist,
                    closest_res=closest_res,
                    lang=lang,
                ),
                "variants_in_motif": variants_in,
                "mutagenesis_in_motif": mutagen_in,
            }
        )

    # Sort for legend presentation: mutation-overlapping first, then near sites, then structured domains, then start.
    raw.sort(
        key=lambda m: (
            0 if m["contains_mutation"] else 1,
            0 if (m["is_site"] and m["distance_angstrom"] is not None and m["distance_angstrom"] <= 10.0) else 1,
            0 if m["visible_high_plddt"] else 1,
            -m["layer"] if m["contains_mutation"] else m["layer"],
            m["distance_angstrom"] if m["distance_angstrom"] is not None else 9999.0,
            m["start"],
        )
    )

    # Assign distinct colors in palette order so every motif gets its own visual identity.
    for idx, m in enumerate(raw):
        m["id"] = idx
        m["color"] = MOTIF_PALETTE[idx % len(MOTIF_PALETTE)]

    return raw


def _js(value: object) -> str:
    """Serialize JSON safely for inline ``<script>`` tags (preventing ``</script>`` breaks)."""
    return json.dumps(value, ensure_ascii=False).replace("</", "<\\/")


def _ui_strings(lang: str, cutoff: float) -> dict[str, str]:
    """Localized HUD and popup labels for the 3D studio HTML page."""
    c_str = f"{cutoff:g}"
    if lang == "es":
        return {
            "mode_motifs": "Motivos estructurales",
            "mode_plddt": "Confianza pLDDT",
            "filter_high": f"Solo pLDDT > {c_str}",
            "filter_all": "Mostrar toda la proteína",
            "showing_high": f"Mostrando solo estructura confiable (pLDDT > {c_str})",
            "showing_all": "Mostrando proteína completa (incluye regiones desordenadas)",
            "btn_focus": "Enfocar mutación",
            "btn_reset": "Vista completa",
            "btn_spin": "Rotar",
            "btn_surface": "Superficie",
            "btn_contacts": "Contactos 3D",
            "btn_png": "Guardar PNG",
            "btn_legend": "Motivos",
            "btn_show_all_motifs": "Ver todos",
            "panel_title": "Motivos estructurales",
            "panel_subtitle": (
                "Haz clic en un motivo (aquí o en el 3D) para ver su ficha completa sobre la proteína difuminada."
            ),
            "mut_here": "MUTACIÓN AQUÍ",
            "near_tag": "a {d} Å",
            "low_badge": f"pLDDT ≤ {c_str}",
            "no_motifs": (
                "UniProt no reporta dominios ni motivos estructurales para esta proteína; "
                "se muestra coloreada por confianza AlphaFold (pLDDT)."
            ),
            "all_disordered": (
                f"Ningún residuo supera pLDDT > {c_str} en este modelo; se muestra la proteína completa."
            ),
            "mut_low_note": (
                f"El residuo mutado tiene pLDDT {{b}} (≤ {c_str}): se mantiene visible junto a su vecindario inmediato."
            ),
            "unassigned": "Esqueleto sin motivo anotado",
            "residue": "Residuo",
            "mutation_label": "Mutación",
            "impact_title": "Impacto estructural",
            "impact_inside": "La mutación se sitúa dentro de: {names}.",
            "impact_near": "Sitio funcional más cercano en 3D: {name} ({d} Å).",
            "impact_outside": "No coincide directamente con un motivo anotado de UniProt.",
            "residues_count": f"{{hi}} / {{tot}} aa (pLDDT > {c_str})",
            "hover_hint": "Pasa el cursor o haz clic sobre cualquier motivo en la proteína para ver su ficha",
            "popup_what": "Qué hace este motivo",
            "popup_uniprot_desc": "Anotación UniProt",
            "popup_relation": "Relación con la mutación",
            "popup_plddt": "Confianza AlphaFold (pLDDT)",
            "popup_mutagenesis": "Mutagénesis experimental en este motivo (UniProt)",
            "popup_variants": "Variantes naturales en este motivo (UniProt)",
            "popup_prot_func": "Función general de la proteína (UniProt)",
            "popup_zoom_motif": "Acercar a este motivo",
            "popup_zoom_context": "Ver en toda la proteína",
            "popup_close": "Cerrar",
            "popup_span": "Residuos {span} ({n} aa)",
            "popup_plddt_vals": "Media {mean} · mín. {min} · máx. {max}",
        }
    return {
        "mode_motifs": "Structural motifs",
        "mode_plddt": "pLDDT confidence",
        "filter_high": f"Only pLDDT > {c_str}",
        "filter_all": "Show full protein",
        "showing_high": f"Showing high-confidence structure only (pLDDT > {c_str})",
        "showing_all": "Showing full protein (including disordered regions)",
        "btn_focus": "Focus mutation",
        "btn_reset": "Full view",
        "btn_spin": "Spin",
        "btn_surface": "Surface",
        "btn_contacts": "3D contacts",
        "btn_png": "Save PNG",
        "btn_legend": "Motifs",
        "btn_show_all_motifs": "Show all",
        "panel_title": "Structural motifs",
        "panel_subtitle": "Click any motif (here or on the 3D model) to open its full popup over the faded protein.",
        "mut_here": "MUTATION HERE",
        "near_tag": "{d} Å away",
        "low_badge": f"pLDDT ≤ {c_str}",
        "no_motifs": (
            "UniProt reports no structural domains or motifs for this protein; "
            "displaying AlphaFold confidence (pLDDT) colouring."
        ),
        "all_disordered": (f"No residues exceed pLDDT > {c_str} in this model; displaying the full protein."),
        "mut_low_note": (
            f"Mutated residue has pLDDT {{b}} (≤ {c_str}): kept visible with its immediate local backbone."
        ),
        "unassigned": "Unannotated backbone",
        "residue": "Residue",
        "mutation_label": "Mutation",
        "impact_title": "Structural impact",
        "impact_inside": "Mutation lies inside: {names}.",
        "impact_near": "Closest functional site in 3D: {name} ({d} Å).",
        "impact_outside": "Does not directly overlap an annotated UniProt motif.",
        "residues_count": f"{{hi}} / {{tot}} aa (pLDDT > {c_str})",
        "hover_hint": "Hover or click any motif on the structure to inspect its full details",
        "popup_what": "What this motif does",
        "popup_uniprot_desc": "UniProt annotation",
        "popup_relation": "Relationship to the mutation",
        "popup_plddt": "AlphaFold confidence (pLDDT)",
        "popup_mutagenesis": "Experimental mutagenesis in this motif (UniProt)",
        "popup_variants": "Natural variants in this motif (UniProt)",
        "popup_prot_func": "General protein function (UniProt)",
        "popup_zoom_motif": "Zoom to motif",
        "popup_zoom_context": "View in whole protein",
        "popup_close": "Close",
        "popup_span": "Residues {span} ({n} aa)",
        "popup_plddt_vals": "Mean {mean} · min {min} · max {max}",
    }


def render_structure_html(
    pdb: str,
    pos: int,
    label_text: str,
    *,
    script_src: str,
    uniprot_entry: dict[str, Any] | None = None,
    gene: str = "",
    af_entry_id: str = "",
    structural_3d_note: str = "",
    lang: str = "es",
    standalone: bool = True,
    plddt_cutoff: float = DEFAULT_PLDDT_CUTOFF,
) -> str:
    """Build a self-contained cinematic 3Dmol.js HTML page with motif colouring and pLDDT > 65 filter.

    Args:
        pdb: Raw AlphaFold PDB text.
        pos: 1-based mutated residue number.
        label_text: Short label for the mutation (e.g. ``"V600E"``).
        script_src: Relative filename (e.g. ``"3Dmol-2.4.2-min.js"``) or CDN URL for 3Dmol.js.
        uniprot_entry: Compact UniProt entry with structural/functional features, or None.
        gene: Gene symbol shown in the studio header (optional).
        af_entry_id: AlphaFold DB entry id (e.g. ``"AF-P15056-F1"``) shown in the header.
        structural_3d_note: Pre-computed burial/proximity summary (optional).
        lang: ``"es"`` or ``"en"``.
        standalone: When True, the interactive motif sidebar starts expanded; when False, it
            starts collapsed with a quick toggle button.
        plddt_cutoff: Minimum pLDDT shown by default (default 65.0).

    Returns:
        Complete HTML document ready to load into ``QWebEngineView`` or ``st.iframe``.
    """
    ui = _ui_strings(lang, plddt_cutoff)
    stats = pdb_plddt_stats(pdb, pos, cutoff=plddt_cutoff)
    motifs = extract_structural_motifs(uniprot_entry, pdb, pos, lang=lang, cutoff=plddt_cutoff)
    ca_coords, _ = parse_pdb_ca_and_plddt(pdb)
    mut_ca = list(ca_coords[pos]) if pos in ca_coords else None

    prot_name = str((uniprot_entry or {}).get("name") or "")
    prot_function = str((uniprot_entry or {}).get("function") or "")
    title_main = f"{gene} · {label_text}" if gene else label_text
    subtitle_parts = [p for p in (prot_name, af_entry_id) if p]
    subtitle = " · ".join(subtitle_parts)

    inside_names = [m["name"] for m in motifs if m["contains_mutation"]]
    near_sites = [
        m
        for m in motifs
        if (not m["contains_mutation"])
        and m["is_site"]
        and m["distance_angstrom"] is not None
        and m["distance_angstrom"] <= 10.0
    ]
    impact_lines: list[str] = []
    if inside_names:
        impact_lines.append(ui["impact_inside"].format(names=", ".join(dict.fromkeys(inside_names[:3]))))
    else:
        impact_lines.append(ui["impact_outside"])
    if near_sites:
        nearest = near_sites[0]
        impact_lines.append(ui["impact_near"].format(name=nearest["name"], d=f"{nearest['distance_angstrom']:.1f}"))
    if structural_3d_note:
        impact_lines.append(structural_3d_note)

    default_mode = "motifs" if motifs else "plddt"
    default_show_all = stats["high_count"] == 0
    png_name = f"{(gene or 'protein')}_{label_text}_3D.png".replace(" ", "_").replace("/", "-")

    payload = {
        "pos": pos,
        "label": label_text,
        "mutCa": mut_ca,
        "cutoff": plddt_cutoff,
        "stats": stats,
        "motifs": motifs,
        "proteinFunction": prot_function,
        "defaultMode": default_mode,
        "defaultShowAll": default_show_all,
        "standalone": standalone,
        "pngName": png_name,
        "mutColor": MUTATION_COLOR,
        "unassignedColor": UNASSIGNED_COLOR,
        "ghostColor": GHOST_COLOR,
        "ghostSurfaceColor": GHOST_SURFACE_COLOR,
        "ui": ui,
        "impactLines": impact_lines,
    }

    panel_class = "panel" if standalone else "panel collapsed"
    return f"""<!doctype html>
<html lang="{html.escape(lang)}">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{html.escape(title_main)} — MissensExplorer 3D</title>
<style>
  :root {{
    --bg-deep: #070B14;
    --bg-mid: #0F172A;
    --glass: rgba(11, 18, 34, 0.84);
    --glass-strong: rgba(13, 21, 39, 0.94);
    --border: rgba(148, 163, 184, 0.18);
    --ink: #F1F5F9;
    --muted: #94A3B8;
    --accent: #FF1F8F;
    --cyan: #38BDF8;
  }}
  * {{ box-sizing: border-box; }}
  html, body {{
    margin: 0;
    height: 100%;
    overflow: hidden;
    background: radial-gradient(circle at 42% 45%, #16233E 0%, #0B1222 52%, #060911 100%);
    color: var(--ink);
    font-family: -apple-system, BlinkMacSystemFont, "SF Pro Display", "Inter", "Segoe UI", Roboto, sans-serif;
    -webkit-font-smoothing: antialiased;
  }}
  #stage {{
    position: relative;
    width: 100%;
    height: 100%;
    display: flex;
  }}
  #viewport-wrap {{
    position: relative;
    flex: 1 1 auto;
    min-width: 0;
    height: 100%;
  }}
  #mol {{
    position: absolute;
    inset: 0;
    width: 100%;
    height: 100%;
  }}
  .hud-top {{
    position: absolute;
    top: 14px;
    left: 14px;
    right: 14px;
    display: flex;
    align-items: flex-start;
    justify-content: space-between;
    gap: 10px;
    pointer-events: none;
    z-index: 20;
    flex-wrap: wrap;
  }}
  .hud-card {{
    pointer-events: auto;
    background: var(--glass);
    backdrop-filter: blur(14px);
    -webkit-backdrop-filter: blur(14px);
    border: 1px solid var(--border);
    border-radius: 14px;
    box-shadow: 0 12px 32px rgba(0, 0, 0, 0.42);
  }}
  .title-card {{
    padding: 10px 14px;
    max-width: 440px;
  }}
  .title-row {{
    display: flex;
    align-items: center;
    gap: 8px;
  }}
  .mut-dot {{
    width: 10px;
    height: 10px;
    border-radius: 50%;
    background: var(--accent);
    box-shadow: 0 0 12px var(--accent);
    flex: 0 0 auto;
  }}
  .title-main {{
    font-size: 15px;
    font-weight: 700;
    letter-spacing: -0.01em;
    color: #FFFFFF;
  }}
  .title-sub {{
    margin-top: 2px;
    font-size: 11.5px;
    color: var(--muted);
    white-space: nowrap;
    overflow: hidden;
    text-overflow: ellipsis;
  }}
  .pill-bar {{
    display: flex;
    align-items: center;
    gap: 6px;
    padding: 6px;
    flex-wrap: wrap;
  }}
  button.hud-btn {{
    appearance: none;
    border: 1px solid rgba(148, 163, 184, 0.22);
    background: rgba(30, 41, 59, 0.72);
    color: #E2E8F0;
    font-size: 12px;
    font-weight: 600;
    padding: 7px 12px;
    border-radius: 9px;
    cursor: pointer;
    display: inline-flex;
    align-items: center;
    gap: 6px;
    transition: all 0.16s ease;
    white-space: nowrap;
  }}
  button.hud-btn:hover {{
    background: rgba(51, 65, 85, 0.92);
    border-color: rgba(148, 163, 184, 0.42);
    transform: translateY(-1px);
  }}
  button.hud-btn.active {{
    background: linear-gradient(135deg, rgba(56, 189, 248, 0.28), rgba(16, 185, 129, 0.22));
    border-color: var(--cyan);
    color: #FFFFFF;
    box-shadow: 0 0 16px rgba(56, 189, 248, 0.22);
  }}
  button.hud-btn.primary-toggle {{
    background: linear-gradient(135deg, #0284C7, #0D9488);
    border-color: rgba(125, 211, 252, 0.55);
    color: #FFFFFF;
    box-shadow: 0 4px 16px rgba(2, 132, 199, 0.35);
  }}
  button.hud-btn.primary-toggle:hover {{
    filter: brightness(1.1);
  }}
  button.hud-btn.primary-toggle.all-on {{
    background: linear-gradient(135deg, #475569, #334155);
    border-color: rgba(148, 163, 184, 0.45);
    box-shadow: none;
  }}
  .count-chip {{
    font-size: 11px;
    font-weight: 600;
    color: #BAE6FD;
    background: rgba(14, 165, 233, 0.16);
    border: 1px solid rgba(56, 189, 248, 0.3);
    padding: 3px 8px;
    border-radius: 999px;
  }}
  .hud-bottom {{
    position: absolute;
    left: 14px;
    right: 14px;
    bottom: 14px;
    display: flex;
    align-items: flex-end;
    justify-content: space-between;
    gap: 10px;
    pointer-events: none;
    z-index: 20;
    flex-wrap: wrap;
  }}
  .hover-pill {{
    padding: 8px 13px;
    font-size: 12px;
    color: #CBD5E1;
    max-width: 520px;
    line-height: 1.35;
  }}
  .hover-pill b {{ color: #FFFFFF; }}
  .hover-swatch {{
    display: inline-block;
    width: 9px;
    height: 9px;
    border-radius: 3px;
    margin-right: 6px;
    vertical-align: middle;
  }}
  /* Motif Detail Popup (opens on motif click without blocking the faded 3D protein) */
  #motif-popup {{
    position: absolute;
    left: 16px;
    top: 86px;
    bottom: 72px;
    width: 345px;
    max-width: calc(100% - 32px);
    max-height: 620px;
    display: none;
    flex-direction: column;
    background: rgba(10, 16, 30, 0.94);
    backdrop-filter: blur(20px);
    -webkit-backdrop-filter: blur(20px);
    border: 1.5px solid var(--pm, #38BDF8);
    border-radius: 16px;
    box-shadow: 0 24px 64px rgba(0, 0, 0, 0.65), 0 0 28px rgba(56, 189, 248, 0.16);
    z-index: 40;
    overflow: hidden;
    animation: popIn 0.18s ease-out;
  }}
  #motif-popup.open {{
    display: flex;
  }}
  @keyframes popIn {{
    from {{ opacity: 0; transform: translateY(10px) scale(0.98); }}
    to {{ opacity: 1; transform: translateY(0) scale(1); }}
  }}
  .pop-head {{
    padding: 15px 16px 12px 16px;
    border-bottom: 1px solid var(--border);
    background: linear-gradient(135deg, rgba(255, 255, 255, 0.05), rgba(255, 255, 255, 0.01));
    display: flex;
    align-items: flex-start;
    justify-content: space-between;
    gap: 10px;
  }}
  .pop-title-row {{
    display: flex;
    align-items: center;
    gap: 8px;
    flex-wrap: wrap;
  }}
  .pop-swatch {{
    width: 13px;
    height: 13px;
    border-radius: 4px;
    background: var(--pm, #38BDF8);
    box-shadow: 0 0 12px var(--pm, #38BDF8);
    flex: 0 0 auto;
  }}
  .pop-title {{
    font-size: 16px;
    font-weight: 700;
    color: #FFFFFF;
    line-height: 1.25;
  }}
  .pop-sub {{
    margin-top: 4px;
    font-size: 12px;
    color: var(--muted);
  }}
  .pop-close {{
    appearance: none;
    border: 1px solid rgba(148, 163, 184, 0.25);
    background: rgba(30, 41, 59, 0.7);
    color: #E2E8F0;
    width: 28px;
    height: 28px;
    border-radius: 8px;
    cursor: pointer;
    font-size: 14px;
    line-height: 1;
    flex: 0 0 auto;
  }}
  .pop-close:hover {{
    background: rgba(239, 68, 68, 0.28);
    border-color: rgba(248, 113, 113, 0.6);
    color: #FFFFFF;
  }}
  .pop-body {{
    flex: 1 1 auto;
    overflow-y: auto;
    padding: 14px 16px;
    display: flex;
    flex-direction: column;
    gap: 12px;
  }}
  .pop-body::-webkit-scrollbar {{ width: 6px; }}
  .pop-body::-webkit-scrollbar-thumb {{ background: rgba(148, 163, 184, 0.28); border-radius: 3px; }}
  .pop-sec {{
    background: rgba(30, 41, 59, 0.48);
    border: 1px solid rgba(148, 163, 184, 0.14);
    border-radius: 11px;
    padding: 10px 12px;
  }}
  .pop-sec.highlight {{
    background: linear-gradient(135deg, rgba(255, 31, 143, 0.15), rgba(56, 189, 248, 0.08));
    border-color: rgba(255, 31, 143, 0.36);
  }}
  .pop-sec-h {{
    font-size: 10.5px;
    font-weight: 700;
    text-transform: uppercase;
    letter-spacing: 0.06em;
    color: #93C5FD;
    margin-bottom: 5px;
  }}
  .pop-sec.highlight .pop-sec-h {{ color: #F9A8D4; }}
  .pop-sec p {{
    margin: 0;
    font-size: 12.5px;
    line-height: 1.48;
    color: #E2E8F0;
  }}
  .pop-sec ul {{
    margin: 4px 0 0 0;
    padding-left: 16px;
    font-size: 11.8px;
    line-height: 1.45;
    color: #CBD5E1;
  }}
  .pop-sec li {{ margin-bottom: 4px; }}
  .plddt-meter {{
    margin-top: 6px;
    height: 7px;
    border-radius: 999px;
    background: rgba(148, 163, 184, 0.2);
    overflow: hidden;
  }}
  .plddt-fill {{
    height: 100%;
    border-radius: 999px;
    background: linear-gradient(90deg, #FACC15, #38BDF8, #0EA5E9);
  }}
  .pop-foot {{
    padding: 10px 14px;
    border-top: 1px solid var(--border);
    display: flex;
    align-items: center;
    gap: 8px;
    flex-wrap: wrap;
    background: rgba(7, 11, 20, 0.55);
  }}
  /* Right-hand Motif Legend Sidebar */
  .panel {{
    width: 345px;
    max-width: 40vw;
    height: 100%;
    background: var(--glass-strong);
    backdrop-filter: blur(18px);
    -webkit-backdrop-filter: blur(18px);
    border-left: 1px solid var(--border);
    display: flex;
    flex-direction: column;
    z-index: 25;
    transition: width 0.22s ease, opacity 0.2s ease;
    overflow: hidden;
  }}
  .panel.collapsed {{
    width: 0;
    border-left: none;
    opacity: 0;
    pointer-events: none;
  }}
  .panel-head {{
    padding: 16px 16px 12px 16px;
    border-bottom: 1px solid var(--border);
    display: flex;
    align-items: flex-start;
    justify-content: space-between;
    gap: 8px;
  }}
  .panel-title {{
    font-size: 14px;
    font-weight: 700;
    color: #FFFFFF;
    letter-spacing: -0.01em;
  }}
  .panel-sub {{
    margin-top: 3px;
    font-size: 11.5px;
    color: var(--muted);
    line-height: 1.35;
  }}
  .impact-box {{
    margin: 12px 14px 4px 14px;
    padding: 11px 12px;
    border-radius: 12px;
    background: linear-gradient(135deg, rgba(255, 31, 143, 0.14), rgba(56, 189, 248, 0.08));
    border: 1px solid rgba(255, 31, 143, 0.34);
    font-size: 12px;
    line-height: 1.45;
  }}
  .impact-box .impact-h {{
    font-size: 11px;
    font-weight: 700;
    text-transform: uppercase;
    letter-spacing: 0.06em;
    color: #F9A8D4;
    margin-bottom: 4px;
  }}
  .impact-box p {{
    margin: 3px 0;
    color: #E2E8F0;
  }}
  .notice-box {{
    margin: 8px 14px 2px 14px;
    padding: 8px 10px;
    border-radius: 10px;
    background: rgba(245, 158, 11, 0.12);
    border: 1px solid rgba(245, 158, 11, 0.35);
    color: #FDE68A;
    font-size: 11.5px;
    line-height: 1.35;
  }}
  .motif-list {{
    flex: 1 1 auto;
    overflow-y: auto;
    padding: 10px 14px 18px 14px;
    display: flex;
    flex-direction: column;
    gap: 8px;
  }}
  .motif-list::-webkit-scrollbar {{ width: 6px; }}
  .motif-list::-webkit-scrollbar-thumb {{ background: rgba(148, 163, 184, 0.25); border-radius: 3px; }}
  .motif-card {{
    position: relative;
    padding: 10px 12px 10px 14px;
    border-radius: 11px;
    background: rgba(30, 41, 59, 0.52);
    border: 1px solid rgba(148, 163, 184, 0.14);
    cursor: pointer;
    transition: all 0.16s ease;
    overflow: hidden;
  }}
  .motif-card::before {{
    content: "";
    position: absolute;
    left: 0;
    top: 0;
    bottom: 0;
    width: 4px;
    background: var(--mc, #38BDF8);
  }}
  .motif-card:hover {{
    background: rgba(51, 65, 85, 0.72);
    border-color: rgba(148, 163, 184, 0.35);
    transform: translateX(-2px);
  }}
  .motif-card.selected {{
    background: rgba(30, 41, 59, 0.95);
    border-color: var(--mc, #38BDF8);
    box-shadow: 0 0 0 1px var(--mc, #38BDF8), 0 8px 22px rgba(0, 0, 0, 0.35);
  }}
  .motif-card.dimmed {{
    opacity: 0.58;
  }}
  .mc-top {{
    display: flex;
    align-items: center;
    justify-content: space-between;
    gap: 6px;
    flex-wrap: wrap;
  }}
  .mc-name {{
    font-size: 12.5px;
    font-weight: 700;
    color: #F8FAFC;
    display: inline-flex;
    align-items: center;
    gap: 6px;
  }}
  .mc-swatch {{
    width: 10px;
    height: 10px;
    border-radius: 3px;
    background: var(--mc, #38BDF8);
    box-shadow: 0 0 8px var(--mc, #38BDF8);
    flex: 0 0 auto;
  }}
  .mc-meta {{
    margin-top: 3px;
    font-size: 11px;
    color: var(--muted);
    display: flex;
    align-items: center;
    gap: 6px;
    flex-wrap: wrap;
  }}
  .mc-role {{
    margin-top: 5px;
    font-size: 11.5px;
    color: #CBD5E1;
    line-height: 1.38;
  }}
  .badge {{
    font-size: 10px;
    font-weight: 700;
    padding: 2px 7px;
    border-radius: 999px;
    letter-spacing: 0.03em;
  }}
  .badge-mut {{
    background: rgba(255, 31, 143, 0.22);
    color: #F9A8D4;
    border: 1px solid rgba(255, 31, 143, 0.55);
  }}
  .badge-near {{
    background: rgba(56, 189, 248, 0.18);
    color: #7DD3FC;
    border: 1px solid rgba(56, 189, 248, 0.45);
  }}
  .badge-low {{
    background: rgba(148, 163, 184, 0.14);
    color: #94A3B8;
    border: 1px solid rgba(148, 163, 184, 0.28);
  }}
  .plddt-bar {{
    padding: 10px 14px;
    border-top: 1px solid var(--border);
    font-size: 11px;
    color: var(--muted);
    display: flex;
    align-items: center;
    gap: 8px;
    flex-wrap: wrap;
  }}
  .plddt-bar i {{
    display: inline-block;
    width: 9px;
    height: 9px;
    border-radius: 2px;
    margin-right: 3px;
    vertical-align: -1px;
  }}
</style>
<script src="{html.escape(script_src)}"></script>
</head>
<body>
<div id="stage">
  <div id="viewport-wrap">
    <div id="mol"></div>

    <div class="hud-top">
      <div class="hud-card title-card">
        <div class="title-row">
          <span class="mut-dot"></span>
          <span class="title-main">{html.escape(title_main)}</span>
          <span class="count-chip" id="count-chip"></span>
        </div>
        <div class="title-sub">{html.escape(subtitle)}</div>
      </div>

      <div class="hud-card pill-bar">
        <button id="btn-plddt-toggle" class="hud-btn primary-toggle" type="button"></button>
        <button id="btn-mode-motifs" class="hud-btn" type="button">{html.escape(ui["mode_motifs"])}</button>
        <button id="btn-mode-plddt" class="hud-btn" type="button">{html.escape(ui["mode_plddt"])}</button>
        <button id="btn-panel-toggle" class="hud-btn" type="button">{html.escape(ui["btn_legend"])}</button>
      </div>
    </div>

    <div id="motif-popup" role="dialog" aria-modal="false">
      <div class="pop-head">
        <div>
          <div class="pop-title-row">
            <span class="pop-swatch"></span>
            <span class="pop-title" id="pop-title"></span>
            <span id="pop-badge"></span>
          </div>
          <div class="pop-sub" id="pop-sub"></div>
        </div>
        <button id="pop-close-x" class="pop-close" type="button" title="{html.escape(ui["popup_close"])}">✕</button>
      </div>
      <div class="pop-body" id="pop-body"></div>
      <div class="pop-foot">
        <button id="pop-btn-zoom" class="hud-btn active" type="button">◎ {html.escape(ui["popup_zoom_motif"])}</button>
        <button id="pop-btn-context" class="hud-btn" type="button">⤢ {html.escape(ui["popup_zoom_context"])}</button>
        <button id="pop-btn-close" class="hud-btn" type="button">{html.escape(ui["popup_close"])}</button>
      </div>
    </div>

    <div class="hud-bottom">
      <div class="hud-card hover-pill" id="hover-pill">{html.escape(ui["hover_hint"])}</div>
      <div class="hud-card pill-bar">
        <button id="btn-focus" class="hud-btn" type="button">◎ {html.escape(ui["btn_focus"])}</button>
        <button id="btn-reset" class="hud-btn" type="button">⤢ {html.escape(ui["btn_reset"])}</button>
        <button id="btn-contacts" class="hud-btn active" type="button">⋯ {html.escape(ui["btn_contacts"])}</button>
        <button id="btn-surface" class="hud-btn" type="button">◌ {html.escape(ui["btn_surface"])}</button>
        <button id="btn-spin" class="hud-btn" type="button">↻ {html.escape(ui["btn_spin"])}</button>
        <button id="btn-png" class="hud-btn" type="button">⬇ {html.escape(ui["btn_png"])}</button>
      </div>
    </div>
  </div>

  <aside id="motif-panel" class="{panel_class}">
    <div class="panel-head">
      <div>
        <div class="panel-title">{html.escape(ui["panel_title"])}</div>
        <div class="panel-sub">{html.escape(ui["panel_subtitle"])}</div>
      </div>
      <button id="btn-clear-motif" class="hud-btn" style="display:none;padding:4px 9px;font-size:11px" type="button">
        {html.escape(ui["btn_show_all_motifs"])}
      </button>
    </div>
    <div id="impact-box" class="impact-box"></div>
    <div id="notice-area"></div>
    <div id="motif-list" class="motif-list"></div>
    <div class="plddt-bar">
      <span><i style="background:{MUTATION_COLOR};border-radius:50%"></i>{html.escape(ui["mutation_label"])}</span>
      <span><i style="background:{UNASSIGNED_COLOR}"></i>{html.escape(ui["unassigned"])}</span>
    </div>
  </aside>
</div>

<script>
(() => {{
  const CFG = {_js(payload)};
  const PDB = {_js(pdb)};
  const UI = CFG.ui;

  const state = {{
    showAll: CFG.defaultShowAll,
    colorMode: CFG.defaultMode,
    showSurface: false,
    showContacts: true,
    spinning: false,
    selectedMotifId: null,
  }};

  const viewer = $3Dmol.createViewer(document.getElementById("mol"), {{
    backgroundColor: "#0B1222",
    backgroundAlpha: 1,
    antialias: true,
  }});
  // Two independent models ensure WebGL renders translucent grey protein context (ghostModel)
  // with zero opacity bleed onto the 100% opaque highlighted motif and mutation (mainModel).
  const mainModel = viewer.addModel(PDB, "pdb");
  viewer.addModel(PDB, "pdb");
  viewer.setStyle({{model: 1}}, {{}});

  // Pre-index residue -> highest-priority motif for instant O(1) coloring, hover and click popups.
  const residueMotif = new Map();
  const orderedByLayer = [...CFG.motifs].sort((a, b) => a.layer - b.layer);
  for (const m of orderedByLayer) {{
    if (m.residues && m.residues.length) {{
      for (const r of m.residues) residueMotif.set(r, m);
    }} else {{
      for (let r = m.start; r <= m.end; r++) residueMotif.set(r, m);
    }}
  }}

  const highSet = new Set(CFG.stats.high_residues || []);
  const mutKeepSet = new Set();
  for (let r = CFG.pos - 3; r <= CFG.pos + 3; r++) mutKeepSet.add(r);

  const allAtoms = mainModel.selectedAtoms({{atom: "CA"}});
  const allResi = allAtoms.map(a => a.resi);
  const highVisibleResi = allResi.filter(r => highSet.has(r) || mutKeepSet.has(r));
  const lowOnlyResi = allResi.filter(r => !highSet.has(r) && !mutKeepSet.has(r));

  function plddtColor(b) {{
    if (b >= 90) return "#0EA5E9";
    if (b >= 70) return "#38BDF8";
    if (b >= 50) return "#FACC15";
    return "#FB7185";
  }}

  function motifResidues(m) {{
    if (m.residues && m.residues.length) return m.residues;
    const out = [];
    for (let r = m.start; r <= m.end; r++) out.push(r);
    return out;
  }}

  function colorForAtom(atom) {{
    if (atom.resi === CFG.pos) return CFG.mutColor;
    if (state.colorMode === "plddt") return plddtColor(atom.b);
    const m = residueMotif.get(atom.resi);
    return m ? m.color : CFG.unassignedColor;
  }}

  function visibleResidueList() {{
    return state.showAll ? allResi : highVisibleResi;
  }}

  function escapeHtml(s) {{
    return String(s)
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;")
      .replace(/"/g, "&quot;");
  }}

  function openMotifPopup(m) {{
    const pop = document.getElementById("motif-popup");
    pop.style.setProperty("--pm", m.color);
    document.getElementById("pop-title").textContent = m.name;
    const spanLine = UI.popup_span.replace("{{span}}", m.span).replace("{{n}}", m.length);
    document.getElementById("pop-sub").textContent = `${{m.type_label}} · ${{spanLine}}`;

    let badgeHtml = "";
    if (m.contains_mutation) {{
      badgeHtml = `<span class="badge badge-mut">${{escapeHtml(UI.mut_here)}}</span>`;
    }} else if (m.distance_angstrom !== null) {{
      const nearLbl = UI.near_tag.replace("{{d}}", m.distance_angstrom.toFixed(1));
      badgeHtml = `<span class="badge badge-near">${{escapeHtml(nearLbl)}}</span>`;
    }}
    document.getElementById("pop-badge").innerHTML = badgeHtml;

    const sections = [];

    // 1. What this motif does + UniProt description
    let whatHtml = `<div class="pop-sec"><div class="pop-sec-h">${{escapeHtml(UI.popup_what)}}</div>`;
    whatHtml += `<p>${{escapeHtml(m.type_explanation || m.role)}}</p>`;
    if (m.description && m.description.toLowerCase() !== m.type_label.toLowerCase()) {{
      const uLbl = escapeHtml(UI.popup_uniprot_desc);
      whatHtml += `<p style="margin-top:6px;color:#BAE6FD"><b>${{uLbl}}:</b> ${{escapeHtml(m.description)}}</p>`;
    }}
    whatHtml += `</div>`;
    sections.push(whatHtml);

    // 2. Relationship to the mutation
    sections.push(
      `<div class="pop-sec highlight"><div class="pop-sec-h">${{escapeHtml(UI.popup_relation)}}</div>`
      + `<p>${{escapeHtml(m.impact_analysis)}}</p></div>`
    );

    // 3. AlphaFold pLDDT confidence for this motif
    if (m.plddt_mean !== null) {{
      const pTxt = UI.popup_plddt_vals
        .replace("{{mean}}", m.plddt_mean)
        .replace("{{min}}", m.plddt_min)
        .replace("{{max}}", m.plddt_max);
      const pct = Math.max(0, Math.min(100, m.plddt_mean));
      sections.push(
        `<div class="pop-sec"><div class="pop-sec-h">${{escapeHtml(UI.popup_plddt)}}</div>`
        + `<p>${{escapeHtml(pTxt)}}</p>`
        + `<div class="plddt-meter"><div class="plddt-fill" style="width:${{pct}}%"></div></div></div>`
      );
    }}

    // 4. Experimental mutagenesis in this motif (UniProt)
    if (m.mutagenesis_in_motif && m.mutagenesis_in_motif.length) {{
      const items = m.mutagenesis_in_motif.map(x => `<li>${{escapeHtml(x)}}</li>`).join("");
      const mh = escapeHtml(UI.popup_mutagenesis);
      sections.push(`<div class="pop-sec"><div class="pop-sec-h">${{mh}}</div><ul>${{items}}</ul></div>`);
    }}

    // 5. Known natural variants in this motif (UniProt)
    if (m.variants_in_motif && m.variants_in_motif.length) {{
      const items = m.variants_in_motif.map(x => `<li>${{escapeHtml(x)}}</li>`).join("");
      sections.push(
        `<div class="pop-sec"><div class="pop-sec-h">${{escapeHtml(UI.popup_variants)}}</div><ul>${{items}}</ul></div>`
      );
    }}

    // 6. General protein function
    if (CFG.proteinFunction) {{
      sections.push(
        `<div class="pop-sec"><div class="pop-sec-h">${{escapeHtml(UI.popup_prot_func)}}</div>`
        + `<p style="color:#CBD5E1">${{escapeHtml(CFG.proteinFunction)}}</p></div>`
      );
    }}

    document.getElementById("pop-body").innerHTML = sections.join("");
    pop.classList.add("open");
  }}

  function closeMotifPopup(resetScene) {{
    document.getElementById("motif-popup").classList.remove("open");
    if (resetScene && state.selectedMotifId !== null) {{
      state.selectedMotifId = null;
      applyScene("all");
    }}
  }}

  function selectMotif(m) {{
    if (state.selectedMotifId === m.id) {{
      closeMotifPopup(true);
      return;
    }}
    state.selectedMotifId = m.id;
    if (!m.visible_high_plddt && !state.showAll) {{
      state.showAll = true;
    }}
    if (state.colorMode !== "motifs") state.colorMode = "motifs";
    openMotifPopup(m);
    // Focus the motif inside the translucent grey protein silhouette so its relative position is unmistakable
    applyScene("spotlight");
  }}

  function applyScene(doZoom) {{
    viewer.setStyle({{}}, {{}});
    viewer.removeAllLabels();
    viewer.removeAllShapes();
    viewer.removeAllSurfaces();

    const selected = state.selectedMotifId !== null
      ? CFG.motifs.find(m => m.id === state.selectedMotifId) || null
      : null;

    if (selected) {{
      // Spotlight mode: full protein rendered in translucent grey on model 1 (ghost) so the motif's
      // relative position inside the whole protein is immediately obvious, while model 0 (main) renders
      // ONLY the selected motif + mutation at 100% vivid opacity.
      const selRes = motifResidues(selected);
      const selSet = new Set(selRes);
      const otherHighResi = allResi.filter(r => !selSet.has(r) && highSet.has(r));
      const otherLowResi = allResi.filter(r => !selSet.has(r) && !highSet.has(r));

      if (otherHighResi.length) {{
        // Crisp light-silver ribbon + luminous white frosted-glass surface so the whole protein
        // stands out clearly as a translucent white silhouette behind the glowing selected motif.
        viewer.addStyle(
          {{model: 1, resi: otherHighResi}},
          {{cartoon: {{color: "#CBD5E1", thickness: 0.24, arrows: true}}}}
        );
        viewer.addSurface($3Dmol.SurfaceType.VDW, {{
          opacity: 0.34,
          color: "#FFFFFF",
        }}, {{model: 1, resi: otherHighResi}});
      }}
      if (otherLowResi.length) {{
        viewer.addStyle(
          {{model: 1, resi: otherLowResi}},
          {{cartoon: {{color: "#64748B", thickness: 0.14, arrows: false}}}}
        );
      }}

      if (selRes.length) {{
        viewer.addStyle(
          {{model: 0, resi: selRes}},
          {{cartoon: {{color: selected.color, thickness: 0.58, arrows: true, opacity: 1.0}}}}
        );
        if (selRes.length <= 45 || selected.is_site) {{
          viewer.addStyle({{model: 0, resi: selRes}}, {{stick: {{color: selected.color, radius: 0.26}}}});
        }}
        if (selected.is_site && selRes.length <= 20) {{
          viewer.addStyle({{model: 0, resi: selRes, atom: "CA"}}, {{sphere: {{color: selected.color, radius: 0.72}}}});
        }}
        if (selected.is_disulfide && selRes.length === 2) {{
          viewer.addStyle({{model: 0, resi: selRes, atom: "SG"}}, {{sphere: {{color: selected.color, radius: 0.80}}}});
        }}
        if (selected.anchor_ca) {{
          viewer.addLabel(selected.name, {{
            position: {{x: selected.anchor_ca[0], y: selected.anchor_ca[1], z: selected.anchor_ca[2]}},
            backgroundColor: "#0B1222",
            backgroundOpacity: 0.90,
            borderColor: selected.color,
            borderThickness: 1.4,
            fontColor: "#FFFFFF",
            fontSize: 12,
            inFront: true,
          }});
        }}
      }}
      if (CFG.mutCa && !selected.contains_mutation && selected.closest_ca && selected.distance_angstrom !== null) {{
        const [x1, y1, z1] = CFG.mutCa;
        const [x2, y2, z2] = selected.closest_ca;
        viewer.addCylinder({{
          start: {{x: x1, y: y1, z: z1}},
          end: {{x: x2, y: y2, z: z2}},
          radius: 0.14,
          dashed: true,
          dashLength: 0.5,
          gapLength: 0.35,
          color: selected.color,
          fromCap: 1,
          toCap: 1,
        }});
        viewer.addLabel(`${{selected.distance_angstrom.toFixed(1)}} Å`, {{
          position: {{x: (x1 + x2) / 2, y: (y1 + y2) / 2, z: (z1 + z2) / 2}},
          backgroundColor: "#0B1222",
          backgroundOpacity: 0.90,
          borderColor: selected.color,
          borderThickness: 1.2,
          fontColor: "#FFFFFF",
          fontSize: 11.5,
          inFront: true,
        }});
      }}
    }} else {{
      // Normal overview mode: high-confidence core (> 65 pLDDT) in vibrant motif or pLDDT colors
      if (highVisibleResi.length) {{
        viewer.addStyle(
          {{model: 0, resi: highVisibleResi}},
          {{cartoon: {{colorfunc: colorForAtom, thickness: 0.38, arrows: true, opacity: 1.0}}}}
        );
      }}
      if (state.showAll && lowOnlyResi.length) {{
        viewer.addStyle(
          {{model: 0, resi: lowOnlyResi}},
          {{cartoon: {{colorfunc: colorForAtom, thickness: 0.26, arrows: true, opacity: 0.48}}}}
        );
      }}
      if (state.colorMode === "motifs") {{
        for (const m of CFG.motifs) {{
          if (!m.is_site) continue;
          const rList = motifResidues(m).filter(r => state.showAll || highSet.has(r) || mutKeepSet.has(r));
          if (!rList.length) continue;
          const isNear = m.contains_mutation || (m.distance_angstrom !== null && m.distance_angstrom <= 10.0);
          if (isNear || m.layer === 3) {{
            viewer.addStyle(
              {{model: 0, resi: rList}},
              {{stick: {{color: m.color, radius: isNear ? 0.21 : 0.15}}}}
            );
          }}
        }}
      }}
      if (state.showContacts) {{
        const visSet = new Set(visibleResidueList());
        const nearAtoms = mainModel.selectedAtoms({{within: {{distance: 5.0, sel: {{resi: CFG.pos}}}}}});
        const nearRes = [...new Set(nearAtoms.map(a => a.resi).filter(r => r !== CFG.pos && visSet.has(r)))];
        if (nearRes.length) {{
          viewer.addStyle(
            {{model: 0, resi: nearRes}},
            {{stick: {{colorfunc: colorForAtom, radius: 0.14}}}}
          );
        }}
        if (CFG.mutCa) {{
          const nearSites = CFG.motifs
            .filter(
              m =>
                !m.contains_mutation &&
                m.is_site &&
                m.closest_ca &&
                m.distance_angstrom !== null &&
                m.distance_angstrom <= 9.0
            )
            .slice(0, 2);
          for (const s of nearSites) {{
            if (!state.showAll && !highSet.has(s.closest_residue) && !mutKeepSet.has(s.closest_residue)) continue;
            const [x1, y1, z1] = CFG.mutCa;
            const [x2, y2, z2] = s.closest_ca;
            viewer.addCylinder({{
              start: {{x: x1, y: y1, z: z1}},
              end: {{x: x2, y: y2, z: z2}},
              radius: 0.13,
              dashed: true,
              dashLength: 0.45,
              gapLength: 0.35,
              color: s.color,
              fromCap: 1,
              toCap: 1,
            }});
            viewer.addLabel(`${{s.distance_angstrom.toFixed(1)}} Å · ${{s.name}}`, {{
              position: {{x: (x1 + x2) / 2, y: (y1 + y2) / 2, z: (z1 + z2) / 2}},
              backgroundColor: "#0B1222",
              backgroundOpacity: 0.88,
              borderColor: s.color,
              borderThickness: 1,
              fontColor: "#F8FAFC",
              fontSize: 11,
              inFront: true,
            }});
          }}
        }}
      }}
    }}

    // Hero mutated residue on model 0: neon magenta sticks + core sphere + luminous halo + studio label
    viewer.addStyle({{model: 0, resi: CFG.pos}}, {{stick: {{color: CFG.mutColor, radius: 0.30}}}});
    viewer.addStyle({{model: 0, resi: CFG.pos, atom: "CA"}}, {{sphere: {{color: CFG.mutColor, radius: 0.95}}}});
    if (CFG.mutCa) {{
      viewer.addSphere({{
        center: {{x: CFG.mutCa[0], y: CFG.mutCa[1], z: CFG.mutCa[2]}},
        radius: 2.15,
        color: CFG.mutColor,
        opacity: 0.22,
      }});
    }}
    viewer.addLabel(CFG.label, {{
      backgroundColor: "#140A1E",
      backgroundOpacity: 0.92,
      borderColor: CFG.mutColor,
      borderThickness: 1.5,
      fontColor: "#FFFFFF",
      fontSize: 13,
      inFront: true,
      showBackground: true,
    }}, {{model: 0, resi: CFG.pos, atom: "CA"}});

    // Optional translucent white-glass molecular surface (explicit hex color; 3Dmol addSurface ignores colorfunc)
    if (state.showSurface) {{
      if (selected) {{
        viewer.addSurface($3Dmol.SurfaceType.VDW, {{
          opacity: 0.45,
          color: selected.color,
        }}, {{model: 0, resi: motifResidues(selected)}});
      }} else {{
        viewer.addSurface($3Dmol.SurfaceType.VDW, {{
          opacity: 0.48,
          color: "#F1F5F9",
        }}, {{model: 0, resi: visibleResidueList()}});
      }}
    }}

    if (doZoom === "focus") {{
      viewer.zoomTo({{model: 0, within: {{distance: 18, sel: {{resi: CFG.pos}}}}}}, 650);
    }} else if (doZoom === "all") {{
      viewer.zoomTo({{model: 0, resi: visibleResidueList()}}, 650);
    }} else if (doZoom === "spotlight" && selected) {{
      // Frame the whole translucent grey protein + selected motif so relative position is crystal clear
      const frameRes = state.showAll ? allResi : [...new Set([...highVisibleResi, ...motifResidues(selected)])];
      viewer.zoomTo({{model: 0, resi: frameRes}}, 600);
    }} else if (doZoom === "motif" && selected) {{
      const selRes = motifResidues(selected);
      const target = selRes.length
        ? {{model: 0, within: {{distance: 14, sel: {{resi: selRes}}}}}}
        : {{model: 0, resi: visibleResidueList()}};
      viewer.zoomTo(target, 650);
    }}
    viewer.render();
    syncHud();
  }}

  function syncHud() {{
    const plddtBtn = document.getElementById("btn-plddt-toggle");
    if (state.showAll) {{
      plddtBtn.textContent = "✦ " + UI.filter_high;
      plddtBtn.classList.add("all-on");
      plddtBtn.title = UI.showing_all;
    }} else {{
      plddtBtn.textContent = "◉ " + UI.filter_all;
      plddtBtn.classList.remove("all-on");
      plddtBtn.title = UI.showing_high;
    }}

    const chip = document.getElementById("count-chip");
    chip.textContent = UI.residues_count
      .replace("{{hi}}", CFG.stats.high_count)
      .replace("{{tot}}", CFG.stats.total);

    document.getElementById("btn-mode-motifs").classList.toggle("active", state.colorMode === "motifs");
    document.getElementById("btn-mode-plddt").classList.toggle("active", state.colorMode === "plddt");
    document.getElementById("btn-contacts").classList.toggle("active", state.showContacts);
    document.getElementById("btn-surface").classList.toggle("active", state.showSurface);
    document.getElementById("btn-spin").classList.toggle("active", state.spinning);
    document.getElementById("btn-clear-motif").style.display = state.selectedMotifId !== null ? "inline-flex" : "none";

    for (const el of document.querySelectorAll(".motif-card")) {{
      const id = Number(el.dataset.id);
      const isSel = state.selectedMotifId === id;
      el.classList.toggle("selected", isSel);
      el.classList.toggle("dimmed", state.selectedMotifId !== null && !isSel);
    }}
  }}

  function renderPanel() {{
    const impactEl = document.getElementById("impact-box");
    impactEl.innerHTML = `<div class="impact-h">${{UI.impact_title}}</div>`
      + CFG.impactLines.map(line => `<p>${{escapeHtml(line)}}</p>`).join("");

    const notices = [];
    if (!CFG.motifs.length) notices.push(UI.no_motifs);
    if (CFG.stats.high_count === 0) notices.push(UI.all_disordered);
    else if (CFG.stats.mut_below_cutoff && CFG.stats.mut_plddt !== null) {{
      notices.push(UI.mut_low_note.replace("{{b}}", CFG.stats.mut_plddt));
    }}
    document.getElementById("notice-area").innerHTML = notices
      .map(n => `<div class="notice-box">${{escapeHtml(n)}}</div>`)
      .join("");

    const listEl = document.getElementById("motif-list");
    listEl.innerHTML = "";
    for (const m of CFG.motifs) {{
      const card = document.createElement("div");
      card.className = "motif-card";
      card.dataset.id = String(m.id);
      card.style.setProperty("--mc", m.color);

      let badgeHtml = "";
      if (m.contains_mutation) {{
        badgeHtml = `<span class="badge badge-mut">${{escapeHtml(UI.mut_here)}}</span>`;
      }} else if (m.distance_angstrom !== null && m.distance_angstrom <= 10.0) {{
        const nearLbl = UI.near_tag.replace("{{d}}", m.distance_angstrom.toFixed(1));
        badgeHtml = `<span class="badge badge-near">${{escapeHtml(nearLbl)}}</span>`;
      }} else if (!m.visible_high_plddt) {{
        badgeHtml = `<span class="badge badge-low">${{escapeHtml(UI.low_badge)}}</span>`;
      }}

      const plddtInfo = m.plddt_mean !== null ? ` · pLDDT ${{m.plddt_mean}}` : "";
      card.innerHTML = `
        <div class="mc-top">
          <span class="mc-name"><span class="mc-swatch"></span>${{escapeHtml(m.name)}}</span>
          ${{badgeHtml}}
        </div>
        <div class="mc-meta">${{escapeHtml(m.type_label)}} · ${{escapeHtml(m.span)}}${{plddtInfo}}</div>
        <div class="mc-role">${{escapeHtml(m.role)}}</div>
      `;
      card.addEventListener("click", () => selectMotif(m));
      listEl.appendChild(card);
    }}
  }}

  // Interactive hover inspector AND direct 3D click-to-open-popup on motifs
  const hoverPill = document.getElementById("hover-pill");
  viewer.setHoverable({{}}, true, (atom) => {{
    if (!atom) return;
    const m = residueMotif.get(atom.resi);
    const isMut = atom.resi === CFG.pos;
    const sw = isMut ? CFG.mutColor : (m ? m.color : CFG.unassignedColor);
    const head = `<b>${{UI.residue}} ${{atom.resi}} (${{atom.resn}})</b> · pLDDT ${{atom.b.toFixed(1)}}`;
    const tail = isMut
      ? ` · <b style="color:#F9A8D4">${{escapeHtml(CFG.label)}}</b>`
      : (m ? ` · <b>${{escapeHtml(m.type_label)}}: ${{escapeHtml(m.name)}}</b>` : "");
    hoverPill.innerHTML = `<span class="hover-swatch" style="background:${{sw}}"></span>${{head}}${{tail}}`;
  }}, () => {{
    hoverPill.textContent = UI.hover_hint;
  }});

  viewer.setClickable({{}}, true, (atom) => {{
    if (!atom) return;
    const m = residueMotif.get(atom.resi);
    if (m) selectMotif(m);
  }});

  // Popup buttons + Escape shortcut
  document.getElementById("pop-close-x").addEventListener("click", () => closeMotifPopup(true));
  document.getElementById("pop-btn-close").addEventListener("click", () => closeMotifPopup(true));
  document.getElementById("pop-btn-zoom").addEventListener("click", () => applyScene("motif"));
  document.getElementById("pop-btn-context").addEventListener("click", () => applyScene("all"));
  window.addEventListener("keydown", (e) => {{
    if (e.key === "Escape") closeMotifPopup(true);
  }});

  // Toolbar buttons
  document.getElementById("btn-plddt-toggle").addEventListener("click", () => {{
    state.showAll = !state.showAll;
    applyScene("all");
  }});
  document.getElementById("btn-mode-motifs").addEventListener("click", () => {{
    state.colorMode = "motifs";
    applyScene(null);
  }});
  document.getElementById("btn-mode-plddt").addEventListener("click", () => {{
    state.colorMode = "plddt";
    applyScene(null);
  }});
  document.getElementById("btn-panel-toggle").addEventListener("click", () => {{
    document.getElementById("motif-panel").classList.toggle("collapsed");
    setTimeout(() => viewer.resize(), 240);
  }});
  document.getElementById("btn-clear-motif").addEventListener("click", () => closeMotifPopup(true));
  document.getElementById("btn-focus").addEventListener("click", () => applyScene("focus"));
  document.getElementById("btn-reset").addEventListener("click", () => {{
    closeMotifPopup(false);
    state.selectedMotifId = null;
    applyScene("all");
  }});
  document.getElementById("btn-contacts").addEventListener("click", () => {{
    state.showContacts = !state.showContacts;
    applyScene(null);
  }});
  document.getElementById("btn-surface").addEventListener("click", () => {{
    state.showSurface = !state.showSurface;
    applyScene(null);
  }});
  document.getElementById("btn-spin").addEventListener("click", () => {{
    state.spinning = !state.spinning;
    viewer.spin(state.spinning ? "y" : false, 0.35);
    syncHud();
  }});
  document.getElementById("btn-png").addEventListener("click", () => {{
    viewer.render();
    const uri = viewer.pngURI();
    const a = document.createElement("a");
    a.href = uri;
    a.download = CFG.pngName;
    document.body.appendChild(a);
    a.click();
    a.remove();
  }});

  window.addEventListener("resize", () => viewer.resize());

  renderPanel();
  applyScene("all");
}})();
</script>
</body>
</html>"""
