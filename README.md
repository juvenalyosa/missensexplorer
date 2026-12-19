# MissensExplorer

**Transparent, VCEP-aware germline and somatic variant interpretation with interactive 3D structural motif analysis — from a VCF file, a spreadsheet, or a line like `BRAF V600E`.**

MissensExplorer maps each variant to MANE Select (and optionally **MANE Plus Clinical**) via Ensembl VEP, explains every missense score by its per-predictor log-odds contributions (AlphaMissense, REVEL, CADD, popEVE), enforces **splicing safety** (`SpliceAI ≥ 0.2/0.5`) and **50-bp NMD / PVS1** rules, executes **ClinGen VCEP specifications** (`--apply-vcep`, 138 genes), offers a **commercial-safe `--open-licence` mode** (AlphaMissense CC BY 4.0 + EVE/popEVE only), scores **somatic oncogenicity** (ClinGen/CGC/VICC with hotspots, UniProt `OM1`, CIViC and CHIP cautions), and links every variant to a **detached 3D AlphaFold structural motif studio** (`pLDDT > 65` by default).

![MissensExplorer 2.6 desktop results workspace](docs/desktop.png)

![Detached 3D structural motif studio: KRAS p.Gly12Asp](docs/studio3d.png)

> **Research & decision-support use only.** MissensExplorer documents computational and population evidence transparently; it is not an autonomous clinical diagnostic classifier.

## What sets MissensExplorer 2.6 apart

| Workflow need | MissensExplorer 2.6 capability | Validated impact |
|---|---|---|
| **Gene-specific ClinGen VCEP rules** | `--apply-vcep` executes encoded rules of the 10 largest panels + CSpec missense exclusions & strength caps across **138 genes (127 specs)** | Exact PP3/BP4 agreement on 6,310 eRepo cases rises **23.6% → 78.3%** ($\kappa$ 0.314 → **0.760**); spurious `VUS → LP` shifts drop **−85%** (425 → 65) |
| **Commercial / hospital licensing** | `--open-licence` omits REVEL, CADD, SpliceAI, COSMIC, SIFT and PolyPhen-2; uses **AlphaMissense (CC BY 4.0) + EVE/popEVE** only | Held-out ClinVar AUC **0.964** (rare **0.953**); ProteinGym DMS Spearman **0.453** (ahead of REVEL 0.419) |
| **Splicing, NMD & MNV safety** | `SpliceAI ≥ 0.2/0.5` missense override; germline exon-level **PVS1 / 50-bp NMD**; **single-codon MNVs** (`BRAF V600K`) + **same-codon phasing alerts**; **MANE Plus Clinical** | Rescues **14 P/LP** variants in ClinGen eRepo and **6 pathogenic** in ClinVar (rare decisive accuracy **97.5%**) |
| **3D mechanism & MTB triage** | Detached 3D AlphaFold studio (`pLDDT > 65` default, grouped UniProt motifs, translucent white protein silhouette, mutagenesis popups, `--structure-3d`) + **somatic ClinGen/CGC/VICC** (`OM1`, CHIP cautions) | Connects ACMG/VICC evidence directly to 3D burial, catalytic/binding pockets and mutant FASTA in one click |

See the wiki for **[20 worked Clinical & Molecular Tumor Board Case Studies](https://github.com/juvenalyosa/missensexplorer/wiki/Clinical-and-MTB-Case-Studies)**, the **[3D Structural Motif Studio guide](https://github.com/juvenalyosa/missensexplorer/wiki/3D-Structural-Motif-Studio)**, and **[VCEP & Open-Licence Modes](https://github.com/juvenalyosa/missensexplorer/wiki/VCEP-and-Open-Licence-Modes)**.

## Download and install (no Python needed)

Installers with everything inside are on the [Releases page](https://github.com/juvenalyosa/missensexplorer/releases):

| System | File | How |
|---|---|---|
| macOS 13 or later, Apple Silicon (M1-M4) | `MissensExplorer-…-macOS-AppleSilicon.dmg` | open it and drag the app to Applications |
| macOS 13 or later, Intel | `MissensExplorer-…-macOS-Intel.dmg` | same |
| Windows 10 or 11 (64-bit) | `MissensExplorer-…-Windows-Setup.exe` | double-click and follow the steps (no admin rights needed) |
| Ubuntu 22.04+ / Debian 12+ | `missensexplorer_…_amd64.deb` | double-click and Install, or `sudo apt install ./missensexplorer_*_amd64.deb` |
| Other Linux (64-bit) | `MissensExplorer-…-Linux-x86_64.tar.gz` | unpack and run `./install.sh` |

The app needs an internet connection while it runs.

The installers are not signed with paid certificates, so the first launch asks for one extra
confirmation:
- **macOS:** open the app once, then go to System Settings → Privacy & Security and click
  **Open Anyway**.
- **Windows:** in "Windows protected your PC", click **More info**, then **Run anyway**.

Details are in [packaging/INSTALL.txt](packaging/INSTALL.txt). To build the installers yourself, run
`python packaging/build.py --installer` on each system, or the `installers` GitHub workflow.

## Quick start (from source)

```bash
git clone https://github.com/juvenalyosa/missensexplorer
cd missensexplorer
python -m venv .venv && source .venv/bin/activate      # Windows: .venv\Scripts\activate
pip install -e ".[gui,web]"

missensexplorer gui                                    # desktop app (Qt)
missensexplorer web                                    # web app at http://localhost:8501
```

### Desktop app

`missensexplorer gui` (or `missensexplorer-gui`) opens a native Qt window. Qt runs on macOS,
Windows and Linux; the app has been tested on macOS. Type variants or drag files onto the window,
then press **Predict protein effect**
(⌘/Ctrl + Enter). The results table can be filtered by prediction and searched; the panel below
shows, for the selected variant:

- the predictor scores against their published thresholds, the log-odds contribution chart, the
  physico-chemistry of the change and the sequence around it;
- ACMG/AMP & executable ClinGen VCEP criteria (`--apply-vcep`), germline PVS1/50-bp NMD guidance,
  optional somatic ClinGen/CGC/VICC oncogenicity points, UniProt context, ClinVar and gnomAD;
- two result tabs (**Variants along the protein** lollipop chart and **Mutant protein** FASTA
  sequence) plus an **Open 3D structure** button that launches the detached 3D AlphaFold motif
  studio (`pLDDT > 65` default filter, colour-coded grouped UniProt functional motifs, translucent
  white-glass protein silhouette on motif click, interactive mutagenesis popups, and PNG export).

The interface is available in Spanish and English (*View → Language*). Results export to Excel, CSV,
JSON and FASTA. The desktop app needs `PySide6` (installed by the `gui` extra).

To build a standalone macOS app that opens with a double click (no terminal or Python needed):

```bash
packaging/macos/build_app.sh             # -> build/macos/dist/MissensExplorer.app (about 640 MB)
packaging/macos/build_app.sh --install   # also copies it to ~/Applications
```

The build is signed ad hoc, which is enough on the Mac that built it. To share the app with other
Macs, sign it with an Apple Developer ID and notarize it; otherwise Gatekeeper blocks it on first open.

### Web app

![MissensExplorer web interface](docs/screenshot.png)

Or with Docker:

```bash
docker build -t missensexplorer .
docker run -p 8501:8501 missensexplorer               # then open http://localhost:8501
```

### Inicio rápido (español)

1. Instala con los comandos de arriba y ejecuta `missensexplorer gui` (aplicación de escritorio, en
   español) o `missensexplorer web` (en el navegador).
2. Escribe tus mutaciones, por ejemplo `BRAF V600E` o `TP53: R175H, R248Q`, o arrastra tu VCF a la
   ventana.
3. Pulsa **Predecir efecto en la proteína** (⌘/Ctrl + Enter). Haz clic en una fila para ver el
   detalle: predictores, cambio fisicoquímico, dominio afectado, estructura 3D de AlphaFold, ClinVar
   y gnomAD.
4. Exporta los resultados a Excel, CSV, JSON o FASTA (proteína mutante).

## What you can give it

Free text accepts one or more variants per line, separated by commas or semicolons:

| You write | Meaning |
|---|---|
| `BRAF V600E` · `BRAF:p.Val600Glu` · `KRAS p.G12D` | protein change in a gene |
| `TP53: R175H, R248Q, R273H` | several changes in the same gene |
| `V600E` together with `--gene BRAF` (or *Default gene* in the web app) | bare change |
| `BRCA1:c.5096G>A` · `NM_004333.6(BRAF):c.1799T>A` · `ENST00000269305:c.524G>A` | cDNA HGVS |
| `chr7:140753336 A>T` · `7-140753336-A-T` · `7 140753336 A T` | genomic position and alleles |
| `NC_000007.14:g.140753336A>T` | genomic HGVS |
| `rs113488022` | dbSNP ID (all alternate alleles are reported) |
| `CFTR p.Phe508del` · `chr7:117559590 ATCT>A` | in-frame indels |

A protein change that several nucleotide changes produce (`KRAS Q61H`: CAA to CAC or CAT) gives one row
per nucleotide change. A protein notation does not say which DNA change you mean, so for insertions
and deletions prefer the cDNA or genomic notation: those are aligned to the left before annotation,
as in a VCF, so they get the same scores and database matches as the VCF record.
The [wiki](https://github.com/juvenalyosa/missensexplorer/wiki) has worked examples of every format.

You can also upload files:

- **VCF / VCF.gz**: single- or multi-sample, multi-allelic, SNVs and indels. Zygosity is taken
  from `GT`. Sites that the sample does not carry (`0/0`, `./.`) are skipped.
- **CSV / TSV / Excel**: either `chrom,pos,ref,alt` columns, or a column of variants (`variant`,
  `hgvs`, `mutation`, `rsid`, …) with an optional `gene` column.
- **TXT**: one variant per line, in any of the formats above.

The **genome build is detected automatically**, first from the VCF header (contig lengths or
reference name). If the header has no build, the tool checks the REF alleles against GRCh38 and
GRCh37. You can force a build with `--assembly GRCh37`.

## Command line

```bash
# a few mutations, printed as a table with detail cards
missensexplorer "BRAF V600E" "TP53: R175H, R248Q" rs28934578

# bare changes in one gene, plus the mutant protein sequences
missensexplorer --gene TP53 R175H R248Q R273H --fasta tp53_mutants.fa

# a VCF, restricted to some genes, with Excel and CSV reports
missensexplorer -f patient.vcf.gz --genes TP53,BRCA1,BRCA2 -o report.xlsx -o report.csv

# options
missensexplorer --help
```

Useful flags:

| Flag | Effect |
|---|---|
| `--sample NAME` | report one sample of a multi-sample VCF |
| `--pass-only` | keep only `FILTER=PASS` records |
| `--all` | also list non-coding consequences (intronic, UTR, intergenic) |
| `--no-predictors` | skip the predictor plugins (faster) |
| `--workers N` | number of parallel API requests (default 4) |
| `--vep local` | annotate with VEP on this computer instead of the public API ([guide](docs/local-vep.md)) |
| `--offline` | never use the internet (with `--vep local`; skips ClinVar, gnomAD, UniProt and AlphaFold) |
| `--common-af AF` | gnomAD grpmax at which damaging/uncertain calls become benign (default `0.05` = BA1; `0` = off) |
| `--acmg-source revel` | PP3/BP4 from REVEL with ClinGen's published thresholds, instead of the model score (`alphamissense` uses Bergquist et al. 2025) |
| `--apply-vcep` | apply ClinGen expert-panel (VCEP) rules and PP3/BP4 strength caps directly to ACMG criteria (138 covered genes; 78.3% exact strength agreement across 48 eRepo panels vs. 23.6% generic) |
| `--open-licence` | commercial-safe mode: omit commercially restricted annotations (REVEL, CADD, SpliceAI, COSMIC, SIFT, PolyPhen-2) and use open-licence AlphaMissense (CC BY 4.0) and EVE/popEVE only |
| `--structure-3d` | download AlphaFold PDB coordinates and compute 3D residue burial and proximity (≤ 8 Å) to UniProt functional sites (`structural_3d`) |
| `--mane-plus-clinical` | also report MANE Plus Clinical transcripts alongside MANE Select (e.g. *CDKN2A* p14ARF and p16INK4a) |
| `--no-gnomad-check` | do not ask gnomAD about variants without a frequency in Ensembl's data (faster; no PM2) |
| `--somatic` | add somatic oncogenicity points (ClinGen/CGC/VICC) for tumour variants ([details](docs/model.md#somatic-oncogenicity-points-clingencgcvicc)) |
| `--no-cache` | ignore the local cache |
| `missensexplorer cache clear` | empty the local cache |

## Python

```python
from missensexplorer import predict, PredictOptions

res = predict(text="BRAF V600E\nTP53 R175H", files=["sample.vcf.gz"],
              options=PredictOptions(genes=["TP53", "BRAF"]))
res.table          # pandas DataFrame, one row per variant × gene
res.errors         # inputs that could not be parsed or mapped
res.sequences      # wild-type and mutant protein sequences per row
```

## What you get for each variant

| Group | Columns |
|---|---|
| Protein change | `gene`, `protein_change` (V600E), `hgvsp`, `hgvsc`, `consequence`, `transcript` (MANE Select preferred), `exon`, `codons` |
| **Prediction** | `prediction`, `effect_score` (0–1; the model score for missense variants), `score_with_frequency` (model score and gnomAD frequency together, for ranking a sample's variants), `prediction_basis` (model score, contributions, predictors) |
| ACMG evidence | `acmg_codes` (e.g. `PP3_Strong +4, PS1 +4, PM2_Supporting +1`), `acmg_pp3_bp4` (e.g. `PP3_Strong (model 0.994)`), `acmg_points`, `acmg_ps1_pm5`, `acmg_pm2`, `population_frequency` (BA1 / BS1 candidate / rare / absent from gnomAD) |
| Predictors | `alphamissense`, `revel`, `cadd_phred`, `eve`, `popeve`, `sift`, `polyphen`, `spliceai_max` |
| Physico-chemistry | `grantham`, `blosum62`, `hydropathy_change`, `volume_change`, `charge_change`, `physchem_notes` |
| Protein context | `protein_name`, `protein_window` (e.g. `GDFGLAT[V>E]KSRWSGS`), `key_site`, `protein_features`, `uniprot_variants_here`, `uniprot_mutagenesis_here`, `plddt`, `protein_function` |
| Somatic (with `--somatic`) | `oncogenicity` (Oncogenic / Likely oncogenic / VUS / Likely benign / Benign), `oncogenicity_points`, `oncogenicity_codes` (e.g. `OS3 +4, OP1 +1, OP4 +1`), `oncogenicity_evidence`, `clinical_evidence_level` and `clinical_evidence` (CIViC: best evidence level A–E, drugs, tumour type) |
| Clinical & population | `clinvar` (classification of the exact allele), `clinvar_review` and stars, `clinvar_conditions`, `clinvar_oncogenicity`, `gnomad_af`, `gnomad_popmax_af` (grpmax: highest main genetic ancestry group), `rsid`, `pubmed_ids` |
| Truncating variants | `nmd` (rule-of-thumb nonsense-mediated decay), `mutant_protein` (% of the protein lost) |
| Sample | `zygosity`, `genotype`, `sample` or `carriers` |

### How the prediction is made

- **Truncating variants** (stop-gained, frameshift, canonical splice site, start-lost) are reported
  as *Loss of function*, with an NMD estimate and the percentage of the protein that is lost.
- For a **missense** variant, a logistic regression combines the scores of AlphaMissense, REVEL,
  CADD and popEVE into a *model score* (0–1). At 0.76 or more the variant is
  *Likely damaging*; at 0.30 or less, *Likely benign*; in between, *Uncertain*. The model was
  trained on expert-reviewed ClinVar variants from genes that the benchmark does not use, with
  extra weight on the hard cases (rare benign variants), and every call shows how much each
  predictor pushed it (desktop app: *Why* chart). The coefficients, the training data, the choice
  of cut-offs and the validation are described in the [model card](docs/model.md).

  The model needs AlphaMissense or REVEL. Without both (for example local VEP without plugins), a
  weighted vote of CADD and EVE decides, and SIFT/PolyPhen-2 vote only when nothing better exists;
  the label then says *limited evidence*.
- **Population frequency** is a separate, visible rule: a damaging or uncertain call becomes
  *Likely benign (common in population)* when the variant reaches 5% in a gnomAD genetic ancestry
  group (ACMG BA1; bottlenecked groups excluded, as in gnomAD's *grpmax*). The protein-level call
  stays in `prediction_basis`. Change the cut-off with `--common-af` (`0.01`, or `0` to turn it
  off) or *Options → Frequency* in the desktop app. A 1% cut-off removes more benign variants but
  also mislabels pathogenic variants of recessive and founder conditions. The nine variants on
  ClinGen's BA1 exception list (Ghosh et al., 2018; for example HFE C282Y and H63D, GJB2 V37I,
  BTD D444H) are never called benign for being common.
- **ACMG computational evidence**: `acmg_pp3_bp4` and `acmg_points` give PP3/BP4 from the model
  score, for example `PP3_Strong (model 0.994)` = +4 points.
  - The thresholds were calibrated with ClinGen's method
    ([Pejaver et al. 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9748256/)) on the same ClinVar
    data that set REVEL's ClinGen thresholds, and checked on two independent sets
    ([details](docs/model.md#acmg-pp3bp4-from-the-model-score)).
  - The model gives PP3 Strong to 47% of the pathogenic variants of ClinVar's 2020 test set (REVEL at
    ClinGen's thresholds: 28%) and BP4 to 76% of the benign ones (REVEL: 66%), with a similar rate of
    evidence in the wrong direction. The strongest bands rest on few benign variants, so their
    intervals are wide (see the calibration report).
  - **ClinGen expert panels.** When the gene has a released ClinGen expert panel (VCEP) specification,
    `vcep_specification` names each one with its disease and link, and `acmg_notes` says what differs
    from the tool's evidence: strengths the panel does not allow (many allow PP3 only at supporting
    strength), PP3/BP4 the panel does not use for missense variants, the panel's own BA1 threshold,
    conditions the tool cannot check, and, for the ten panels whose rules are encoded
    (`vcep_rules.py`), what those rules give. The panel's specification is the reference where one
    exists: the tool's PP3/BP4 is its own calibration, not the panel's rule.
  - BP4 is not given unless SpliceAI rules out a splicing effect (score at most 0.1). Evidence worth 3
    points is written `Moderate+`. A strong PP3 next to PS1/PM5 comes with a note: they may share
    residue-level information (Pejaver et al. 2022). A ClinVar reference variant with one review star
    counts one step lower for PS1/PM5.
  - The calibration is this project's, not one published by ClinGen. `--acmg-source revel` (desktop
    app: *Options → PP3/BP4*) uses REVEL with ClinGen's published thresholds instead, or AlphaMissense
    when REVEL is missing ([Bergquist et al. 2025](https://www.ccs.neu.edu/home/radivojac/papers/bergquist_genetmed_2025.pdf)).
- **More ACMG criteria, computed automatically** ([details](docs/model.md#ps1-pm5-and-pm2)):
  - **PS1 / PM5**: ClinVar's reviewed pathogenic missense variants at the same residue. The same
    amino-acid change made by another nucleotide change gives PS1 (+4; +2 if that variant is only
    likely pathogenic). Another pathogenic change at the residue gives PM5 (+2; +1 if only likely
    pathogenic ones). Not given when SpliceAI suggests a splicing effect.
  - **PM2_Supporting** (+1, as ClinGen recommends since 2020): only when gnomAD itself confirms the
    variant is absent at a position where at least half of its 730,947 exomes have ≥ 20 reads. A
    variant that is present but rare may still meet PM2 for a given disease; that depends on the
    disease's maximum credible allele frequency, so the tool leaves it to you.
  - `acmg_codes` lists the criteria met, with points. They are one input of an ACMG classification,
    not a classification: segregation, de novo status, functional data and phenotype are missing.
- **Score with frequency**, for ranking a sample's variants (`score_with_frequency`; desktop app:
  column *With frequency*).
  - It combines the model score with the gnomAD frequency. On the held-out benchmark it reaches the
    AUC of MetaRNN, the best tool in the comparison: 0.996 on all variants and 0.983 on rare ones,
    against 0.985 and 0.974 for the model alone.
  - It is a ranking, not a probability: a variant absent from gnomAD scores high even with a low model
    score.
  - It is not ACMG evidence, because frequency already counts through BA1/BS1/PM2
    ([details](docs/model.md#score-with-frequency-for-ranking)).
- **Population frequency**: `population_frequency` says whether the variant meets BA1, is a BS1
  candidate (≥ 1%), is rare or is absent from gnomAD. Ensembl gives no gnomAD frequency to many rare
  variants (singletons above all), so the tool asks gnomAD directly about those
  (`--no-gnomad-check` skips this).
- **Synonymous, splice-region and intronic** variants are judged with SpliceAI
  (≥ 0.5 likely splice-altering, ≥ 0.2 possible).
- ClinVar is shown next to the prediction, never mixed into it.

## Speed

All lookups are batched: up to 200 variants per Ensembl VEP request, run in parallel. For more
than 200 variants, a fast first pass finds the coding and splice variants, and only those go
through the slower predictor plugins. Every answer is cached in `~/.cache/missensexplorer`, so a
repeated run is almost instant.

As a reference, 300 ClinVar missense variants (all coding, so all go through every step) took on
the first run:
- 5.7 min with `--no-gnomad-check`, and 11 min with everything on;
- under a second from the cache, without protein context.

Most of the time goes to the Ensembl annotation and predictors: 2.5 to 4.5 min, depending on how
busy Ensembl is. The rest goes to the gnomAD check (about 2 min for 71 variants) and to UniProt and
AlphaFold (2 to 4 min that day, while AlphaFold DB was rate-limiting requests). A typical VCF is faster per variant, because most of its variants are not coding and
skip the predictors.

The direct gnomAD check is slower: gnomAD's public API takes about 10 requests a minute (25
variants each, or the coverage of 4 positions), and only variants without a frequency in Ensembl's
data are sent. A few hundred such variants add a few minutes the first time;
`--no-gnomad-check` skips it.

For exomes and genomes, pass `--genes` (or fill *Only these genes* in the web app). The VCF is then
filtered locally before anything is sent. The public Ensembl REST API is not meant for millions of
variants; for whole genomes, use the [local VEP mode](docs/local-vep.md). VCF files are read as a
stream, so large files do not have to fit in memory.

## Privacy

The tool sends only variant descriptions (coordinates, HGVS, rsIDs, gene symbols) to the public
APIs of Ensembl, UniProt, AlphaFold DB, NCBI and gnomAD. Sample names and genotypes stay on your
computer. Even so, check your institution's rules before you analyse patient data with public web
services. With `--vep local --offline` (or *Local VEP* + *Offline* in the desktop app) nothing
leaves the computer.

## Reliability

- **Failures are visible.** Each external source (VEP, its predictor plugins, ClinVar, UniProt,
  AlphaFold, protein sequences) is tracked. If one does not respond, the result says so in a
  warning, the affected rows say so in `notes`, and running the analysis again retries only what is
  missing, because everything already obtained is cached. A failed predictor request no longer
  discards the rest of the annotation.
- **Fast, clear errors offline.** A host that refuses connections is marked as down after a few
  attempts, instead of retrying for minutes.
- **Every run is recorded.** Exports include the tool version, the Ensembl release, the options,
  the SHA-256 of each input file and the status of each source (JSON `run`, Excel *Run info* sheet,
  *Help → Run information* in the desktop app). Cached VEP answers are tied to the Ensembl release
  (answers of a server that does not say its release are filed as of an unknown release). ClinVar answers
  are refreshed every week.
- **Reruns from the cache.** When Ensembl is down and the cache holds answers of earlier runs, the run
  takes Ensembl's answers from the cache only, whatever their age, and says so (`cache_only` in the run
  record); inputs whose answers are not cached fail.
- **349 automated regression tests & CI:** unit and integration tests cover splicing overrides,
  VCEP rule execution, open-licence mode, single-codon MNVs, same-codon phasing, 50-bp NMD / PVS1
  guidance, somatic `OM1`/CHIP, 3D motif extraction, and headless desktop UI rendering (`mypy` 0
  errors, `ruff` clean, plus nightly live-API checks and cross-platform installer smoke tests).
- **Measured against ClinVar, on genes the model never saw.** On 1,972 expert-reviewed (≥ 2 stars)
  germline missense variants from 1,181 genes, version 2.5 calls 92% of the pathogenic variants
  *damaging* (v2.1: 89%) and 88% of the benign ones *benign* (v2.1: 87%). 92.7% of the variants get
  a decisive call, and decisive calls are right 97% of the time (2.2% of pathogenic variants are
  called benign; 3.2% of benign variants are called damaging, against 5.2% with v2.1). On **rare**
  variants (gnomAD < 0.1%), where most of a patient's variants are, 6.0% of the benign ones are
  called damaging (v2.1: 9.0%) and 91.9% of the pathogenic ones are found (v2.1: 89.2%). The AUC of
  the model score is 0.985 (v2.1: 0.959); on rare variants it is 0.974 (v2.1: 0.937). Some predictors
  were trained or calibrated on similar data, so treat absolute figures as optimistic. The
  [benchmark](benchmarks/results/clinvar_benchmark.md) has per-predictor, rare-variant and
  since-2024 results, and the [model card](docs/model.md) explains training, validation and limits.
  `benchmarks/clinvar_benchmark.py` and `benchmarks/train_model.py` reproduce them.
- **Compared with 31 other predictors** on the same held-out variants
  ([comparison](docs/comparison.md)). Among the predictors that leave out allele frequency, as ClinGen
  recommends for ACMG PP3/BP4, MissensExplorer ranks best (AUC 0.985; REVEL 0.982, a small but
  significant difference on all variants, not on rare ones; AlphaMissense 0.964). MetaRNN ranks
  higher (0.996). It takes allele frequency as input, and adding frequency to the MissensExplorer score
  gives the same AUC, but MetaRNN also stays ahead among variants below 0.01%, so frequency is not the
  whole difference; MetaRNN falls behind on laboratory data. The comparison also lists similar
  software (ProtVar, VarSome, Franklin, InterVar, OpenCRAVAT…) and what each one uses.
- **Checked on laboratory data, without ClinVar.** On 27,012 variants whose effect was measured by deep
  mutational scanning (71 assays of 61 human proteins, [ProteinGym](https://proteingym.org)), the
  model's score correlates with the measured loss of function (mean Spearman 0.462). Compared on the
  same variants, popEVE is not significantly different (−0.009, 95% CI −0.025 to +0.005), AlphaMissense
  is slightly lower (−0.013, −0.025 to −0.001), and REVEL (−0.043), MetaRNN (−0.034) and CADD (−0.125)
  are lower ([results](benchmarks/results/proteingym_validation.md)).
- **ACMG evidence calibrated like REVEL's.** The thresholds behind PP3/BP4 were set with ClinGen's
  method on ClinGen's own calibration data. A port of the authors' code reproduces REVEL's published
  thresholds to within 0.002. On ClinVar's 2020 test set every evidence band reaches the likelihood
  ratio its strength needs in point estimate (the lower bound falls short for PP3 Moderate+ and BP4
  Strong), and the model gives stronger evidence more often than REVEL
  ([calibration](benchmarks/results/acmg_calibration.md)).
- **Compared with ClinGen's expert panels.** On 6,310 missense variants classified by 48 panels
  (Evidence Repository), the tool applies PP3 in 90% and BP4 in 77% of the classifications where the
  panel did, rarely in the opposite direction, but gives PP3 at a higher strength than most panels
  ([results](benchmarks/results/erepo_validation.md), [more](benchmarks/results/erepo_analyses.md)).
- The desktop app writes an error log (*Help → Open error log*; on macOS
  `~/Library/Logs/MissensExplorer`).

## What changed in version 2

Version 2 is a rewrite. The pipeline used to make roughly ten sequential web requests per SNP
through UCSC, Ensembl, UniProt and NCBI. It now uses one batched Ensembl VEP call and adds
modern predictors, protein structure and a web interface. The rewrite also fixes these bugs in the
1.x scripts (kept in [`legacy/`](legacy/)):

- SNVs at the third base of a codon were compared with the *next* codon, so they were reported as
  synonymous.
- Only the first protein-coding transcript of a gene was checked. If the SNP was not in its exons,
  the variant was reported as non-coding.
- Nonsense variants were never detected, because the check compared a sequence's length with
  itself.
- A missense variant without an existing UniProt variant record was silently dropped, so new
  variants never appeared in the output.
- ClinVar data was never returned, because of a key check bug.
- `0/0` genotypes were reported as homozygous variants.
- Indels were ignored.

*Agent Smith*, the PubMed + OpenAI summariser, is still available unchanged in `legacy/agentsmith.py`.

## Development

See [CONTRIBUTING.md](CONTRIBUTING.md) for the code style and the checks every change must pass,
and [docs/architecture.md](docs/architecture.md) for how the modules fit together.

```bash
pip install -e ".[dev,gui]"
pre-commit install     # ruff and mypy on every commit
pytest                 # fast offline tests (the desktop tests run headless)
pytest -m network      # live end-to-end tests against the public APIs
ruff check . && ruff format --check . && mypy   # lint, formatting, types (as in CI)

pip install -e ".[benchmark]"
python benchmarks/train_model.py        # retrain the missense model (benchmark genes held out)
python benchmarks/clinvar_benchmark.py  # held-out ClinVar benchmark
python benchmarks/compare_tools.py      # same benchmark, 31 other predictors (dbNSFP)
python benchmarks/validate_proteingym.py  # independent check on deep mutational scanning data
python benchmarks/feature_tests.py      # inputs tested for the model and rejected
python benchmarks/calibrate_acmg.py     # ACMG PP3/BP4 thresholds of the model score (ClinGen method)
python benchmarks/calibration_by_inputs.py  # the PP3/BP4 bands by which predictor scores are missing
python benchmarks/acmg_criteria.py      # how informative the automated PS1, PM5 and PM2 are
python benchmarks/train_frequency_score.py  # the score with frequency (model score + gnomAD grpmax)
python benchmarks/validate_erepo.py     # automated ACMG criteria against ClinGen expert panels (eRepo)
python benchmarks/erepo_analyses.py     # its secondary analyses (per panel, clustered intervals, points)
python benchmarks/erepo_vcep_rules.py   # the ten largest panels' own rules against their decisions (consistency check)
python benchmarks/erepo_clinvar_history.py  # PS1/PM5 with the references available at each panel's decision
python benchmarks/make_vcep_table.py    # refresh the ClinGen VCEP specification table (CSpec)
python benchmarks/validate_egfr.py      # the model on EGFR transformation assays (outside its scope)
python benchmarks/validate_oncogenicity.py  # somatic points on EGFR and TP53 laboratory assays
python benchmarks/validate_clinvar_oncogenicity.py  # somatic points against ClinVar oncogenicity classes
python benchmarks/public_tables.py      # the redistributable subset of the per-variant tables (results/public/)
# exact package versions of the environment that produced the paper's results: benchmarks/requirements-lock.txt
```

## Data sources

Ensembl VEP REST (McLaren et al., 2016) · AlphaMissense (Cheng et al., 2023) · REVEL (Ioannidis et
al., 2016) · CADD (Rentzsch et al., 2019) · EVE (Frazer et al., 2021) and popEVE · SpliceAI
(Jaganathan et al., 2019) · SIFT · PolyPhen-2 · UniProt · AlphaFold DB (Varadi et al., 2024) ·
ClinVar · gnomAD · Grantham (1974) · BLOSUM62 · Kyte–Doolittle hydropathy · ClinGen PP3/BP4
calibration (Pejaver et al., 2022; Bergquist et al., 2025). Somatic oncogenicity points:
cancerhotspots.org (Chang et al., 2018) · IntOGen driver compendium (Martínez-Jiménez et al., 2020) ·
UniProt keywords · CIViC (Griffith et al., 2017) · ClinVar oncogenicity classifications. Expert panel
specifications: ClinGen Criteria Specification Registry (CSpec).

### Licences of the data

MissensExplorer itself is GPL-3.0. Some of the annotations it fetches are not free for every use:

- **REVEL, CADD, SpliceAI, COSMIC, SIFT and PolyPhen-2** carry non-commercial or commercial-licensing
  restrictions (REVEL, CADD and SpliceAI are non-commercial only; COSMIC is licensed commercially
  through QIAGEN; SIFT and PolyPhen-2 require permission/licence for commercial use). Commercial
  users should obtain licences from the respective providers or run with `--open-licence`, which
  omits all six from queries, scoring and exported tables.
- **AlphaMissense** predictions (Cheng et al., 2023), **AlphaFold DB** structures (Jumper et al.,
  2021; Varadi et al., 2024), **UniProtKB** and **MONDO** are **CC BY 4.0** (attribution required,
  included automatically in Excel *Run info* exports and the desktop *About* dialog).
- **gnomAD v4**, **CIViC**, **IntOGen** and **ClinGen** data (including CSpec specifications) are
  **CC0 1.0**; **ClinVar / NCBI** data are public domain (NCBI E-utilities requests include `tool`
  and `email`, and honour optional `NCBI_API_KEY` / `MISSENSEXPLORER_NCBI_EMAIL` environment
  variables). **EVE / popEVE** are released under MIT / CC BY 4.0.
- **cancerhotspots.org** (Memorial Sloan Kettering Cancer Center; Chang et al., 2018) is licensed
  under the **ODC Open Database License (ODbL 1.0)**; the app queries it at run time with
  attribution and does not redistribute a derivative database.
- The benchmark scripts' full per-variant tables contain third-party scores and stay local; the
  repository keeps a redistributable subset (`benchmarks/results/public/`, written by
  `benchmarks/public_tables.py`, with a NOTICE).
- **OncoKB** is not used: its terms do not allow clinical or commercial use without a licence.

# Powered by

### Universidad Simón Bolívar Barranquilla
### Escuela Nacional del Deporte

- Briyis Fontecha briyis.fontecha@unisimon.edu.co
- Jorge Leyva jorge.leyva@unisimon.edu.co
- Yecid Mina yecid.mina@endeporte.edu.co
- Juvenal Yosa juvenal.yosa@unisimon.edu.co
