# SSR-Scope

**Look inside your microsatellite (SSR) peaks before you spend money on primers or lab runs.**

[![Python 3.9+](https://img.shields.io/badge/python-3.9%2B-blue.svg)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)
[![Русская версия](https://img.shields.io/badge/Документация-На%20русском-orange.svg)](README_RU.md)

---

## Why This Tool Exists (The Biological Problem)

In DNA fingerprinting, variety registration (DUS testing), and population genetics, microsatellite (**SSR**) markers are scored by **fragment length** on a gel or capillary sequencer (e.g., *"Cultivar A = 126 bp, Cultivar B = 126 bp → identical allele"*).

However, when you compare actual genome sequences across multiple varieties or accessions, **identical peak size often hides biological artifacts**:

1. **Multi-locus paralogs:** Due to ancient whole-genome duplications (especially common in crops), one primer pair may amplify **two or more chromosomes at once**, producing confusing extra peaks or false heterozygosity.
2. **Cryptic Size Homoplasy (identical length, different DNA sequence):**
   * **Type 1 (Indel compensation):** The SSR repeat expands or shrinks (e.g., `-6 bp`), while an insertion of the exact opposite size (`+6 bp`) occurs in the flanking DNA. Both alleles measure the exact same length!
   * **Type 2 (Compound motif shift):** A single point mutation at the boundary between two neighboring repeats shifts `(CTT)5(CTC)6` into `(CTT)4(CTC)7` — total length stays unchanged.
   * **Type 3 (Hidden sequence SNPs):** A substitution breaks the tandem repeat (e.g., `AAT → AGT`) or alters the flanking sequence without changing amplicon length by a single base pair.

**SSR-Scope** tests any number of SSR primer pairs across any number of whole-genome assemblies *in silico* before wet-lab work, flags paralogs and hidden homoplasy, calculates standard genetic informativeness indices ($N_a$, $H_e$, $\text{PIC}$, $PI_{\text{hom}}$, $PI_{\text{HW}}$), and automatically draws publication-ready alignment figures.

---

## Quick Start in 4 Simple Steps (No Path Typing Needed)

You do **not** need to type long file paths or know programming. `ssr_scope.py` automatically works right inside the folder where you place it.

### Step 1. Download and install dependencies (one-time setup)
Download `ssr_scope.py` and `requirements.txt` into any folder on your computer (for example, `My_SSR_Check/`), then install the required Python packages once:
```bash
pip install -r requirements.txt
```
*(Optional, recommended for large panels: install [MAFFT](https://mafft.cbrc.jp/alignment/software/) via `brew install mafft` on macOS or `sudo apt install mafft` on Linux. If MAFFT is not installed, SSR-Scope automatically uses its built-in aligner.)*

### Step 2. First run — automatic folder creation
Double-click / run `ssr_scope.py` in PyCharm, VS Code, or terminal from its folder:
```bash
python3 ssr_scope.py
```
On the first launch, SSR-Scope automatically creates four neat folders right next to the script:
```text
My_SSR_Check/
├── ssr_scope.py
├── 01_genomes/               <-- Drop your genome FASTA files here (.fna / .fa / .fasta / .gz)
├── 02_primers/               <-- Drop your primer table here (.xlsx / .tsv / .csv)
│   └── primers_TEMPLATE.xlsx     (Ready-to-edit Excel template created automatically!)
├── 03_reference_sequences/   <-- (Optional) Drop clone/GenBank FASTA sequences here
└── 04_results/               <-- All Excel reports, alignments, and figures appear here
```

### Step 3. Drop your files into the folders
1. **Genomes:** Copy as many genome assemblies as you want (2, 10, 50, or more) into **`01_genomes/`**.
2. **Primers:** Copy your Excel (`.xlsx`), `.tsv`, or `.csv` primer table into **`02_primers/`** (or simply edit `primers_TEMPLATE.xlsx` and rename it to `my_primers.xlsx`).

Your primer table only needs **3 columns** (`Motif` and `Reference` are optional):

| ID | F_Primer | R_Primer | Motif | Reference |
|---|---|---|---|---|
| `SSR_M01` | `GTCAGTCAGCTAGCATGCTA` | `CATGCATGCATGCTAGCTAG` | `GA` | `Demo Panel` |
| `SSR_M02` | `CGATCGATCGTACGTACGAT` | `TGCATGCATGCATACGATCG` | `CTT/CTC` | `Demo Panel` |
| `SSR_M03` | `ACGTACGTAGCTGATCGTAC` | `GCTAGCTAGCTACGATCGTA` | `AAT` | `Demo Panel` |

*(Tip: If you don't want to use subfolders, you can even drop the genomes and primer table directly next to `ssr_scope.py` — the script will still find them automatically!)*

### Step 4. Run `ssr_scope.py` again and open `04_results/`
```bash
python3 ssr_scope.py
```
When the run finishes, open **`04_results/`**:
* **`SSR_Scope_Report.xlsx`** — ready-to-read Excel report with marker quality, copy number, $N_a$, $H_e$, $\text{PIC}$, and homoplasy flags.
* **`Homoplasy_Figures/`** — publication-grade **300 DPI PNG + vector PDF** illustrations for every detected case.
* **`Alignments_FASTA/`** — aligned DNA sequences (`.fasta`) you can open directly in SnapGene, Jalview, MEGA, or Geneious.

---

## What the Results Look Like (Illustrative Demo Dataset)

To show how SSR-Scope evaluates a marker panel, below is an example run on a **fictional model crop panel** of 12 cultivars (*Aurora*, *Boreal*, *Caspian*, *Delta*, *Eridan*, *Flora*, *Helios*, *Mirage*, *Nordic*, *Steppe*, *Vega*, *Zephyr*) and 5 markers (`SSR_M01`–`SSR_M05`).

### 1. Summary Table (`SSR_Scope_Report.xlsx` → `Marker_Summary`)

| Marker_ID | Amplified | Copy_Status | $N_a$ | PIC | Size_Range (bp) | Homoplasy | Homoplasy_Type | Practical Decision |
|---|---|---|---:|---:|---|---|---|---|
| **`SSR_M05`** | 12/12 | Single-Locus | 5 | **0.758** | 85–97 | **No** | `-` | **Keep!** Ideal polymorphic marker |
| **`SSR_M04`** | 12/12 | **Paralog (2 loci)** | 1 | 0.000 | 79 | No | `-` | **Exclude** (amplifies 2 chromosomes) |
| **`SSR_M01`** | 12/12 | Single-Locus | 1 | 0.000 | 126 | **Yes** | `Type1_SSR_Flank_Indel_Comp` | **Flag / Exclude** (±6 bp hidden indel) |
| **`SSR_M02`** | 12/12 | Single-Locus | 1 | 0.000 | 106 | **Yes** | `Type2_Compound_Motif_Shift` | **Flag / Exclude** (±3 bp motif shift) |
| **`SSR_M03`** | 12/12 | Single-Locus | 1 | 0.000 | 88 | **Yes** | `Type3_IntraRepeat_SNP` | **Flag** (hidden SNP breaks repeat) |

### 2. Automatic Visual Diagnostics (`04_results/Homoplasy_Figures/`)

#### Example A — Type 1 Homoplasy (Reciprocal Indel Compensation, `SSR_M01`)
All 12 cultivars yield an identical **126 bp** peak on electrophoresis. SSR-Scope reveals why: *Nordic*, *Steppe*, *Vega*, and *Zephyr* lost 3 repeat units (`−6 bp` in `(GA)8`), which was exactly masked by a `+6 bp` insertion (`CTTACG`) in the flanking region:

![Example Type 1 Indel Compensation](docs/demo_Type1_SSR_M01_126bp.png)

#### Example B — Type 2 Homoplasy (Compound Motif Boundary Shift, `SSR_M02`)
All 12 cultivars produce a **106 bp** fragment, yet a single junction SNP (`T → C` at position 50) converts `(CTT)5(CTC)6` into `(CTT)4(CTC)7` with zero change in amplicon length:

![Example Type 2 Compound Motif Shift](docs/demo_Type2_SSR_M02_106bp.png)

#### Example C — Type 3 Homoplasy (Cryptic Intra-Repeat SNP, `SSR_M03`)
All 12 cultivars appear monomorphic at **88 bp**, while *Steppe*, *Vega*, and *Zephyr* carry a hidden `A → G` substitution interrupting the `(AAT)6` tandem tract:

![Example Type 3 Intra-Repeat SNP](docs/demo_Type3_SSR_M03_88bp.png)

---

## Bonus: Direct Sequence Mode (No Genomes Needed)

Already have Sanger sequencing or extracted amplicon sequences in a `.fasta` file and just want to check them for hidden homoplasy?
1. Leave `01_genomes/` and `02_primers/` empty.
2. Put your `.fasta` file into **`03_reference_sequences/`**.
3. Run `python3 ssr_scope.py` — SSR-Scope will align your sequences, classify homoplasy, and draw the figures automatically.

---

<details>
<summary><b>Advanced Usage (Command-Line Options & Python API for Bioinformaticians)</b></summary>

For automated pipelines, HPC clusters, or selective subsets of markers/genomes, you can pass explicit arguments:

```bash
# Check 3 specific markers across the first 10 genomes in a custom directory
python3 ssr_scope.py \
  --markers path/to/primers.xlsx \
  --marker-ids SSR_M01 SSR_M02 SSR_M05 \
  --genomes-dir path/to/genomes/ \
  --max-genomes 10 \
  --workers 6 \
  --out-dir path/to/output \
  --lang en
```

Or import the OOP classes directly inside Python:

```python
from ssr_scope import AuditConfig, SSRScopeAuditor

config = AuditConfig(
    seed_len=10,
    max_mm_5prime=1,
    relaxed_mm_check=2,
    render_figures=True,
    show_figure_title=False,
)
auditor = SSRScopeAuditor(config)
results = auditor.run(
    out_dir="my_output",
    markers_file="02_primers/my_primers.xlsx",
    genomes_dir="01_genomes/",
)
```

</details>
