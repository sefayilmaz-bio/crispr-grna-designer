# CRISPRScope — CRISPR-Cas9 / Cas12a gRNA Designer & Off-Target Specificity Scorer

**Live Demo:** [https://sefayilmaz-bio.github.io/crispr-grna-designer/](https://sefayilmaz-bio.github.io/crispr-grna-designer/)

CRISPRScope is a client-side genome-editing design tool that scans double-stranded target DNA for canonical CRISPR PAM motifs, predicts on-target cleavage efficiency using Doench (2016)-inspired positional and biophysical features, quantifies off-target cleavage risk against target and paralog/pseudogene sequences via the Hsu–Zhang (2013) MIT mismatch model, and generates ready-to-order cloning oligonucleotides.

---

## Features

- **Multi-Nuclease PAM Scanning (`+` & `−` Strands)**:
  - **SpCas9** (`5'-[20 nt]-NGG`, plus non-canonical `NAG` off-target awareness)
  - **SpCas9-NG** (`5'-[20 nt]-NGN`)
  - **SaCas9** (`5'-[21 nt]-NNGRRT`)
  - **Cas12a / Cpf1** (`5'-TTTV-[23 nt]`, 5'-proximal seed region)
- **On-Target Activity Model (0–100)**: Combines optimal GC% window (45–65%), PAM-proximal nucleotide preferences (Doench 2016), 8-nt seed GC balance, U6 RNA Pol III termination (`TTTT`) detection, G-quadruplex/homopolymer flags, internal hairpin check, and Cas9 tracrRNA scaffold complementarity.
- **MIT Off-Target Specificity Engine**: Scans both the target sequence and an optional paralog/pseudogene reference sequence for all PAM-adjacent sites with $\le 4$ mismatches, displaying base-by-base mismatch alignments.
- **Ready-to-Order Cloning Oligos**: Automatically formats BbsI (`pX330`/`pX459`) or Cas12a `crRNA` oligos, prepending a 5'-`G` when required for U6 transcription initiation.
- **Interactive Double-Strand Cleavage Map (HTML5 Canvas)**: Clickable tracks color-coded by composite score with cleavage-site crosshairs.
- **Built-in Real-World Clinical Presets**:
  - Human *HBB* sickle-cell locus vs. *HBD* ($\delta$-globin) paralog off-target benchmark
  - Human *BRCA1* Exon 11 vs. *BRCA1P1* homologous decoy
  - Human *PCSK9* Exon 1–2 editing window
- **One-Click Exports**: Download ranked gRNAs + cloning oligos as `CSV`, top spacers as `FASTA`, and the cleavage map as `PNG`.

---

## Scientific Methodology & Formulas

### 1. Hsu–Zhang (2013) MIT Pairwise Off-Target Score

Given a guide spacer and a candidate off-target locus with $m \in \{1, 2, 3, 4\}$ mismatches at positions $M = \{p_1, \dots, p_m\}$ (indexed $1 \dots 20$ from PAM-distal to PAM-proximal) and published mismatch disruption weights $W_p$ (Hsu et al., 2013, *Nature Biotechnology*):

$$S_{\text{pair}} = P_{\text{PAM}} \cdot \left(\prod_{p \in M} (1 - W_p)\right) \cdot \frac{1}{\frac{19 - \bar{d}}{19}\cdot 4 + 1} \cdot \frac{1}{m^2}$$

where $\bar{d}$ is the mean pairwise distance between mismatches (with $\bar{d} = 19$ for $m = 1$) and $P_{\text{PAM}} = 1.0$ for canonical `NGG` ($0.25$ for non-canonical `NAG`).

### 2. Aggregate Specificity & Composite Guide Score

Aggregating across all detected off-target sites $i$:

$$S_{\text{spec}} = \frac{100}{1 + 4.5 \sum_i S_{\text{pair}, i}}$$

Guides are ranked by a weighted composite score combining on-target activity and specificity:

$$S_{\text{comp}} = 0.55\,S_{\text{on}} + 0.45\,S_{\text{spec}}$$

---

## Running Locally

Open `index.html` in a browser or serve locally:

```bash
python -m http.server 8000
```

## License

MIT License — developed by Sefa Yılmaz (`sefayilmaz-bio`).
