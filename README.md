# Genomic complexity of DNA in space vs. Earth

**MSc thesis, MSc in Bioinformatics, Universitat de València (grade 9.8/10).**
Author: **Rubén Ballester Robles** · Supervisors: Juli Peretó Magraner (UV) and Javier Buceta Fernández (i2SysBio, CSIC–UV)

🇪🇸 *Versión completa en español: [README.es.md](README.es.md)*

---

## TL;DR

| | |
|---|---|
| **Question** | Does storing and sequencing DNA aboard the International Space Station leave a detectable signature in its **genomic complexity**? |
| **Data** | Public NASA GeneLab/OSDR study [OSD-84](https://osdr.nasa.gov/bio/repo/data/studies/OSD-84): Oxford Nanopore MinION reads from **3 missions**, *Flight* vs. *Ground*. |
| **Approach** | NGS pipeline (minimap2 → SAMtools → BCFtools → consensus, Flye assembly) plus a **3,000-line Python tool** computing **4 k-mer complexity metrics** (Shannon entropy, Genome Signature, Biobit, IEPWRMkmer) against **paired random controls** matched by length and composition. Two levels: whole metagenomic reads and *E. coli* K-12 MG1655 consensus genomes. |
| **Result** | **Robust negative result**: no complexity differences attributable to spaceflight; differences appear only at the level of point variants. |
| **Open science** | Code under MIT licence; the **6 consensus genomes** are archived on Zenodo: [10.5281/zenodo.21242575](https://doi.org/10.5281/zenodo.21242575). |

## Why it matters

Long-duration missions need to know whether genetic material stays reliable in space. A well-controlled negative result is useful: it shows that, with these data, storage and sequencing in orbit do not distort genome-level complexity, and it separates real biological signal from background noise with random controls.

## Repository contents

- `TFM.py` — main script: FASTQ/FASTA reading, k-mer counting, the four complexity metrics, random controls and export of figures and CSV tables.
- `requirements.txt` — Python dependencies.
- `README.es.md` — full documentation in Spanish, including every command used to build the consensus genomes.

## Pipeline

```bash
# 1. Align nanopore reads to E. coli K-12 MG1655 (NC_000913.3)
minimap2 -ax map-ont ecoli_K12_MG1655.fasta sample.fastq | samtools sort -o sample_ecoli.bam
samtools index sample_ecoli.bam

# 2. Joint variant calling (Ground + Flight of the same date)
bcftools mpileup -f ecoli_K12_MG1655.fasta ground_ecoli.bam flight_ecoli.bam \
  | bcftools call -mv -Oz -o variants.vcf.gz

# 3. Consensus genome per sample
bcftools consensus -f ecoli_K12_MG1655.fasta -s sample variants.vcf.gz > consensus_sample.fasta

# 4. Complexity analysis (edit data paths and seed at the bottom of TFM.py)
pip install -r requirements.txt
python TFM.py
```

You can skip steps 1–3 by downloading the consensus genomes from [Zenodo](https://doi.org/10.5281/zenodo.21242575). Random seed: `42`.

## Limitations and scope

- **One public study, few replicates.** All data come from NASA OSD-84 (3 missions, *Flight* vs. *Ground*). The negative result means *no detectable effect with these data*, not proof that spaceflight has no effect.
- **Reference-guided consensus genomes.** The *E. coli* consensus genomes are built with `bcftools consensus` on NC_000913.3, so they capture point variants and small indels but not large structural rearrangements.
- **Script, not package.** `TFM.py` has no command-line interface: data paths and the random seed are edited at the bottom of the file. There is no automated test suite in this repository yet.

## Stack

Python 3.11+ · NumPy · pandas · SciPy · Matplotlib · Biopython · minimap2 · SAMtools · BCFtools · Flye

## How to cite

> Ballester Robles, R. (2026). *Análisis comparativo de la complejidad genómica en condiciones de espacio y Tierra*. MSc thesis, Universitat de València.
>
> Ballester Robles, R. (2026). *Genomas consenso de Escherichia coli K-12 MG1655 derivados del estudio OSD-84*. Zenodo. https://doi.org/10.5281/zenodo.21242575

## Licence

MIT, see [`LICENSE`](LICENSE).

---
**Contact:** [robles0202.github.io](https://robles0202.github.io) · rubaro@alumni.uv.es
