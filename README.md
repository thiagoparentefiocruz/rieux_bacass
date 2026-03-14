# Bacass @ Rieux CLI Wrapper

[![DOI](https://zenodo.org/badge/1181866717.svg)](https://doi.org/10.5281/zenodo.19023342)

A custom command-line interface (CLI) wrapper designed to orchestrate the `nf-core/bacass` bacterial assembly pipeline specifically for Nanopore sequencing data on the Rieux High-Performance Computing (HPC) cluster.

This tool automates input formatting, SLURM job submission, and consolidates critical quality control metrics (QUAST, Minimap2, NanoPlot) into a unified summary table, perfectly formatted for downstream visualization with the `bpp` R package.

## 🚀 Features

* **Automated Input Formatting:** Instantly prepares Nanopore FASTQ directories for strict nf-core/bacass requirements.
* **HPC & SLURM Integration:** Optimizes resource allocation on the Rieux cluster for heavy assembly and polishing tasks, handling node architecture seamlessly.
* **Results Consolidation:** Automatically parses complex pipeline outputs to extract raw vs. processed reads, mapping rates, depth, and assembly N50 into a single `all_samples_summary.tsv`.
* **BPP Ready:** Outputs are natively tailored to be ingested directly by the Bacass Post Processing (`bpp`) R package for dynamic, publication-ready visualizations.

## ⚙️ Install

A. Download the tool from GitHub:
```bash
git clone [https://github.com/thiagoparentefiocruz/rieux_bacass.git](https://github.com/thiagoparentefiocruz/rieux_bacass.git) ~/rieux_bacass
```

B. Grant execution permissions:
```bash
chmod +x ~/rieux_bacass/rieux_bacass.sh
```

C. Add to your PATH (Optional, for global access):
```bash
echo 'export PATH="$HOME/rieux_bacass:$PATH"' >> ~/.bashrc
source ~/.bashrc
```

🛠️ Usage
Run the wrapper specifying your input directory and desired assembly parameters (e.g., minimum read length):
```bash
rieux_bacass.sh \
  --fastq-dir /path/to/nanopore/fastqs/ \
  --outdir /path/to/results/ \
  --min-length 1000
```

📄 Citation
If you use this wrapper in your research or for the Rieux HPC, please cite it using the DOI: 10.5281/zenodo.19023342 and the original nf-core/bacass publication.
