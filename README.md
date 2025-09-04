# CLI-bioinformatics

A Python command-line interface (CLI) tool for DNA and protein sequence analysis.  
Developed step-by-step as a project to learn Python for bioinformatics workflows.

---

## ✨ Features
- **FASTA parsing** using [Biopython](https://biopython.org)
- **GC content** calculation
- **Reverse complement** of DNA sequences
- **Translation** of DNA → protein
- **Codon usage table**
  - Sort alphabetically or by frequency (`--sort alpha|count`)
  - Export results to **CSV** (`--csv file.csv`)
- **Text output** (`--output file.txt`)
- **Codon usage bar chart** (`--plot codons.png`)
  - With frequency labels on bars
- Clean and modular code structure with clear functions

---

## 🛠️ Installation
Clone the repo and install requirements:

```bash
git clone https://github.com/<your-username>/CLI-bioinformatics.git
cd CLI-bioinformatics
pip install -r requirements.txt
