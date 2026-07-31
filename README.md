# Protein-DNA Binding Motif Extractor

A lightweight, dependency-free Python tool to extract **structure-verified protein-DNA binding motifs** from docked complex PDB files (e.g. output from [HDOCK](http://hdock.phys.hust.edu.cn/) or [NPDock](http://genesilico.pl/NPDock/)).

Developed as part of a study identifying transcription factor / DNA-interacting candidate proteins bound to the **FSHβ promoter in Japanese quail (*Coturnix japonica*) pituitary**, using a biotin-labelled promoter pulldown followed by GC-MS protein identification.

## What it does

1. Parses atomic coordinates directly from a docked complex PDB file (no Biopython or other dependencies required)
2. Classifies residues as **protein** (standard amino acid codes) or **DNA** (DA/DT/DG/DC), independent of chain ID labelling
3. *(Optional)* Verifies that the DNA sequence used in docking is an exact substring of your real, full-length promoter sequence — protecting against accidentally docking a wrong/template DNA structure
4. Computes the minimum atomic distance between each DNA base and the docked protein
5. Flags DNA bases within a user-defined cutoff (default **5.0 Å**, a standard protein–nucleic acid interface contact distance) as "contact" bases
6. Reports contiguous contact stretches as **putative binding motifs**, mapped to real genomic coordinates when a promoter file is supplied

## Requirements

- Python 3.6+
- No external packages needed (pure standard library)

## Usage

```bash
# Basic usage
python extract_real_motif.py --pdb docked_complex.pdb

# With real promoter verification + automatic genomic coordinate mapping
python extract_real_motif.py --pdb docked_complex.pdb --promoter quail_fshb.fasta

# Custom contact distance cutoff (default 5.0 Å)
python extract_real_motif.py --pdb docked_complex.pdb --cutoff 6.0
```

### Example output

```
Total protein atoms found: 980
DNA chain(s) found: ['S', 'A']

=== DNA chain 'S' (300 bp) ===
tctatacagaagcttagataaagt...
VERIFIED: exact match found in real promoter at position 3201-3500
Contact map (cutoff 5.0 A, UPPERCASE = contact):
tctatacagaagcttagataaagtatttcattgaaactgctatgttgctcagctgctattattctgcaaagactgcTGATAtacaatTtcag...
Extracted real binding motif(s):
  Genomic position 3277-3281: 5'-TGATA-3'  (length 5 bp)
```

## Why structural verification matters

Docking tools sometimes build the DNA structure from a template or placeholder sequence rather than your actual promoter of interest. This script's `--promoter` verification step confirms the docked DNA chain is an **exact match** to your real sequence before reporting any motif — preventing spurious "binding motifs" that don't actually exist in your gene of interest.

## Citation / Methods text

If you use this script in a publication, you can describe the method as:

> Protein-DNA contact analysis was performed on docking models using a custom Python script that parsed atomic coordinates from docked complex PDB files, classified residues as protein or DNA based on standard residue nomenclature, and identified contact bases as those with at least one atom within 5.0 Å of any protein atom. The DNA sequence used in docking was verified against the reference promoter sequence to confirm correct genomic mapping. Contiguous stretches of contact bases were reported as putative binding motifs with corresponding genomic coordinates.

## License

MIT License — see [LICENSE](LICENSE) file.

## Author

Unnati Srivastava
