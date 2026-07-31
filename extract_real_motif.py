#!/usr/bin/env python3
"""
Extract a REAL, structure-verified protein-DNA binding motif from a
docked complex PDB file (HDOCK / NPDock / similar output).

METHOD (for Methods section):
1. Parse ATOM records directly from the PDB file (chain, residue name,
   residue number, x/y/z coordinates).
2. Classify each residue as protein (standard amino acid 3-letter code)
   or DNA (DA/DT/DG/DC), regardless of chain ID label (docking servers
   sometimes reuse chain IDs across protein and DNA strands).
3. (Optional but recommended) Verify the DNA chain used in docking is
   an exact substring of the real promoter sequence, to confirm the
   correct region was docked.
4. For each DNA base, compute the minimum Euclidean distance from any
   of its atoms to any protein atom:
        d = sqrt((x1-x2)^2 + (y1-y2)^2 + (z1-z2)^2)
5. A DNA base is called a "contact" base if this minimum distance is
   <= the cutoff (default 5.0 Angstrom, a standard protein-DNA /
   protein-protein interface contact distance in structural biology).
6. Contiguous runs of contact bases are reported as the putative
   binding motif(s), with real genomic coordinates if you supply the
   position of the docked fragment within the full promoter.

No external dependencies required (pure Python — no Biopython needed).

USAGE:
    python extract_real_motif.py --pdb docked_complex.pdb

    # with real promoter verification + genomic coordinate mapping:
    python extract_real_motif.py --pdb docked_complex.pdb \\
        --promoter quail_fshb.fasta --offset 3201

    # custom distance cutoff:
    python extract_real_motif.py --pdb docked_complex.pdb --cutoff 6.0
"""

import argparse
import math
import re
import os

AA_RESNAMES = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL"
}
DNA_RESNAMES = {"DA": "A", "DT": "T", "DG": "G", "DC": "C"}


def parse_pdb(path):
    """Return (protein_atoms, dna_by_chain) from the first model only."""
    protein_atoms = []
    dna_by_chain = {}  # chain -> {resnum: {"base": X, "atoms": [(x,y,z), ...]}}

    with open(path) as f:
        for line in f:
            if line.startswith("ENDMDL"):
                break
            if not line.startswith("ATOM"):
                continue
            chain = line[21]
            resname = line[17:20].strip()
            resnum = int(line[22:26])
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])

            if resname in AA_RESNAMES:
                protein_atoms.append((x, y, z))
            elif resname in DNA_RESNAMES:
                dna_by_chain.setdefault(chain, {}).setdefault(
                    resnum, {"base": DNA_RESNAMES[resname], "atoms": []}
                )
                dna_by_chain[chain][resnum]["atoms"].append((x, y, z))

    return protein_atoms, dna_by_chain


def dist(a, b):
    return math.sqrt((a[0]-b[0])**2 + (a[1]-b[1])**2 + (a[2]-b[2])**2)


def load_promoter(path):
    with open(path) as f:
        text = f.read()
    return re.sub(r"[^ACGTNacgtn]", "", text).upper()


def verify_chain_in_promoter(chain_seq, promoter_seq):
    if not promoter_seq:
        return None
    idx = promoter_seq.find(chain_seq)
    return idx  # -1 if not found, else 0-based index


def analyze_chain(dna_residues, protein_atoms, cutoff):
    """dna_residues: dict resnum -> {"base":..,"atoms":[...]}. Returns list of (resnum, base, min_dist)."""
    results = []
    for resnum in sorted(dna_residues):
        info = dna_residues[resnum]
        min_d = min(dist(c, p) for c in info["atoms"] for p in protein_atoms)
        results.append((resnum, info["base"], min_d))
    return results


def extract_motifs(results, cutoff, offset=None):
    motifs = []
    current, start = "", None
    for resnum, base, d in results:
        if d <= cutoff:
            if current == "":
                start = resnum
            current += base
        else:
            if current:
                motifs.append((start, current))
                current = ""
    if current:
        motifs.append((start, current))

    for start, motif_seq in motifs:
        if offset is not None:
            g_start = offset + start - 1
            g_end = g_start + len(motif_seq) - 1
            print(f"  Genomic position {g_start}-{g_end}: 5'-{motif_seq}-3'  (length {len(motif_seq)} bp)")
        else:
            print(f"  Local position {start}: 5'-{motif_seq}-3'  (length {len(motif_seq)} bp)")
    return motifs


def main():
    parser = argparse.ArgumentParser(description="Extract real contact-based protein-DNA binding motif from a docked PDB complex")
    parser.add_argument("--pdb", required=True, help="Path to the docked complex PDB file")
    parser.add_argument("--cutoff", type=float, default=5.0, help="Contact distance cutoff in Angstrom (default 5.0)")
    parser.add_argument("--promoter", default=None, help="Path to full promoter FASTA/text file, to verify + map genomic position")
    parser.add_argument("--offset", type=int, default=None, help="1-based genomic start position of the docked DNA fragment within the full promoter (only needed if --promoter not given, or to override auto-detection)")
    args = parser.parse_args()

    pdb_path = args.pdb.strip().strip('"').strip("'")
    protein_atoms, dna_by_chain = parse_pdb(pdb_path)

    print(f"Total protein atoms found: {len(protein_atoms)}")
    print(f"DNA chain(s) found: {list(dna_by_chain.keys())}")

    if not protein_atoms:
        print("No protein atoms detected — check the PDB file.")
        return
    if not dna_by_chain:
        print("No DNA chain detected — check the PDB file.")
        return

    promoter_seq = load_promoter(args.promoter) if args.promoter else None

    for chain_id, residues in dna_by_chain.items():
        seq = "".join(residues[r]["base"] for r in sorted(residues))
        print(f"\n=== DNA chain '{chain_id}' ({len(seq)} bp) ===")
        print(seq)

        offset = args.offset
        if promoter_seq:
            idx = verify_chain_in_promoter(seq, promoter_seq)
            if idx is not None and idx >= 0:
                print(f"VERIFIED: exact match found in real promoter at position {idx+1}-{idx+len(seq)}")
                offset = idx + 1
            elif idx == -1:
                print("WARNING: this DNA chain sequence was NOT found in the given promoter file. "
                      "Results below are NOT confirmed against the real promoter.")

        results = analyze_chain(residues, protein_atoms, args.cutoff)
        seq_display = "".join(b.upper() if d <= args.cutoff else b.lower() for _, b, d in results)
        print(f"Contact map (cutoff {args.cutoff} A, UPPERCASE = contact):")
        print(seq_display)

        print("Extracted real binding motif(s):")
        extract_motifs(results, args.cutoff, offset=offset)


if __name__ == "__main__":
    main()