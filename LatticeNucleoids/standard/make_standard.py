#!/usr/bin/env python3
"""
Writes the lattice nucleoid of a frame in two standard formats, from this repository's own files:

  MG_<frame>_nucleoid.fofct.csv   the chromosome's path as a 4DN FOF-CT core table (chromatin tracing), one bead a row:
                                  Spot_ID, Trace_ID, X, Y, Z (nm, the cellPACK model's frame), Chrom, Chrom_Start,
                                  Chrom_End (0-based, half-open, as BED)
  MG_<frame>_transcripts.tsv      the frame's transcription state a gene, by ordered locus tag: transcripts (mRNA +
                                  nascent), mrna, nascent (active RNA polymerases), ribosomes (on the gene's mRNAs)

Inputs (paths relative to the repository root):
  Models/cellpack_<complex frame>_curated.pdb       the bead model: its DNA residue BAR, 58,000 beads in genome order
  LatticeNucleoids/MG_<frame>_<complex frame>_1apr21.csv   the Whole Cell model's state used to build the nucleoid
  Scripts/input_files/S3K-Transcription units.csv  transcription units to genes (Karr et al. 2012, Table S3K)

The bead i (0-based) covers base pairs [i*G/N, (i+1)*G/N) of NC_000908.2 (G = 580,076 bp, N = 58,000 beads: 10 bp a
bead, as make_mRNA.f writes them), forward, bead 0 at base pair 1. Checked: 71 of the frame's 73 RNA polymerases lie
within 200 bp of the bead nearest them (median 42 bp).

Usage: python3 make_standard.py <repo root> 1184 1189
Standard library only.
"""
import collections
import csv
import os
import sys

GENOME = 'NC_000908'  # NC_000908.2, Mycoplasma genitalium G37, 580,076 bp, circular
GENOME_LENGTH = 580076


def beads(pdb_path):
    out = []
    with open(pdb_path) as f:
        for line in f:
            if line.startswith(('ATOM', 'HETATM')) and line[17:20] == 'BAR':
                out.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
    return out


def write_fofct(path, frame, cframe, xyz):
    n = len(xyz)
    with open(path, 'w', newline='\n') as f:
        f.write('##FOF-CT_version=v0.1\n')
        f.write('##Table_namespace=4dn_FOF-CT_core\n')
        f.write('##genome_assembly=GCF_000027325.1 (Mycoplasma genitalium G37, %s.2)\n' % GENOME)
        f.write('##XYZ_unit=nm\n')
        f.write('#Software_Title: LatticeNucleoids (D. S. Goodsell), relaxed in cellPACK; converted by make_standard.py\n')
        f.write('#Software_Type: model, simulated\n')
        f.write('#Software_Authors: Maritan M, Autin L, Karr J, Covert MW, Olson AJ, Goodsell DS\n')
        f.write('#Publication: J Mol Biol 2022;434(2):167351. doi:10.1016/j.jmb.2021.167351\n')
        f.write('#Source: Models/cellpack_%s_curated.pdb, residue BAR (%d beads, %g bp a bead); '
                'Whole Cell model frame %s (monomers) / %s (complexes)\n' % (cframe, n, GENOME_LENGTH / n, frame, cframe))
        f.write('#Frame: the cellPACK model\'s own (cellpack_atom_instances_%s_*.bcif), Angstrom / 10\n' % cframe)
        f.write('#Chrom_Start, Chrom_End: 0-based, half-open (BED); one closed circle, bead 0 at base pair 1, forward\n')
        f.write('##columns=(Spot_ID, Trace_ID, X, Y, Z, Chrom, Chrom_Start, Chrom_End)\n')
        for i, (x, y, z) in enumerate(xyz):
            s, e = i * GENOME_LENGTH // n, (i + 1) * GENOME_LENGTH // n
            f.write('%d,1,%.2f,%.2f,%.2f,%s,%d,%d\n' % (i + 1, x / 10, y / 10, z / 10, GENOME, s, e))


def transcription_units(path):
    tu = {}
    with open(path, encoding='utf-8-sig') as f:
        for r in csv.reader(f):
            if r and r[0].startswith('TU_'):
                tu[r[0]] = [g.strip() for g in r[3].split(',') if g.strip()]
    return tu


def write_transcripts(path, frame, cframe, state_csv, tu):
    mrna, nascent, ribo = collections.Counter(), collections.Counter(), collections.Counter()
    with open(state_csv) as f:
        for r in csv.reader(f):
            if not r:
                continue
            if r[0] == 'mRNA':
                mrna[r[2]] += 1
            elif r[0] == 'RIBOSOME':
                ribo[r[2]] += 1
            elif r[0] == 'RNA_POLYMERASE' and r[1].strip().isdigit() and int(r[1]) > 0:
                t = r[5].strip()
                if t.isdigit() and int(t) > 0:
                    nascent['TU_%03d' % int(t)] += 1
    unknown = sorted((set(mrna) | set(nascent) | set(ribo)) - set(tu))
    if unknown:
        raise SystemExit('transcription units not in the table: %s' % unknown)

    def per_gene(c):
        g = collections.Counter()
        for t, k in c.items():
            for gene in tu[t]:
                g[gene] += k
        return g

    m, n, rb = per_gene(mrna), per_gene(nascent), per_gene(ribo)
    genes = sorted({g for gs in tu.values() for g in gs})
    with open(path, 'w', newline='\n') as f:
        f.write('# Mycoplasma genitalium G37 (%s.2): the transcription state of Whole Cell model simulation 1-1 '
                '(Karr et al. 2012, Cell 150:389), frame %s (monomers) / %s (complexes),\n' % (GENOME, frame, cframe))
        f.write('# as used to build the lattice nucleoid of Maritan et al. 2022 (LatticeNucleoids/MG_%s_%s_1apr21.csv). '
                'A gene counts each molecule of its transcription unit (Table S3K).\n' % (frame, cframe))
        f.write('# transcripts = mrna + nascent; mrna: free and ribosome-bound mRNAs; nascent: actively transcribing '
                'RNA polymerases; ribosomes: on the gene\'s mRNAs. Evidence: simulated. Totals: %d mRNA, %d nascent, '
                '%d ribosomes.\n' % (sum(mrna.values()), sum(nascent.values()), sum(ribo.values())))
        f.write('locus_tag\ttranscripts\tmrna\tnascent\tribosomes\n')
        for g in genes:
            f.write('%s\t%d\t%d\t%d\t%d\n' % (g, m[g] + n[g], m[g], n[g], rb[g]))
    return len(genes)


def main(root, frame, cframe):
    here = os.path.join(root, 'LatticeNucleoids', 'standard')
    os.makedirs(here, exist_ok=True)
    xyz = beads(os.path.join(root, 'Models', 'cellpack_%s_curated.pdb' % cframe))
    if len(xyz) != 58000:
        raise SystemExit('expected 58,000 DNA beads, read %d' % len(xyz))
    write_fofct(os.path.join(here, 'MG_%s_nucleoid.fofct.csv' % frame), frame, cframe, xyz)
    tu = transcription_units(os.path.join(root, 'Scripts', 'input_files', 'S3K-Transcription units.csv'))
    genes = write_transcripts(os.path.join(here, 'MG_%s_transcripts.tsv' % frame), frame, cframe,
                              os.path.join(root, 'LatticeNucleoids', 'MG_%s_%s_1apr21.csv' % (frame, cframe)), tu)
    print('frame %s: %d beads, %d genes' % (frame, len(xyz), genes))


if __name__ == '__main__':
    main(*sys.argv[1:4])
