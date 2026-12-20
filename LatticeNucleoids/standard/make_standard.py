#!/usr/bin/env python3
"""
Writes the lattice nucleoid of a frame in two standard formats, from this repository's own files:

  MG_<frame>_nucleoid.fofct.csv   the chromosome's path as a 4DN FOF-CT core table (chromatin tracing), one bead a row:
                                  Spot_ID, Trace_ID, X, Y, Z (nm, the cellPACK model's frame), Chrom, Chrom_Start,
                                  Chrom_End (0-based, half-open, as BED)
  MG_<frame>_transcripts.tsv      the frame's transcription state a gene, by ordered locus tag: transcripts (mRNA +
                                  nascent), mrna, nascent (active RNA polymerases), ribosomes (on the gene's mRNAs)
  MG_<frame>_dna_units.fofct.csv  every DNA unit (one base pair) of the atomic model on the genome: Spot_ID = the
  MG_<frame>_rna_units.fofct.csv  every RNA unit (one nucleotide) of the atomic model on the genome: Spot_ID = the
                                  model's operator id, Trace_ID = the DNA fibre (NU01..NU04) or the transcript
                                  (nascent-TU_003-0, mRNA-TU_003-2); X, Y, Z in nm (Angstrom / 10) as above

Inputs (paths relative to the repository root):
  Models/cellpack_<complex frame>_curated.pdb       the bead model: its DNA residue BAR, 58,000 beads in genome order
  LatticeNucleoids/MG_<frame>_<complex frame>_1apr21.csv   the Whole Cell model's state used to build the nucleoid
  Scripts/input_files/S3K-Transcription units.csv  transcription units to genes (Karr et al. 2012, Table S3K)

The bead i (0-based) covers base pairs [i*G/N, (i+1)*G/N) of NC_000908.2 (G = 580,076 bp, N = 58,000 beads: 10 bp a
bead, as make_mRNA.f writes them), forward, bead 0 at base pair 1. Checked: 71 of the frame's 73 RNA polymerases lie
within 200 bp of the bead nearest them (median 42 bp).

The two unit tables need the atomic model and the genome, which are not in this repository:
  --bcif   MG_<frame>_cellpack_atom_instances.bcif   (BinaryCIF; operators, template atoms, assembly generation)
  --genome NC_000908.gbk                             (GenBank flat file of NC_000908.2, for the sequence)
and the packages numpy and msgpack. Without both options only the first two files are written. See README.md for
how the units are mapped and what was verified.

Usage: python3 make_standard.py <repo root> 1184 1189 [--bcif FILE --genome FILE]
Standard library only, except for the unit tables (numpy, msgpack).
"""
import collections
import csv
import os
import re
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


# ---- the atomic model's units: one row a DNA base pair (operator) and a RNA nucleotide (operator) -------------------

DNA_FIBRES = ('NU01', 'NU02', 'NU03', 'NU04')  # bases A, T, G, C; each is paired with a chain of its own (NU11..NU14)
RNA_FIBRES = ('NV01', 'NV02', 'NV03', 'NV04')  # bases A, U, G, C
DNA_BASES, RNA_BASES = 'ATGC', 'AUGC'


def read_genome(path):
    seq, on = [], False
    with open(path) as f:
        for line in f:
            if line.startswith('ORIGIN'):
                on = True
            elif line.startswith('//'):
                on = False
            elif on:
                seq.append(re.sub(r'[^acgt]', '', line.lower()))
    g = ''.join(seq).upper()
    if len(g) != GENOME_LENGTH:
        raise SystemExit('expected %d bp, read %d' % (GENOME_LENGTH, len(g)))
    return g


def read_bcif(path):
    """The BinaryCIF categories as {category: {column: decoded numpy array / list}} (all the encodings the file uses)."""
    import msgpack
    import numpy as np

    def dec(col):
        d = col['data']
        data = d['data']
        for enc in reversed(d['encoding']):
            k = enc['kind']
            if k == 'ByteArray':
                dt = {1: 'i1', 2: 'i2', 3: 'i4', 4: 'u1', 5: 'u2', 6: 'u4', 32: 'f4', 33: 'f8'}[enc['type']]
                data = np.frombuffer(data, dtype='<' + dt)
            elif k == 'FixedPoint':
                data = np.asarray(data, dtype='f8') / enc['factor']
            elif k == 'IntervalQuantization':
                data = enc['min'] + (enc['max'] - enc['min']) * np.asarray(data) / (enc['numSteps'] - 1)
            elif k == 'RunLength':
                a = np.asarray(data)
                data = np.repeat(a[0::2], a[1::2])
            elif k == 'Delta':
                a = np.asarray(data, dtype='i8').copy()
                a[0] += enc['origin']
                data = np.cumsum(a)
            elif k == 'IntegerPacking':
                a = np.asarray(data, dtype='i8')
                bs, up = enc['byteCount'], enc['isUnsigned']
                lim = (1 << (8 * bs)) - 1 if up else (1 << (8 * bs - 1)) - 1
                lo = 0 if up else -(1 << (8 * bs - 1))
                out, acc = [], 0
                for v in a:
                    acc += int(v)
                    if (v != lim) if up else (v != lim and v != lo):
                        out.append(acc)
                        acc = 0
                data = np.array(out)
            elif k == 'StringArray':
                st = enc['stringData']
                offs = dec({'data': {'data': enc['offsets'], 'encoding': enc['offsetEncoding']}})
                strs = [st[offs[i]:offs[i + 1]] for i in range(len(offs) - 1)]
                idx = dec({'data': {'data': data, 'encoding': enc['dataEncoding']}})
                data = [strs[i] if i >= 0 else None for i in idx]
            else:
                raise SystemExit('unsupported BinaryCIF encoding ' + k)
        return data

    with open(path, 'rb') as f:
        raw = msgpack.unpackb(f.read(), raw=False)
    out = {}
    for blk in raw['dataBlocks']:
        for c in blk['categories']:
            out[c['name'].lstrip('_')] = {col['name']: dec(col) for col in c['columns']}
    return out


class Model:
    """The atomic model's operators: unit position = R . (the template's centre) + t, Angstrom."""

    def __init__(self, path):
        import numpy as np
        self.np = np
        d = read_bcif(path)
        ol = d['pdbx_struct_oper_list']
        self.row = {int(i): k for k, i in enumerate(ol['id'])}
        self.R = np.stack([np.stack([np.asarray(ol['matrix[%d][%d]' % (i, j)], float) for j in (1, 2, 3)], 1)
                           for i in (1, 2, 3)], 1)
        self.t = np.stack([np.asarray(ol['vector[%d]' % i], float) for i in (1, 2, 3)], 1)
        a = d['atom_site']
        chain = np.array(a['label_asym_id'])
        xyz = np.stack([np.asarray(a['Cartn_' + k], float) for k in 'xyz'], 1)
        self.centre = {c: xyz[chain == c].mean(0) for c in set(chain.tolist()) if c.startswith(('NU', 'NV'))}
        ag = d['pdbx_struct_assembly_gen']
        self.ops = {}  # chain -> (first, last operator id, the chains sharing the range)
        for asyms, expr in zip(ag['asym_id_list'], ag['oper_expression']):
            m = re.fullmatch(r'\((\d+)-(\d+)\)', expr)
            if m:
                ids = asyms.split(',')
                for c in ids:
                    if c.startswith(('NU', 'NV')):
                        self.ops[c] = (int(m.group(1)), int(m.group(2)), ids)

    def positions(self, first, last, centre):
        """(n, 3) Angstrom of operators first..last (inclusive; every id must exist)."""
        np = self.np
        k = np.array([self.row[i] for i in range(first, last + 1)])
        return np.einsum('nij,j->ni', self.R[k], centre) + self.t[k]


def bas_chains(pdb_path):
    """The RNA beads (residue BAS) of the bead model, chains separated by TER: a list of bead counts."""
    out, cur = [], None
    with open(pdb_path) as f:
        for line in f:
            if line.startswith('TER'):
                cur = None
            elif line.startswith(('ATOM', 'HETATM')) and line[17:20] == 'BAS':
                if cur is None:
                    cur = [0]
                    out.append(cur)
                cur[0] += 1
    return [c[0] for c in out]


def transcripts(state_csv, tu_csv, n_beads):
    """The 137 transcripts in the bead model's chain order: the nascent ones (active RNA polymerases with a transcript,
    CSV order) then the mRNAs (CSV order). Each: (kind, index, TU, TU coordinate, number of nucleotides)."""
    tus = {}
    with open(tu_csv, encoding='utf-8-sig') as f:
        for r in csv.reader(f):
            if r and r[0].startswith('TU_'):
                tus[r[0]] = int(r[4])
    nascent, mrna = [], []
    with open(state_csv) as f:
        for r in csv.reader(f):
            if r and r[0] == 'RNA_POLYMERASE' and int(r[4]) > 0:
                nascent.append('TU_%03d' % int(r[5]))
            elif r and r[0] == 'mRNA':
                mrna.append((int(r[1]), r[2]))
    items = [('nascent', i, t) for i, t in enumerate(nascent)] + [('mRNA', i, t) for i, t in mrna]
    if len(items) != len(n_beads):
        raise SystemExit('%d transcripts, %d RNA chains in the bead model' % (len(items), len(n_beads)))
    # a chain holds 10 nucleotides a bead, as the atomic model does: 224,980 nucleotides in all
    return [(k, i, t, tus[t], 10 * b) for (k, i, t), b in zip(items, n_beads)]


def fofct_header(f, source, what):
    f.write('##FOF-CT_version=v0.1\n')
    f.write('##Table_namespace=4dn_FOF-CT_core\n')
    f.write('##genome_assembly=GCF_000027325.1 (Mycoplasma genitalium G37, %s.2)\n' % GENOME)
    f.write('##XYZ_unit=nm\n')
    f.write('#Software_Title: LatticeNucleoids (D. S. Goodsell), relaxed in cellPACK; converted by make_standard.py\n')
    f.write('#Software_Type: model, simulated\n')
    f.write('#Software_Authors: Maritan M, Autin L, Karr J, Covert MW, Olson AJ, Goodsell DS\n')
    f.write('#Publication: J Mol Biol 2022;434(2):167351. doi:10.1016/j.jmb.2021.167351\n')
    f.write('#Source: %s\n' % source)
    f.write('#Frame: the cellPACK model\'s own, Angstrom / 10: Spot_ID is the operator id of the atomic model\n')
    f.write('#%s\n' % what)
    f.write('##columns=(Spot_ID, Trace_ID, X, Y, Z, Chrom, Chrom_Start, Chrom_End)\n')


def write_dna_units(path, model, genome, bcif_name):
    np = model.np
    rows = []
    for fibre, base in zip(DNA_FIBRES, DNA_BASES):
        first, last, ids = model.ops[fibre]
        partner = [c for c in ids if c.startswith('NU1')]
        if len(partner) != 1:
            raise SystemExit('expected one paired chain with %s' % fibre)
        # NU01..NU04 and their pairing chains NU11..NU14 share the operators: one operator is one base pair
        centre = (model.centre[fibre] + model.centre[partner[0]]) / 2
        pos = model.positions(first, last, centre) / 10
        bp = [m.start() for m in re.finditer(base, genome)]  # 0-based, forward: unit k is the k-th base of its type
        if last - first + 1 > len(bp):
            raise SystemExit('%s: more units than %ss in the genome' % (fibre, base))
        for j in range(last - first + 1):
            rows.append((first + j, fibre, pos[j], bp[j]))
    with open(path, 'w', newline='\n') as f:
        fofct_header(f, '%s, the %d base-pair units of fibres %s (paired chains NU11..NU14 share their operators); '
                     'genome NC_000908.2' % (bcif_name, len(rows), '/'.join(DNA_FIBRES)),
                     'Chrom_Start, Chrom_End: 0-based, half-open (BED); unit k of a fibre is the k-th base of its type '
                     '(NU01 A, NU02 T, NU03 G, NU04 C) along the forward strand; X, Y, Z: the base pair\'s centre')
        for op, fibre, p, b in sorted(rows):
            f.write('%d,%s,%.1f,%.1f,%.1f,%s,%d,%d\n' % (op, fibre, p[0], p[1], p[2], GENOME, b, b + 1))
    return len(rows)


def write_rna_units(path, model, genome, trs, bcif_name):
    """Unit k of a fibre is the k-th nucleotide of its type in the concatenation of the transcripts' sequences, in the
    bead model's chain order. A transcript is the genome's forward-strand sequence from the TU's coordinate (read as a
    0-based index), as many nucleotides as the chain has (10 a bead), whatever the TU's direction (T -> U)."""
    seq, meta = [], []
    for kind, idx, tu, coord, n in trs:
        for i in range(n):
            g = (coord + i) % GENOME_LENGTH
            seq.append(genome[g])
            meta.append((g, '%s-%s-%d' % (kind, tu, idx)))
    seq = ''.join(seq).replace('T', 'U')
    rows = []
    for fibre, base in zip(RNA_FIBRES, RNA_BASES):
        first, last, _ = model.ops[fibre]
        units = [i for i, c in enumerate(seq) if c == base]
        if len(units) != last - first + 1:
            raise SystemExit('%s: %d nucleotides of %s in the transcripts, %d operators' % (fibre, len(units), base, last - first + 1))
        pos = model.positions(first, last, model.centre[fibre]) / 10
        for j, u in enumerate(units):
            rows.append((first + j, meta[u][1], pos[j], meta[u][0]))
    with open(path, 'w', newline='\n') as f:
        fofct_header(f, '%s, the %d nucleotide units of fibres %s; transcripts of the Whole Cell model frame (%d nascent, '
                     '%d mRNA), 10 nucleotides a bead of the bead model\'s residue BAS' % (
                         bcif_name, len(rows), '/'.join(RNA_FIBRES),
                         sum(t[0] == 'nascent' for t in trs), sum(t[0] == 'mRNA' for t in trs)),
                     'Chrom_Start, Chrom_End: 0-based, half-open (BED): the genome base the nucleotide\'s type and '
                     'position come from (forward strand; the model reads reverse-strand transcription units forward too); '
                     'Trace_ID: nascent-<TU>-<RNA polymerase ordinal> or mRNA-<TU>-<mRNA id>')
        for op, tid, p, g in sorted(rows):
            f.write('%d,%s,%.1f,%.1f,%.1f,%s,%d,%d\n' % (op, tid, p[0], p[1], p[2], GENOME, g, g + 1))
    return len(rows)


def main(root, frame, cframe, bcif=None, genome_path=None):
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
    if bcif and genome_path:
        genome = read_genome(genome_path)
        model = Model(bcif)
        name = os.path.basename(bcif)
        n = write_dna_units(os.path.join(here, 'MG_%s_dna_units.fofct.csv' % frame), model, genome, name)
        pdb = os.path.join(root, 'Models', 'cellpack_%s_curated.pdb' % cframe)
        trs = transcripts(os.path.join(root, 'LatticeNucleoids', 'MG_%s_%s_1apr21.csv' % (frame, cframe)),
                          os.path.join(root, 'Scripts', 'input_files', 'S3K-Transcription units.csv'), bas_chains(pdb))
        m = write_rna_units(os.path.join(here, 'MG_%s_rna_units.fofct.csv' % frame), model, genome, trs, name)
        print('frame %s: %d DNA units, %d RNA units' % (frame, n, m))


if __name__ == '__main__':
    args = sys.argv[1:]
    opts = {}
    for k in ('--bcif', '--genome'):
        if k in args:
            i = args.index(k)
            opts[k[2:]] = args[i + 1]
            del args[i:i + 2]
    main(*args[:3], bcif=opts.get('bcif'), genome_path=opts.get('genome'))
