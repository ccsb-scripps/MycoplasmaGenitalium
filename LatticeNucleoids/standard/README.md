# Lattice nucleoid in standard formats

The nucleoid of the frame-1184 model and its transcription state, in community formats any genome or mesoscale viewer
can read, written from this repository's own files by `make_standard.py` (Python 3, standard library only):

```bash
python3 LatticeNucleoids/standard/make_standard.py . 1184 1189
```

| File | Format | What |
|---|---|---|
| `MG_1184_nucleoid.fofct.csv` | [4DN FOF-CT](https://fish-omics-format.readthedocs.io) core table (chromatin tracing) | the chromosome's path: 58,000 beads, one closed circle, 10 bp a bead; X, Y, Z in nm in the cellPACK model's frame; `Chrom_Start`/`Chrom_End` 0-based, half-open (BED) on NC_000908.2 |
| `MG_1184_transcripts.tsv` | tab-separated, one gene a row by ordered locus tag | the Whole Cell simulation's state at that frame: `transcripts` (= `mrna` + `nascent`), `mrna`, `nascent` (active RNA polymerases), `ribosomes` on the gene's mRNAs |

## How the beads map to the genome

`Models/cellpack_1189_curated.pdb` holds the DNA as residue `BAR`: 58,000 beads in genome order (consecutive beads
33–52 Å apart, median 35.7 Å, the last closing on the first). make_mRNA.f writes the chromosome as 58,000 beads, so bead
*i* (0-based) covers base pairs [*i*·G/N, (*i*+1)·G/N) with G = 580,076 and N = 58,000, forward from base pair 1.
Checked against the frame's RNA polymerase positions (`MG_1184_1189_1apr21.csv`): 71 of 73 lie within 200 bp of the
bead nearest them, median 42 bp.

In the atomic model (`cellpack_atom_instances_*.bcif`), the DNA is four fibres, one per base: NU01 A (200,507 units),
NU02 T (195,677), NU03 G (92,300), NU04 C (91,506), one unit per base pair. Unit *k* of a fibre is the *k*-th base of
its type along NC_000908.2, within ±100 bp for 90% of units (86 units fewer than the genome's 580,076).

## Credit

Maritan M, Autin L, Karr J, Covert MW, Olson AJ, Goodsell DS. Building Structural Models of a Whole Mycoplasma Cell.
J Mol Biol 2022;434(2):167351. The transcription state is from the Whole Cell model (Karr JR et al., Cell 2012;150:389),
simulation 1-1, as exported in `Scripts/`.
