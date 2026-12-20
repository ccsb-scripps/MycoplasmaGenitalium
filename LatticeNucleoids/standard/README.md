# Lattice nucleoid in standard formats

The nucleoid of the frame-1184 model and its transcription state, in community formats any genome or mesoscale viewer
can read, written from this repository's own files by `make_standard.py` (Python 3, standard library only):

```bash
python3 LatticeNucleoids/standard/make_standard.py . 1184 1189
# with the atomic model and the genome (numpy and msgpack needed), also the two unit tables:
python3 LatticeNucleoids/standard/make_standard.py . 1184 1189 --bcif MG_1184_cellpack_atom_instances.bcif --genome NC_000908.gbk
```

| File | Format | What |
|---|---|---|
| `MG_1184_nucleoid.fofct.csv` | [4DN FOF-CT](https://fish-omics-format.readthedocs.io) core table (chromatin tracing) | the chromosome's path: 58,000 beads, one closed circle, 10 bp a bead; X, Y, Z in nm in the cellPACK model's frame; `Chrom_Start`/`Chrom_End` 0-based, half-open (BED) on NC_000908.2 |
| `MG_1184_transcripts.tsv` | tab-separated, one gene a row by ordered locus tag | the Whole Cell simulation's state at that frame: `transcripts` (= `mrna` + `nascent`), `mrna`, `nascent` (active RNA polymerases), `ribosomes` on the gene's mRNAs |
| `MG_1184_dna_units.fofct.csv` | 4DN FOF-CT core table | the atomic model's 579,990 DNA units (one base pair each): `Spot_ID` = the bcif operator id, `Trace_ID` = the fibre (NU01 A, NU02 T, NU03 G, NU04 C), `Chrom_Start`/`Chrom_End` 0-based, half-open (BED); X, Y, Z in nm |
| `MG_1184_rna_units.fofct.csv` | 4DN FOF-CT core table | the atomic model's 224,980 RNA units (one nucleotide each): `Spot_ID` = the operator id, `Trace_ID` = `nascent-<TU>-<RNA polymerase ordinal>` or `mRNA-<TU>-<mRNA id>`; `Chrom_Start`/`Chrom_End` the genome base the nucleotide was taken from |

## How the beads map to the genome

`Models/cellpack_1189_curated.pdb` holds the DNA as residue `BAR`: 58,000 beads in genome order (consecutive beads
33–52 Å apart, median 35.7 Å, the last closing on the first). make_mRNA.f writes the chromosome as 58,000 beads, so bead
*i* (0-based) covers base pairs [*i*·G/N, (*i*+1)·G/N) with G = 580,076 and N = 58,000, forward from base pair 1.
Checked against the frame's RNA polymerase positions (`MG_1184_1189_1apr21.csv`): 71 of 73 lie within 200 bp of the
bead nearest them, median 42 bp.

In the atomic model (`cellpack_atom_instances_*.bcif`), the DNA is four fibres, one per base: NU01 A (200,507 units),
NU02 T (195,677), NU03 G (92,300), NU04 C (91,506), one unit per base pair. Unit *k* of a fibre is the *k*-th base of
its type along NC_000908.2, within ±100 bp for 90% of units (86 units fewer than the genome's 580,076).

## DNA units (`MG_1184_dna_units.fofct.csv`, 29 MB)

A row is one operator of the atomic model: one base pair. The chains NU11-NU14 (the complementary strand) are not
operators of their own: the assembly generation lists `NU01,NU11` with the one operator range 51024-251530 (likewise
NU02/NU12 251531-447207, NU03/NU13 447208-539507, NU04/NU14 539508-631013), so 579,990 operators carry 1,159,980 DNA
chains' copies. A row has one position, the base pair's centre (R·c + t, with c the centre of the template atoms of both
chains). Unit *k* of a fibre is the *k*-th base of its type (A, T, G, C for NU01-NU04) along the forward strand of
NC_000908.2 (derived earlier and kept: identical to `mg-real/MG1184-dna-units.tsv` for all 579,990 units). The fibres
have 86 units fewer than the genome has bases of their type (579,990 vs 580,076), so the position drifts: the last unit
of NU04 is at base pair 580,000, the genome's last C at 580,076. Against the bead model, 90% of the units lie
within ±100 bp of the bead nearest them; their median distance to the bead of the same base pair is 200 Å (a random
bead: 1,230 Å).

## RNA units (`MG_1184_rna_units.fofct.csv`, 14 MB)

A row is one operator of the atomic model: one nucleotide (NV01 A 631014-707168, NV02 U, NV03 G, NV04 C). Unit *k* of a
fibre is the *k*-th nucleotide of its type in the concatenation of the 137 transcripts' sequences, in the order of the
bead model's RNA chains (residue `BAS`, chains separated by `TER`): the 71 nascent transcripts (RNA polymerases with a
transcript, in the order of `MG_1184_1189_1apr21.csv`), then the 66 mRNAs (CSV order). A transcript has 10 nucleotides a
bead (the model's 224,980 nucleotides are exactly 22,498 beads × 10; 5 very short nascent transcripts are padded to 6
beads), and its sequence is the genome's forward-strand sequence from the transcription unit's coordinate (Table S3K,
read as a 0-based index; a 1-based reading gives a worse match), whatever the unit's direction (T to U). So for the 63
transcripts (35 nascent, 28 mRNA) of reverse-strand units the model's nucleotide types are the genome's top-strand bases, not
their complement: `Chrom_Start` is that base. `Trace_ID`: the nascent index is the ordinal among the 71 active RNA
polymerases, the mRNA index the CSV's mRNA id.

Verified (the script stops if the first fails):
- **Composition, exact**: the concatenation has 76,155 A, 74,054 U, 37,137 G, 37,634 C, the four operator ranges
  exactly. Reading the window one base earlier or later is off by 56-100 nucleotides, a complemented reverse strand by
  about 4,000, the transcripts' stated lengths (instead of 10 a bead) cannot give 224,980 at all.
- **Continuity**: the positions of consecutive units of one fibre inside one transcript form a path whose step follows
  the nucleotide gap the sequence predicts (median step 4.4-4.8 Å for a gap of 1 nt, 8.4 for 2, 12.3 for 3, 20 for 5, 31
  for 8); at the 136 transcript boundaries of each fibre the step is 140-370 Å (median), in the top 0.4% of all steps. A
  wrong order would give steps unrelated to the gap.
- **Against the bead model** (unit vs the RNA bead nucleotide *i* falls in, bead = *i* // 10 of its chain): median 191 Å,
  p90 345 Å; the same with the units shuffled within their base 1,438 Å, with the chain order shuffled 1,438 Å, reversed
  1,392 Å. The nearest bead of 53% of the units is in their own chain (chance 0.7%); the units of 97 of 137 chains are
  mostly nearest to their own chain's beads.
- **Not verified**: bead resolution inside a chain. The units follow their own path, 150-190 Å from the bead path even
  averaged over 200 nt (as the DNA units do, 200 Å), so the distance to the bead is flat within ±3 beads of the assigned
  one and cannot confirm the order below that; there the evidence is the composition and the continuity. The last
  10-20 nucleotides of many chains show jumps in the path (an end effect of the model, about 9 jumps over 200 Å a
  chain), and the nucleotides past a transcript's stated length (up to 9 per chain; 14-53 for the 5 padded ones) are the
  genome's following bases, not a real transcript.

## Credit

Maritan M, Autin L, Karr J, Covert MW, Olson AJ, Goodsell DS. Building Structural Models of a Whole Mycoplasma Cell.
J Mol Biol 2022;434(2):167351. The transcription state is from the Whole Cell model (Karr JR et al., Cell 2012;150:389),
simulation 1-1, as exported in `Scripts/`.
