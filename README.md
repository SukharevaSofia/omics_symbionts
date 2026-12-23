# Translation gaps in reduced symbiont genomes

Reduced symbiont genomes keep using nearly all of their sense codons while discarding tRNAs,
synthetases and the enzymes that modify them. For each of 321 genomes under 3 Mb, this
pipeline asks: **is there a codon in use that nothing encoded in the genome can read?**

## Key results (386 genomes scored)

| | |
|---|---|
| Genomes under 3 Mb with no decoding gap above the assembly-artifact floor | **277 of 321 (86%)** |
| Free-living controls (13) | all exactly **0.00%** |
| Artifact floor (fragmented *E. coli*, worst of 8) | **1.23%** |
| Gap invented by deleting 15% of a 263 kb genome | about **25%** |
| Gap against genome size | +6.3 points per tenfold fewer genes (−0.060 slope with one genome per genus) |
| Genomes with a larger gap than their size predicts | **10**; for 8 the assembly cannot explain it |
| Codons most often left unread | CGN arginine box and AUA (the TadA and TilS routes) |
| *Tremblaya princeps*: missing genes encoded by its partner *Moranella* | **33 of 53**, including TadA |
| Raw-read check, *Hodgkinia* | **not refuted** (315×, no trace of the missing tRNAs) |

![gap against gene count](published/figures/scatter.png)

## Check the numbers without recomputing anything

Python 3 standard library only. Re-derives every quoted number from `published/tables/`:

```bash
python3 -I verify_claims.py
```

Expected output ends with `231 claims checked, 0 wrong`. To see how much the gene re-check
rule matters (see Methods):

```bash
python3 -I scripts/sensitivity.py
```

## Requirements

- Linux, `conda` or `mamba`, and network access (NCBI, Rfam, ENA)
- SLURM is optional (a serial recipe is below); the published run used 24 cores

```bash
mamba env create -n tgap -f env/environment.yml && conda activate tgap
```

```bash
python -I scripts/test_decoding.py && python -I scripts/test_fetch.py && python -I scripts/test_recruit.py && python -I scripts/test_fixes.py
```

## Reproduce from scratch

Outputs go to `results/` (or `$TGAP_RESULTS`), which is ignored by git, so the published
tables are never overwritten.

### 1. Cohort

**Exactly the published genomes** (recommended; NCBI's genome list changes daily):

```bash
python -I scripts/fetch_exact.py
python -I scripts/01_fetch_models.py --clean
python -I scripts/build_tier_e.py
```

**Or a fresh sample** from today's NCBI list (complete genomes, one per species, seed 1):

```bash
python -I scripts/00_fetch_genomes.py --max-per-tier 150
python -I scripts/01_fetch_models.py --clean
python -I scripts/build_tier_e.py
```

### 2. Run the pipeline

With SLURM: set partition, account and environment in `slurm/config.sh`, then

```bash
./slurm/submit_all.sh --resume
```

`--resume` skips step 1 above. It submits a per-genome array (steps 02–05) and a joint job
(collect, 06, 05, 07, 08, 10). `--retry` re-runs only genomes that did not finish.

Without SLURM (serial):

```bash
awk -F'\t' 'NR>1{print $1}' results/tables/genome_tiers.tsv | while read -r a; do
  for s in 02_reannotate 03_trnascan 04_hmm_screen 05_codon_usage; do
    python -I scripts/$s.py --accession "$a"
  done
done
for s in collect 06_rescue 05_codon_usage 07_gap_score 08_stats 10_figures; do
  python -I scripts/$s.py
done
```

### 3. Incompleteness control, host search, read check

```bash
python -I scripts/build_tier_g.py          # then repeat step 2 (with SLURM: --retry)
python -I scripts/09_host_search.py        # hosts and partners from config/hosts.tsv
```

```bash
sbatch slurm/read_validation.sbatch --target GCA_000699475.1 --keep-recruited
```

The read check streams the source run listed in `config/read_sources.tsv` from ENA. Runs are
large (about 1 GB to over 200 GB) and transfers are resumed if the connection drops.
Without SLURM: `python -I scripts/11_read_validation.py --target GCA_000699475.1`.
Each target's row is added to `results/tables/read_validation.tsv`; earlier targets are kept.

## Pipeline

| Step | Script | What it does |
|---|---|---|
| 00 | `00_fetch_genomes.py` | size-tiered cohort table and assembly download |
| 01 | `01_fetch_models.py` | NCBIfam/Pfam protein HMMs and Rfam ncRNA models |
| — | `build_tier_e.py`, `build_tier_g.py` | synthetic controls: fragmented and incomplete genomes |
| 02 | `02_reannotate.py` | uniform gene calling with Prodigal |
| 03 | `03_trnascan.py` | tRNAs with tRNAscan-SE (two settings) and ARAGORN |
| 04 | `04_hmm_screen.py` | genes by HMM only (names are never used) |
| 05 | `05_codon_usage.py` | codon counts, whole proteome and core genes |
| 06 | `06_rescue.py` | re-checks every "absent" call before counting it |
| 07 | `07_gap_score.py` | the four-layer gap score (`decoding.py`) |
| 08 | `08_stats.py` | controls, regression, residual outliers |
| 09 | `09_host_search.py` | can a host or partner supply what is missing? |
| 10 | `10_figures.py` | figures |
| 11 | `11_read_validation.py` | do the organism's own reads contain the missing tRNAs? |

## Methods

### Cohort

NCBI RefSeq and GenBank bacterial assembly summaries (21 December 2026); latest version,
assembly level `Complete Genome`; one genome per species (RefSeq first, then
reference/representative, then largest). Genomes are binned **by size only**, and a tier with
more than 150 species is sampled at random (seed 1). Host association is not a filter, so
small free-living bacteria are part of the study set.

| Tier | Content | Scored | Role |
|---|---|---|---|
| A | under 300 kb | 34 | study (23 with a ribosome) |
| B | 300 kb – 1 Mb | 150 | study (148) |
| C | 1 – 3 Mb | 150 | study (150) |
| D | curated free-living bacteria (`config/control_genomes.tsv`) | 13 | control |
| E | *E. coli* cut into fragments | 8 | control |
| F | one archaeon | 1 | out of scope |
| G | genomes with sequence deleted | 30 | control |

13 records in tiers A and B hit fewer than 25 core ribosomal proteins (plasmid-only records
labelled complete), leaving **321 study genomes**.

### Genes and codons (steps 02, 05)

Prodigal 2.6.3 re-annotates every genome (single mode from 100 kb, otherwise meta). The
translation table comes from the submitted annotation, or else is whichever of 11 and 4 codes
more sequence (88 study genomes use table 4, UGA = Trp). All sense codons of all predicted
coding sequences are counted. A second count uses 48 core genes only.

### tRNAs (step 03)

tRNAscan-SE 2.0.13 `-B`, run with default settings and again with `-D` (pseudogene check
off), plus ARAGORN 1.2.41 `-t`. Anticodons seen only by a later pass are added. ARAGORN-only
calls (164, against 16,108 from tRNAscan-SE) are labelled `candidate`; the headline gap
includes them, and 11 genomes that move by more than one point without them are flagged
`trna_sensitive`.

### Enzymes (steps 01, 04, 06)

Annotation gene names are never used. 64 translation genes are searched with NCBIfam HMMs
(up to four per gene, HMMER 3.4) and, for RNase P RNA and tmRNA, Rfam models RF00010,
RF00011 and RF00023 (Infernal 1.1.5, `--cut_ga`). A hit at or above the model's trusted
cutoff means present. Every other call is searched again:

| Case | Accepted as present if | Restored |
|---|---|---|
| a weaker HMM hit exists (E ≤ 1e-3) | the protein is ≥ 60% of the median reference length | 4,295 |
| no HMM hit | tBLASTn (BLAST+ 2.17.0, E ≤ 1e-5) covers ≥ 30% of a reference protein | 51 |

Of 24,704 calls, 14,702 passed the cutoff and 4,346 of the other 10,002 were restored.
Reference proteins come from genomes of this cohort that hold the gene confidently.

The length rule ignores how weak the hit is, so it leans towards "present": it can hide a gap
but cannot create one. Rejecting hits below 40% of the trusted cutoff for TadA and TilS, the
two genes that change decoding, alters 27 genomes by at most 1.7 points: genomes at or below
the floor go from 277 to 272, the slope from −0.063 to −0.064, and the same ten are outliers.

### Decoding rules (step 07, `scripts/decoding.py`)

| First anticodon base | Strict | Permissive adds | Needs |
|---|---|---|---|
| G | C, U | – | – |
| C | G | – | – |
| U | A, G | C, U in four-codon boxes (superwobble) | no enzyme |
| A | nothing | U, C, A (read as inosine) | TadA |
| CAU of tRNA-Ile2 | no AUA | AUA (lysidine) | TilS |

A tRNA is credited only with codons of its own amino acid. A codon unreadable even under
permissive rules is a **hard gap**; only hard gaps are claimed.

| Layer | Definition |
|---|---|
| L1 decoding (headline) | share of codon occurrences with no reader, permissive rules |
| L2 charging | share of 20 amino acids with no charging route (GatCAB counts for Gln, Asn) |
| L3 modification | share of 24 decoding-related modification genes absent |
| L4 maturation | share of 9 maturation and rescue genes absent (CCA enzyme dropped: its model matches no free-living control) |

Only L1 and L2 are claimed; L3 and L4 are loss indices.

### Controls and statistics (step 08)

- **D**, free-living genomes: must score zero.
- **E**, *E. coli* cut into fragments of mean length 50, 20, 5 and 2 kb (two replicates): the
  worst value, 1.23%, is the artifact floor.
- **G**, sequence deleted until 95, 90, 85, 80 or 70% remains (three replicates) from *E. coli*
  K-12 and from the 263 kb *Uzinura* genome, both with a true gap of zero. The blocks deleted in
  the published run are recorded in `config/tier_g_blocks.tsv` and replayed by
  `build_tier_g.py`, which rebuilds the same 30 genomes (`--fresh` draws new ones).
- **Regression:** least squares of the hard gap on log10(predicted genes), 321 genomes.
- **Outlier:** ≥ 2 residual standard deviations above the line, above the floor, and at least
  25 core ribosomal proteins.
- **Evidence grade:** `supported` if NCBI does not note missing tRNA genes and the genome is a
  closed single contig (or is not from a metagenome and, where CheckM ran, is ≥ 95% complete);
  otherwise `exceeds_incompleteness` if the gap is above 33.7%, the largest tier G value;
  otherwise `assembly_limited`.

### Host search and read check (steps 09, 11)

- **Donors** (`config/hosts.tsv`): models of the missing genes are run on the partner or host
  proteome; a hit counts only at the trusted cutoff, and insect hits are screened by intron
  count and scaffold size.
- **Reads:** source runs from ENA are mapped to the closed genome (bwa 0.7.19 for Illumina,
  minimap2 2.31 for Nanopore); tRNAscan-SE searches the mapped reads thinned to about 40×. A
  new anticodon counts only with at least max(3, 20% of the typical read support), if it is
  not already in the chromosome (BLASTn) and its read matches the chromosome. Below 10× depth
  the result is inconclusive, and so is a search that fails, times out after 6 h or finds none
  of the genome's own tRNAs (`inconclusive_search_failed`).

## Main outputs (`published/tables/`)

| File | Content |
|---|---|
| `genome_tiers.tsv` | every genome in the cohort, with tier and size |
| `gap_scores.tsv` | one row per genome: `L1_hard_whole_all` is the headline gap; `L2`–`L4`; `undecodable_codons` |
| `outliers.tsv` | residuals, z-scores and the `evidence` class |
| `codon_counts.tsv`, `trna_calls.tsv`, `gene_calls_resolved.tsv` | inputs to the score |
| `rescue.tsv` | evidence for genes recovered in step 06 |
| `host_candidates.tsv` | donor search results |
| `read_validation.tsv` | step 11 verdicts |

## Layout

```
scripts/     pipeline steps and tests        slurm/   job scripts (edit config.sh)
config/      controls, hosts, reads, tier G   env/     conda environment
published/   tables and figures of the run   verify_claims.py
```

## Limitations and status

- This is capacity accounting: no expression, localisation or biochemistry.
- The study set is selected by size, so it is not purely symbionts.
- Step 11 checks **tRNAs only**, not enzymes (`enzyme_layers_tested` is 0).
- The read checks of 23 December were started before step 11 passed TadA/TilS presence to
  the decoding model, and before a failed search counted as inconclusive. Accept their result
  only if `n_trna_reads` is above zero and both searches finished in the job log. *Hodgkinia*
  is unaffected: 668 tRNAs were found and none was new.
- L3 and L4 are not calibrated across bacterial phyla.
- A missing TadA alone does not imply a gap (50 genomes lack it without one).
- Eleven genomes change answer depending on whether low-confidence tRNA calls are counted.
- Read checks for *Phytoplasma cynodontis* and *Methylopumilus* were still running when
  this was written. ENA serves no second read file for *Methylopumilus* (ERR14789930), so
  it is checked on the first mates only. Two larger targets have not been run.

## References

1. Melnikov *et al.* (2018) *PNAS* 115, E11505. doi:10.1073/pnas.1815992115
2. Van Leuven *et al.* (2019) *mBio* 10, e01950-18. doi:10.1128/mBio.01950-18
3. McCutcheon & von Dohlen (2011) *Curr Biol* 21, 1366. doi:10.1016/j.cub.2011.06.051
