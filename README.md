<p align="center">
  <img src="docs/logo.svg" alt="Hydra" width="120" height="120">
</p>

<h1 align="center">Hydra</h1>

<p align="center">
  <em>many heads, one genome</em><br>
  by <strong>Giovanni Lorenzin</strong> · IOWA-BioTech
</p>

<p align="center">
  <strong>Acquired resistance and virulence genes, resistance point mutations,
  heteroresistance from reads, MLST, SCCmec and lineage typing —<br>
  one command, one table, one pass over one set of databases.</strong>
</p>

<p align="center">
  <a href="#download">Download</a> ·
  <a href="docs/windows.md">Windows guide</a> ·
  <a href="#install">Command line</a> ·
  <a href="#usage">Usage</a> ·
  <a href="#flags">Flags</a> ·
  <a href="#outputs">Outputs</a> ·
  <a href="#how-it-was-measured">Validation</a>
</p>

## Download

Everything is on one page, **[Hydra 1.5.0beta](https://github.com/iowa69/hydra/releases/tag/v1.5.0beta)**,
and every file there has the same version and the same analysis engine. It is a beta: the page
lists the known issues. The last stable release is [1.4.0](https://github.com/iowa69/hydra/releases/tag/v1.4.0), the `hydra`
command only. (Python's tools shorten `1.5.0beta` to `1.5.0b0` in the names of their files.)

| For | Download | How to start |
|---|---|---|
| **Windows**, a window with drag and drop, no installation | [**HYDRA-Win-windows-x64.zip**](https://github.com/iowa69/hydra/releases/download/v1.5.0beta/HYDRA-Win-windows-x64.zip) (about 100 MB) | Unzip, double-click `HYDRA-Win.exe`. [Windows guide](docs/windows.md) |
| **Linux and macOS**, the `hydra` command | [hydra_amr-1.5.0b0-py3-none-any.whl](https://github.com/iowa69/hydra/releases/download/v1.5.0beta/hydra_amr-1.5.0b0-py3-none-any.whl) | [Install it with conda and pip](#install) |
| **Source** | [hydra_amr-1.5.0b0.tar.gz](https://github.com/iowa69/hydra/releases/download/v1.5.0beta/hydra_amr-1.5.0b0.tar.gz) | |

Windows analyses assemblies (FASTA) and writes Excel workbooks. The `hydra` command also
analyses raw reads (FASTQ) and writes TSV, JSON, HTML and Excel.

<p align="center"><a href="docs/windows.md"><img src="docs/screenshots/window-6-finished.png" alt="HYDRA-Win with finished results" width="820"></a></p>

---

<!-- METRICS:BEGIN -->

## Performance

Measured on **2933 published *Klebsiella* genomes** whose sequence type was recorded independently, plus 667 closed reference genomes used for the gene-level comparison, and 871 isolates carrying a measured EUCAST phenotype. Every one completed.

| | Hydra | Reference tool |
|---|---|---|
| Sequence type vs the recorded answer | **2933 / 2933 — 100.0%** | — |
| Sequence type vs Kleborate 3.2.4 | **2933 / 2933 — 100.0%** | 2933 / 2933 |
| Gene recall vs abricate 1.4.0, nine databases | **127,748 / 127,748 — 100.00%** | abricate 100% |
| Point mutations vs AMRFinderPlus 4.2.7 | **5,044 / 5,045 — 99.98%** | AMRFinderPlus reference |
| Disrupted genes vs AMRFinderPlus | **1,509 / 1,530 — 98.627%** | AMRFinderPlus reference |
| Colistin, very major errors | **48** | Kleborate 64, AMRFinderPlus 73 |
| Colistin, balanced accuracy | **0.745** | Kleborate 0.666 |
| Ciprofloxacin, balanced accuracy (0.7% susceptible) | **0.832** | Kleborate 0.832, AMRFinderPlus 0.500 |
| Phenotype, mean balanced accuracy over 8 drugs | **0.637** | Kleborate 0.596, AMRFinderPlus 0.583 |
| Virulence score vs Kleborate | **99.45%** | reference |
| Resistance score vs Kleborate | **96.76%** | reference |
| Whole job, per genome | **10.8 s** | 23.3 s for four tools |

<p align="center"><img src="docs/figures/fig-headtohead.svg" alt="Head to head" width="820"></p>

<p align="center"><img src="docs/figures/fig-recall.svg" alt="Gene recall" width="820"></p>

<p align="center"><img src="docs/figures/fig-errors.svg" alt="Predicting the measured phenotype" width="820"></p>

<p align="center"><img src="docs/figures/fig-drugs.svg" alt="Every drug, against the best of the other four" width="820"></p>

<p align="center"><img src="docs/figures/fig-speed.svg" alt="Runtime" width="820"></p>

<!-- METRICS:END -->

These figures were measured with Hydra 1.4.0. The engine in 1.5.0 counts and names genes by
AMRFinderPlus's own rules and corrects several calls
([what changed](docs/engine-changes.txt)), and the cohort has not been re-run with it.

Every number above is generated from `analysis/metrics.json` by
`sync_readme.py`, which the test suite re-runs with `--check`: a hand-edited
figure in this table fails the build. How each was measured is in
[docs/VALIDATION.md](docs/VALIDATION.md).

## Install

The `hydra` command, for Linux and macOS. On Windows, use the [zip](#download).

```bash
conda create -n hydra -c conda-forge -c bioconda \
    python=3.11 pip blast minimap2 samtools mash pysam pandas numpy scipy openpyxl
conda activate hydra
pip install https://github.com/iowa69/hydra/releases/download/v1.5.0beta/hydra_amr-1.5.0b0-py3-none-any.whl

hydra db download     # genes, mutations, every PubMLST scheme, SCCmec, lineage, sketches
hydra db check        # verify everything loads
```

Databases live in `$HYDRA_DB`, default `~/.hydra/db`. Hydra never reaches the network
on its own — `hydra db update` is a command you run, so a database cannot change
underneath a study.

<p align="center"><img src="docs/figures/fig-example.svg" alt="One command, one table" width="820"></p>

## Usage

```bash
hydra run -a isolate.fasta -o results/                       # one isolate, everything on
hydra run assemblies/ -o results/ --preset surveillance      # a directory, with heatmaps
hydra run -1 s_R1.fq.gz -2 s_R2.fq.gz -o results/            # reads only, no assembly
hydra run -a s.fasta -1 s_R1.fq.gz -2 s_R2.fq.gz -o results/ # both: adds allele fractions
hydra run --input-list samples.tsv -o results/ --preset deep -t 24   # a thousand samples
hydra run -a mrsa.fasta -o results/                          # a staphylococcus: adds SCCmec
hydra screen -d card assemblies/*.fasta --stdout             # one database, flat gene table
```

`--input-list` is `sample`, `assembly`, `R1`, `R2`, tab-separated. Leave a field empty
when a sample has no assembly or no reads:

```
KP001   KP001.fasta   KP001_R1.fq.gz   KP001_R2.fq.gz
KP002   KP002.fasta
KP003                 KP003_R1.fq.gz   KP003_R2.fq.gz
```

Ask it what it can do — nothing needs to be told the organism or the databases:

```bash
hydra presets                  # every preset and what it turns on
hydra run --list-databases     # what is installed, how big, which version
hydra run --list-organisms     # every -O value, with its mutation counts
hydra db info card             # source, licence and citation for one database
```

### Presets

A preset only sets defaults; anything passed explicitly wins.

| Preset | Turns on |
|---|---|
| `fast` | NCBI genes only, no translated search or typing |
| `standard` | default: NCBI + VFDB, translated search, mutations, MLST, typing |
| `deep` | every database, `--plus` elements, everything on |
| `surveillance` | multi-sample: all matrices, class recap, HTML heatmaps |
| `amr` | NCBI, CARD, ResFinder + point mutations |
| `virulence` | VFDB and the lineage schemes |
| `plasmid` | replicon typing and the AMR genes alongside |
| `linezolid` | 23S heteroresistance from reads, plus *cfr*/*optrA*/*poxtA* |
| `enterobacterales` | *Klebsiella*/*E. coli*: AMR, virulence loci, lineage scores |
| `gram-positive` | staphylococci, enterococci, streptococci |
| `genes` | permissive thresholds, flat one-row-per-gene layout |
| `elements` | translated search with mutations, as a typed element table |

## Flags

### Inputs

| Flag | Does |
|---|---|
| `INPUT...` | assemblies, FASTQ files or directories to scan (recursive; FASTA/FASTQ sorted automatically) |
| `-a`, `--assembly FASTA` | assembly FASTA (repeatable) |
| `-1`, `--r1 FASTQ` | forward reads (repeatable, pairs with `--r2`) |
| `-2`, `--r2 FASTQ` | reverse reads (repeatable) |
| `--reads FASTQ` | reads to auto-pair by filename (repeatable) |
| `--input-list TSV` | sample sheet: sample, assembly, R1, R2 |
| `--name NAME` | override sample names, in input order (repeatable) |

### Databases

| Flag | Does |
|---|---|
| `-d`, `--db NAME` | database or group; repeatable or comma-separated. Groups: `all`, `standard`, `amr`, `virulence`, `nucl`, `core` |
| `--list-databases` | print the installed databases and exit |

### Analysis

| Flag | Does |
|---|---|
| `--preset NAME` | option bundle (see above) |
| `-O`, `--organism NAME` | organism for point mutations, e.g. `Staphylococcus_aureus` (default: detected from MLST/Mash) |
| `--list-organisms` | print organisms with point-mutation support and exit |
| `--auto-organism` / `--no-auto-organism` | detect the organism automatically (default) / only use `-O` |
| `--plus` / `--no-plus` | also report stress-response and virulence elements / acquired resistance only |
| `--mlst` / `--no-mlst` | run MLST (default) / skip it |
| `--scheme NAME` | force a PubMLST scheme instead of choosing automatically |
| `--typing` / `--no-typing` | run lineage and SCCmec typing (default) / skip |
| `--organism-typing` / `--no-organism-typing` | run organism-specific typing for the species found (default) / skip |
| `--organism-module KEY` | run only this organism typing module (repeatable) |
| `--protein` / `--no-protein` | run the translated AMR search (default) / skip |
| `--point-mutations` / `--no-point-mutations` | call resistance point mutations (default) / skip |
| `--heteroresistance` / `--no-heteroresistance` | measure allele fractions from reads (default with reads) / skip |
| `--reads-mlst` / `--no-reads-mlst` | type from reads when no assembly produced an ST (default) / never |
| `--reads-variants` / `--no-reads-variants` | report read-vs-reference differences per gene (default with reads) / skip |
| `--report-synonymous` | also report read-derived variants that do not change the protein |
| `--assemble` | assemble read-only samples first (needs `skesa` or `spades.py`) |

### Thresholds

| Flag | Default | Does |
|---|---|---|
| `--min-identity PCT` | 80 | minimum % identity for nucleotide hits |
| `--min-coverage PCT` | 60 | minimum % of the reference covered |
| `--protein-min-identity PCT` | 90 | minimum % identity for translated hits |
| `--protein-min-coverage PCT` | 90 | coverage above which a translated hit is complete |
| `--min-contig-length BP` | 0 | ignore contigs shorter than this |
| `--report-overlaps` | off | report every overlapping hit, including one inside another, instead of the best per locus |

### Reads and heteroresistance

| Flag | Default | Does |
|---|---|---|
| `--min-depth N` | 5 | minimum read depth for a call |
| `--min-gene-breadth PCT` | 80 | minimum % of a gene covered by reads |
| `--min-allele-fraction FRAC` | 0.02 | lowest minority allele fraction to report |
| `--fixed-allele-fraction FRAC` | 0.90 | at or above this a mutation is fixed, not heteroresistant |
| `--min-allele-reads N` | 3 | minimum reads supporting a minority allele |
| `--min-base-quality Q` | 13 | minimum base quality in the pileup |
| `--report-absent-sites` | off | also report catalogued sites where no mutation was found |

### Output

| Flag | Default | Does |
|---|---|---|
| `-o`, `--outdir DIR` | — | write results here (created if missing) |
| `--prefix NAME` | `hydra` | basename for output files |
| `-f`, `--format FMT` | `tsv,html` | `tsv`, `csv`, `json`, `html`, `xlsx`, `genes`, `elements`; repeatable or comma-separated |
| `--stdout` | off | write the long table to stdout instead of files |
| `--cell MODE` | `binary` | matrix values: `binary`, `identity`, `coverage`, `count`, `genes`, `depth`, `fraction`, `symbol` |
| `--rows FIELD` | `sample` | matrix rows: `sample`, `gene`, `class`, `subclass`, `database`, `element_type`, `product` |
| `--columns FIELD` | `gene` | matrix columns: same choices as `--rows` |
| `--element-types LIST` | all | restrict matrix and heatmaps to `AMR`, `VIRULENCE`, `STRESS`, `PLASMID`, `SEROTYPE` |
| `--title TEXT` | — | title for the HTML report |

### Runtime

| Flag | Default | Does |
|---|---|---|
| `-t`, `--threads N` | all cores | CPU threads to use |
| `-j`, `--jobs N` | auto | read-mapping samples processed concurrently (assembly screening is batched and always uses all threads) |
| `--db-dir DIR` | `$HYDRA_DB` | database directory |
| `--tmpdir DIR` | system temp | directory for intermediate files |
| `--keep-temp` | off | keep intermediate BLAST/BAM files for debugging |
| `-v`, `--verbose` | off | verbose logging (repeat for more) |
| `-q`, `--quiet` | off | only warnings and errors |
| `--no-banner` | off | do not print the start-up banner (also `$HYDRA_NO_BANNER`) |

### Commands

```
hydra run       full analysis of assemblies and/or reads
hydra screen    acquired-gene screening only, as a flat gene table
hydra db        list | import | download | update | bundle | info | check | remove
hydra presets   list the available presets
```

```bash
hydra db download            # fetch everything with a stable source
hydra db import              # convert copies already in conda environments
hydra db update --dry-run    # what would change, and when each was installed
hydra db update              # refresh from upstream; never automatic
hydra db bundle -o db.tar.gz # pack for an offline machine
hydra db check               # verify every installed database still loads
```

| Flag | Applies to | Does |
|---|---|---|
| `--from-file ARCHIVE` | `db download` | install a bundle already on this machine |
| `--url URL` | `db download` | download a bundle over HTTP(S) and install it |
| `--list` | `db download` | print where each database comes from, downloading nothing |
| `--force` | `db download` | replace databases that are already installed |
| `--dry-run` | `db update` | list what would be refreshed and change nothing |
| `--source NAME` | `db import` | import from a named conda environment |
| `--output PATH`, `-o` | `db bundle` | where to write the archive |
| `--compress` | `db bundle` | gzip the archive |
| `--db-dir PATH` | every `db` command | database directory (default `$HYDRA_DB`, else `~/.hydra/db`) |
| `--version` | `hydra` | print the version and exit |

`hydra db update` never runs on its own. Nothing in Hydra reaches the network
unless you type one of these commands, so a database cannot change underneath a
study that is already running.

## Outputs

One run writes a table per question. Every block below is real output.

### `hydra.summary.tsv` — one row per isolate

Species and the evidence for it, sequence type with its allele profile, capsule
marker, counts by category, the scores, and assembly QC. 48 columns.

```
sample                ERR11578019
species               Klebsiella pneumoniae        species_confidence   strong
species_evidence      MLST scheme klebsiella (7/7 exact loci); Mash Klebsiella pneumoniae
mlst_scheme           klebsiella                   ST                   3419
mlst_profile          gapA(3) infB(1) mdh(1) pgi(26) phoE(4) rpoB(4) tonB(39)
wzi                   178                          organism_db          Klebsiella_pneumoniae
amr_genes             42                           amr_classes          8
virulence_genes       82                           stress_genes         32
plasmid_replicons     3                            point_mutations      0
resistance_score      1                            virulence_score      1
has_esbl              True                         has_carbapenemase    False
qc_contigs            3    qc_n50 5228768    qc_total_length 5457457    qc_gc 57.29
```

### `hydra.tsv` — one row per element

Acquired genes, point mutations, disrupted genes, plasmid replicons, virulence,
stress and serotype markers all share one schema, so nothing needs a second parser.

```
sample        database       element_type  subtype     gene         class                %cov    %id
DRR199175     card           AMR           AMR         ArnT                              100.0   99.52
ERR1015312    protein        AMR           POINT       ramR         TETRACYCLINE         100.0   98.97
ERR10447218   protein        AMR           DISRUPTION  ramR         TIGECYCLINE           68.4   100.0
DRR199175     plasmidfinder  PLASMID       REPLICON    Col440I_1                         100.0   96.49
DRR199175     ecoli_vf       VIRULENCE     VIRULENCE   ECS88_3547                        100.0   90.06
ERR1015312    protein        STRESS        BIOCIDE     qacEdelta1   QUATERNARY AMMONIUM  100.0   100.0
DRR199175     protein        STRESS        METAL       fieF                              100.0   100.0
ERR10447212   ecoh           SEROTYPE      SEROTYPE    wzm-O9                            100.0   96.31
```

Columns: `sample database element_type element_subtype gene accession product class
subclass sequence start end strand coverage coverage_pct identity_pct gaps depth
allele_fraction method resolution primary note`, then, filled for point-mutation and
gene-disruption calls only, the columns of `hydra.mutations.tsv` below (`mutation`
to `unresolved`).

`primary` marks the best hit per genomic locus, so a gene found by several databases
counts once. `--report-overlaps` reports the rest as well.

### `hydra.mutations.tsv` — what exactly mutated

One row per point-mutation or gene-disruption call, the change spelled out first.
For an assembly the codon (or base) is read from the contig at coordinates found by
walking the alignment, so strand and indels upstream of the site are handled; from
reads it is the base count at the reference position. Names follow AMRFinderPlus
(`gyrA_S83I`, `mgrB_Q30Ter`, `cirA_Y253CfsTer5`), with HGVS alongside and
Kleborate's call for the *K. pneumoniae* loci it types. Public genomes HS11286
(*K. pneumoniae*) and EC958 (*E. coli*), seven of the columns:

```
sample   mutation             protein_change_hgvs  nucleotide_change                               observed_codon                                                       mutation_location                  kleborate_call
HS11286  gyrA_S83I            p.Ser83Ile           c.248G>T (inferred)                             ATC                                                                  NC_016845.1:3738482-3738484 (-)    GyrA:p.Ser83Ile
HS11286  ompK35_G134AfsTer11  p.Gly134AlafsTer12   c.401delG (inferred)                            new frame from codon 134 stops at TGA (NC_016845.1:1904952-1904954)  NC_016845.1:1904986-1904990 (-)    OmpK35:p.Trp133fs
HS11286  cirA_N467MfsTer15    p.Asn467MetfsTer16   c.1398delG or c.1400delA (inferred, ambiguous)  new frame from codon 467 stops at TGA (NC_016845.1:3676673-3676675)  NC_016845.1:3676721 (-)
EC958    gyrA_S83L            p.Ser83Leu           c.248C>T (inferred)                             TTG                                                                  NZ_HG941718.1:2536301-2536303 (-)
```

| Column | Meaning |
|---|---|
| `mutation` | AMRFinderPlus-style symbol; a disruption is named by its lesion (`ompK35_G134AfsTer11`) |
| `mutation_type` | substitution, nonsense, in-frame insertion/deletion, rRNA or promoter base change, gene disruption (premature stop, frameshift, interrupted by inserted sequence, start codon lost, 5' part absent), *gene cut by a contig end (not evidence of disruption)*, divergent allele |
| `protein_change`, `protein_change_hgvs` | `S83I` / `p.Ser83Ile`; for frameshifts AMRFinderPlus counts the residues before the stop (`fsTer11`) and HGVS counts the stop too (`fsTer12`) |
| `nucleotide_change`, `nucleotide_change_basis` | `c.248C>T`, `n.2059A>G`; the basis says where the reference base comes from |
| `observed_codon` | the isolate's codon or base, read from the assembly (or the read counts) |
| `reference_codon` | the reference codon or base **from a reference sequence**: the DNA catalogue loci (rRNA, promoters) and, in reads mode, the reference gene |
| `reference_codon_inferred` | AMRFinderPlus ships proteins, not coding sequences, for the point-mutation genes, so the reference codon of a protein mutation is the codon for the reference residue closest to the observed one: an inference, marked as such everywhere it is used |
| `base_change` | `C>T at codon position 2`; for frameshifts the net indel (`net 1-bp deletion`) |
| `mutation_location`, `gene_location` | the mutated codon/base on the contig, and the gene's span |
| `intact_reference` | disruptions: how much of the reference protein is made before the lesion |
| `resistance` | the resistance the call is associated with, in words |
| `mutation_description`, `unresolved` | one plain sentence; anything that could not be resolved, said plainly |

### `hydra.matrix.tsv` — presence/absence, samples × genes

101 samples × 407 genes in the run below. `--cell` changes what fills it, `--rows`
and `--columns` change what it pivots on.

```
sample        (Bla)ampH  APECO1_3698  ArnT  BAER      # --cell binary (default)
DRR199175     1          0            1     1
ERR1015312    1          1            1     1

sample        MerP_Gneg  aac(3)-IId   aadA2           # --cell identity
DRR199175     87.73      100.0        0.0
```

### `hydra.classes.tsv` — elements per drug class

```
sample        AMINOGLYCOSIDE  BETA-LACTAM  BIOCIDE  COLISTIN  EFFLUX  FOSFOMYCIN
DRR199175     3               5            6        0         3       1
ERR1015312    3               4            6        0         3       1
```

### `hydra.mlst.tsv` — scheme, ST and the allele profile

```
sample        scheme      ST   source     loci_exact  loci_total  gapA  infB  mdh
DRR199175     klebsiella  101  assembly   7           7           2     6     1
ERR1015312    klebsiella  15   assembly   7           7           1     1     1
```

### `hydra.typing.tsv` — every call, the evidence behind it, and the caveats

One row per typing call: the scheme, its readable name, the call, the lineage, how
many loci were found, **the evidence the call rests on** and **the caveats**. The
evidence column is the alleles, residues, identities, coordinates and database
version the module read the call from; the caveats column is what is provisional,
what disagreed, and what could not be determined. A call you cannot check is a call
you cannot use, so both are in the table.

```
sample   scheme  scheme_name          call   lineage  loci  evidence                                            caveats
ISO-1    spa     spa type (Ridom)     t008   -        1/1   repeats=11-19-12-21-17-34-24-34-22-25; evidence=...  the Ridom database is non-commercial
ISO-1    agr     agr group            II     -        1/1   agrD_variant=II; identity=99.3%; contig_2:41k-45k
ISO-1    sccmec  SCCmec type          IVa    -        -     ccr=ccrAB2; mec=class B; coverage=97.1%
```

### `hydra.typing.overview.tsv` — the headline calls, one row per isolate

The wide view: one column per scheme, plus `<scheme>_note` beside any call that
carries a caveat, plus the lineage scores (`AbST` aerobactin, `cbST` colibactin,
`RmST`/`rmpA2` hypermucoidy, `SmST` salmochelin, `ybST` yersiniabactin, `wzi`
capsule, `SCCmec` for staphylococci).

```
sample        ybST  ybST_lineage      AbST  AbST_lineage  RmST_lineage    wzi   virulence_score
ERR11578027   41    ybt 12; ICEKp10   3     iuc 2         rmp 2; KpVP-2   257   5
```

### Organism-specific typing

Beyond the lineage schemes above, Hydra applies the typing a clinical or
public-health laboratory reports for the organism it found: spa and *agr* for
*S. aureus*, emm for *S. pyogenes*, capsular serotype for *S. agalactiae* and
*S. pneumoniae*, the *cap* locus and PBP3 for *H. influenzae*, serogroup and fine
type for *N. meningitidis*, the serovar for *Salmonella*, pathotype and phylogroup
for *E. coli* and *Shigella*. It runs automatically from the species call, or from
the MLST scheme when there is no species call.

What is typed for each organism, what each call means, the rules and thresholds,
the limits of working from a draft assembly, the provenance and licence of every
database and the validation tables are in **[docs/typing/](docs/typing/README.md)**.

```
hydra db download organisms        # install the data for every module
hydra db info typing-saureus       # source, version, licence, redistribution
```

### `hydra.html` — the same content as a report

Self-contained, no external assets, 7 sections: sample overview, resistance heatmap,
virulence heatmap, MLST, lineage typing and scores, all detected elements. Heatmaps
are clustered. `--title` names it.

### `hydra.json` — everything, with its provenance

`hydra_version`, `command`, `databases`, `parameters` and then one record per sample
carrying `species`, `mlst`, `typing`, `scores`, `qc`, `hits` and `warnings` — so a
result can be traced back to the version and command that produced it.

### `-f genes` and `-f elements` — drop-in layouts

`genes` writes abricate's exact columns (`#FILE SEQUENCE START END STRAND GENE
COVERAGE COVERAGE_MAP GAPS %COVERAGE %IDENTITY DATABASE ACCESSION PRODUCT
RESISTANCE`). `elements` writes AMRFinderPlus's. Both drop into scripts that already
read one.

## How it was measured

Every comparison gave both tools the same genomes, the same database, the same
thresholds and the same overlap reporting, and gene calls were matched on locus
rather than on label — the same gene is held under different synonyms across
redundant databases.

Full detail, every comparator and every sample screened:
**[docs/VALIDATION.md](docs/VALIDATION.md)** ·
**[docs/validation_klebsiella_samples.tsv](docs/validation_klebsiella_samples.tsv)**

## Development

One repository holds the engine and command line (`src/hydra_amr`) and the Windows
application (`src/hydra_win`). A `v*` tag builds and checks both, then publishes them
together: see [Building and testing](docs/building.md).

## Licence

MIT, © 2026 Giovanni Lorenzin, IOWA-BioTech. The reference databases carry
their own licences and citations —
`hydra db download --list` prints each one, `hydra db info NAME` prints them
individually.
