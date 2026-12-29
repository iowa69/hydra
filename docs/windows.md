<p align="center"><img src="logo.png" alt="Hydra logo" width="112"></p>

<h1 align="center">HYDRA-Win</h1>

<p align="center"><b>Giovanni Lorenzin · IOWA-BioTech</b></p>

<p align="center">
  <a href="https://github.com/iowa69/hydra/releases/latest">
    <img src="https://img.shields.io/badge/%E2%AC%87%20Download%20HYDRA--Win%20for%20Windows-2ea44f?style=for-the-badge" alt="Download HYDRA-Win for Windows" height="56">
  </a>
  <br>
  <sub>One zip, about 95 MB, named for its version. Unzip, double-click <code>HYDRA-Win.exe</code>. No install.</sub>
</p>

HYDRA-Win analyses bacterial genome assemblies on an ordinary Windows PC. Give it one
FASTA file per genome. For each genome it writes one Excel workbook with:

* the species and the sequence type (MLST);
* the resistance genes and resistance mutations it carries;
* its virulence genes and plasmids;
* the typing a reference laboratory reports for that organism, such as the *spa* type
  of *S. aureus* or the serotype of a pneumococcus.

There is nothing to install: no conda, no administrator rights, no console window.
After the first launch it works without internet.

> HYDRA-Win tells you what is in the genome. It does not replace susceptibility
> testing: confirm any treatment decision with a phenotypic test.

## Start in three steps

1. Click **Download** above and take the Windows zip. Its name carries the
   version, such as `HYDRA-Win-v1.5.1-windows-x64.zip`, and it unzips to a
   folder of the same name, so two versions never get mixed up.
2. Unzip it into a folder you can write to, such as *Downloads* or *Desktop*. Not
   *Program Files*.
3. Double-click `HYDRA-Win.exe`.

The first time it starts, HYDRA-Win downloads four databases it isn't allowed to ship:
CARD, the Ridom *spa* database, hicap's capsule database and ShigEiFinder. This takes a
few minutes and happens only once. If there is no internet, everything else still
works, and every result says what could not be done. See
[The first-launch download failed](#the-first-launch-download-failed) to add them later.

## Analyse your genomes

**1. Add your genomes.** Drag FASTA files or folders onto the window, or click
**Add files…** or **Add folder…**. Each genome gets a row. *Sample* is the name its
results will be saved under: the name of the file. Files with the same name, such as the
`contigs.fasta` SPAdes writes for every sample, also get the name of their folder:
`S1\contigs.fasta` and `S2\contigs.fasta` become `S1_contigs` and `S2_contigs`. A name of
more than 100 characters loses its middle, shown as `..`, and keeps its start and its end.

<p align="center"><img src="screenshots/window-1-empty.png" alt="The empty HYDRA-Win window" width="860"></p>

<p align="center"><img src="screenshots/window-2-genomes-loaded.png" alt="Genomes in the table" width="860"></p>

HYDRA-Win analyses **assemblies only**: `.fasta`, `.fa`, `.fna` or `.fas` files, gzipped
or not. If you add raw reads (FASTQ), they are left out and a notice says how many.
Assemble them first, for example with SPAdes or Shovill.

<p align="center"><img src="screenshots/window-4-fastq-notice.png" alt="Notice that FASTQ files were not added" width="860"></p>

**2. Choose where the results go.** Pick a results folder. Tick
**Cumulative_results.xlsx** to also get one workbook that compares all your genomes.
Leave **Settings…** on Automatic unless you have a reason to change it (see
[Settings](#settings)).

**3. Click Run analysis.** The genomes run one after another. Each row shows its
progress, then the species, MLST, AMR genes and point mutations. If a genome fails, its
row says *Failed*, the log says why, and the other genomes carry on.

<p align="center"><img src="screenshots/window-5-running.png" alt="Analysis running" width="860"></p>

<p align="center"><img src="screenshots/window-6-finished.png" alt="Analysis finished with results in the table" width="860"></p>

**4. Open the results.** Double-click a finished row to open its workbook, or click
**Open results folder**. Each genome has its own folder:
`<results folder>\<sample>\<sample>.xlsx`.

A file that already has a report in the results folder keeps that name, and only a new run of
the same file replaces the report. If another file has the name, the folder is added
(`S3_contigs`), or a number if that is not enough (`contigs_2`); the log says so with the full
path. The same file means the same path: a new assembly saved over the old one replaces its
report. Each folder has a `hydra-win-source.txt` with the full path of the assembly; leave it
out if you share the folder and the path is private.

## Read your results correctly

Start with the **Summary** sheet. It has everything that matters for one genome, in
plain words.

<p align="center"><img src="screenshots/02-genome-summary.png" alt="Summary sheet of one genome" width="720"></p>

| On the Summary | What it means |
| --- | --- |
| **Species** and **Species confidence** | The species, and how sure the call is (`strong`, `good` or `weak`). *Species evidence* says how it was made. |
| **MLST ST** | The sequence type. |
| **AMR genes** | The resistance genes found **with confidence**: complete, close enough to the reference gene, and reported by NCBI's AMRFinderPlus. These are the genes that count. |
| **AMR genes to check** | Something that looks like a resistance gene but is not established: only part of it is there, it is too different from the reference, it is cut by the end of a contig, or a stop codon or an insertion breaks it. The reason is given for each. **These are not detections.** |
| **AMR genes in other catalogues only (not counted)** | Genes that only other databases list. Most are the bacterium's own pumps and regulators, which every isolate of the species carries. They are **not** evidence of acquired resistance. |
| **Point mutations / disruptions** | Resistance mutations and broken genes, each in one sentence with the resistance it is associated with. |
| **AMR drug classes** | The drug classes with a counted gene or an established mutation behind them. |
| **Scores** | Gram-negative resistance score (0-3). It counts only ESBL, carbapenemase and colistin resistance, so a Gram-positive such as *S. aureus* shows 0 here and that 0 says nothing about MRSA or vancomycin resistance: read the last-line markers above for those. Then ESBL, carbapenemase, colistin resistance and virulence score. |
| **Organism typing** | The typing for this organism. The *Typing* sheet gives every call with its evidence. |
| **Analyses NOT performed** | Shown first, highlighted, when a database was missing. |
| **Last-line antibiotic markers** | Shown after that, titled *not a susceptibility result*: each marker against a last-line antibiotic (red for a gene, amber for a mutation to confirm), or *none found*. A drug the mutation data does not cover for this species is named under *Not fully assessed*, so silence is never read as clear. See below. |

### Last-line antibiotic markers

Two different things are worth shouting about, and the block tells them apart.

**A Reserve antibiotic is threatened.** A marker against one of the antibiotics
in the WHO AWaRe **Reserve** group - linezolid, daptomycin, colistin,
tigecycline, cefiderocol, ceftazidime-avibactam, meropenem-vaborbactam,
plazomicin, quinupristin-dalfopristin, lefamulin, intravenous fosfomycin,
ceftaroline. The drug you would escalate **to** may not work.

**Escalation is forced.** MRSA, VRE, a carbapenemase. These are not resistance
to a Reserve agent; they are the reason a patient is on one. WHO's Reserve list
holds neither methicillin nor vancomycin, so a strict reading of AWaRe would
pass over an MRSA in silence. HYDRA-Win does not.

The carbapenemase line reads the subclass the reference catalogue gives the gene,
not a list of enzyme families, so a database update that adds a family is covered
the day it ships. One consequence is worth knowing: every *Acinetobacter
baumannii* carries a chromosomal oxacillinase of the OXA-51, OXA-213 or OXA-134
families, the catalogue gives those the same carbapenem label as an acquired
enzyme, and no field in the shipped data separates the two. So an *Acinetobacter*
raises this line on its own intrinsic gene. Whether that gene confers carbapenem
resistance depends on the insertion sequence upstream of it, which an assembly
alone does not settle; the note on the cell says so.

| What the cell says (cumulative workbook) | What it rests on |
| --- | --- |
| **marker found: `<gene>`** | An acquired gene, counted with confidence. |
| **marker found, to confirm: `<change>`** | A point mutation or a broken gene. Not every variant of these genes means non-susceptibility, so it needs confirming. |
| *(empty)* | Looked for, not found. |
| **not assessed** | The agent rests on point mutations, and the reference data holds none for this species. A blank here would not mean "none". |
| **genes only** | The acquired genes were looked for and not found, but the mutation data does not cover this species. Not a clear result. |

**A marker is not a susceptibility result.** These lines say what the assembly
carries, never what the isolate will do to a patient. Confirm with a
phenotypic test.

**What does not raise a flag,** on purpose: the genes a species carries anyway.
`fosA` in *Klebsiella*, `fosB` and `mepA` in the staphylococci, `oqxAB` in
*Klebsiella*, the intrinsic `blaPDC` of *Pseudomonas*, `vanC` in
*E. gallinarum* and *E. casseliflavus*, the accessory genes of a *van* cluster
without its ligase, `erm` alone where the combination needs a streptogramin A
determinant, and the porin losses that raise a carbapenem MIC without being a
carbapenemase. A flag that fires on every isolate of a species stops being
read.

For the same reason the fosfomycin line rests on the acquired `fosA` variants
alone. The catalogue also curates target and transporter mutations for
fosfomycin - `murA`, `ptsI`, `uhpT`, `glpT` - but `murA_G257D` is in every
USA300 and `ptsI_V25I` in reference ST131, so a cell that fired on those would
fire on ordinary isolates. They are still reported, on the mutation sheets (**Mutations_matrix** in the cumulative workbook, **Point_mutations** in each genome's).

A gene cut by the end of a contig raises nothing here either. The rest of the
workbook treats such a call as "loss of function not assessed", and a red cell
naming the change would say otherwise on nothing but assembly quality.

The same block appears on `Cumulative_results.xlsx`, one column per agent, to
the left of the genes.

**Gene names.** `blaKPC-2` means the gene is identical to KPC-2.
`blaKPC (closest blaKPC-2)` means it is a KPC gene that is *not* identical to any known
variant. It may be a new variant, and one amino acid can change what it does, so do not
read it as KPC-2.

**Five things to remember:**

1. Only the **AMR genes** line lists detections. Genes to check, and genes in other
   catalogues only, are not.
2. **"Not determined" never means "absent".** It always comes with its reason: a
   database that is not installed, a gene at the edge of a contig, an incomplete profile.
3. A gene **cut by a contig end** may well be whole in the bacterium. The assembly broke
   there, so the gene could not be checked.
4. **A genotype is not a phenotype.** A gene can be silent, and resistance can have a
   cause no database knows yet. Confirm with susceptibility testing.
5. **Every result says how it was made.** The app version, the databases and their
   versions and the settings are at the bottom of the Summary, so a result can be
   reproduced later.

### The other sheets

| Sheet | What it holds |
| --- | --- |
| `AMR_genes` | The resistance genes the Summary counts, one row per gene, with contig, position, identity and coverage. Stress genes (metals, biocides, heat) follow them. |
| `AMR_to_check` | Everything that looked like a resistance gene but is not counted, with the reason: genes to check first, then genes only other catalogues list. |
| `Point_mutations` | Each mutation: what changed, where, and what it means. |
| `Virulence` | Virulence genes. |
| `Plasmids` | Plasmid replicons. |
| `Typing` | Every typing call, with the evidence it rests on and its caveats. |
| `All_hits` | Every hit of every kind. |
| `Pivot` | Each gene against each database, coloured by identity. The *Confident call* column says whether a resistance gene is counted. |

When several databases find the same resistance gene, it is shown once, under NCBI
AMRFinderPlus's name. The other databases' calls stay on `All_hits` in grey, marked
`Primary call = no`, and are not counted twice. Colours
run from green (100% identity) through yellow and orange to red as identity falls.
Point mutations are blue, broken genes orange, and a gene cut by a contig end grey.

<p align="center"><img src="screenshots/03-genome-amr-genes.png" alt="AMR_genes sheet" width="900"></p>

<p align="center"><img src="screenshots/04-genome-point-mutations.png" alt="Point_mutations sheet" width="900"></p>

<p align="center"><img src="screenshots/10-genome-typing.png" alt="Typing sheet with evidence and caveats for every call" width="900"></p>

<p align="center"><img src="screenshots/06-genome-pivot.png" alt="Pivot sheet of one genome" width="900"></p>

### Comparing many genomes

With **Cumulative_results.xlsx** ticked and two or more genomes, the results folder also
holds `Cumulative_results.xlsx`: a *Summary* with one row per genome, and matrices of
genomes against AMR genes, mutations, virulence genes, plasmids and typing calls. The AMR
matrix holds the same genes the Summary counts; the rest are on its `AMR_to_check` sheet.

<p align="center"><img src="screenshots/07-cumulative-summary.png" alt="Cumulative summary, one row per genome" width="900"></p>

<p align="center"><img src="screenshots/08-cumulative-amr-matrix.png" alt="Cumulative AMR matrix" width="900"></p>

## If something goes wrong

### I only have reads (FASTQ)

HYDRA-Win does not analyse reads. Assemble them first (for example with SPAdes or
Shovill) and add the assemblies. The [`hydra` command](../README.md), on Linux or macOS, can analyse reads.

### The first-launch download failed

HYDRA-Win uses the Windows network settings, as your browser does, including a proxy
and your hospital's certificates. If the download still fails, click **Databases…**
under the window: it shows the reason, with **Retry download**.

<p align="center"><img src="screenshots/window-7-databases.png" alt="The Databases dialog" width="860"></p>

If this PC cannot reach the servers at all, copy the databases from a PC where the
download worked:

1. On that PC, copy its `db` folder (next to `HYDRA-Win.exe`, or in
   `%LOCALAPPDATA%\Hydra-win\db`) to a USB stick.
2. On this PC, click **Databases…** → **Import from folder…** and choose that folder.

Until then, analyses still run with everything else, MLST included, and every Summary
lists what was not done. A download that failed is tried again when
HYDRA-Win starts, when you click **Retry download**, and by a run after four hours. The log
gives the reason each time.

### A genome failed

Its row says *Failed*. The log in the window, and `hydra-win.log` in the results folder,
give the reason. The other genomes are not affected.

### Upgrading to a new version

Close the old version, then unzip the new one into its own folder. The databases an earlier version downloaded
are not picked up automatically, so the first launch downloads them again unless you
import them from the old folder with **Import from folder…**, pointing it at the old
`HYDRA-Win` folder or its `db` folder.

## Settings

Click **Settings…**. Every setting is **Automatic** unless you untick it and enter a
value. For most work, leave them all on Automatic.

On Automatic, genes are counted by NCBI AMRFinderPlus's own rules. Each Automatic row shows
the value it stands for, and moves if you change a setting it depends on.

| Setting | Automatic |
| --- | --- |
| **Which genes count** | |
| Identity to the reference | NCBI's own cut-off for each gene family (50-99%), 90% where it sets none |
| Share of the gene present | 90% |
| Also count genes AMRFinderPlus does not report | No: they are listed, not counted |
| **Partial genes and point mutations** | |
| List a partial gene from | 50% of the gene |
| Identity and share of a gene read for mutations | 90% and 90% |
| **Searching the databases** | |
| Use the cut-offs of | Automatic, or those of abricate (80% / 80%) or staramr (98% / 60%). This copies their cut-offs, not their whole method |
| Minimum identity | 80% (95% for PlasmidFinder, 90% for EcOH) |
| Minimum coverage | 60% of the gene (80% for EcOH) |
| One database at a time | The two values above |
| **Assembly and speed** | |
| Shortest contig searched | Every contig |
| Threads | All CPU cores. Changes speed only, never results |

*Which genes count* decides what the Summary, the AMR genes sheet and the matrix list. A
gene that falls short is listed under **AMR genes to check**, never dropped.
*Searching the databases* decides what is listed at all. Raising those values can also
remove a counted gene, if only such a match confirmed it, and it changes the virulence and
plasmid lists. The settings used are recorded on every Summary, which says so when the
counting rule is not the Automatic one. HYDRA-Win starts on Automatic every time.

## Command line

```
HYDRA-Win.exe --cli genome1.fasta genome2.fna.gz --out C:\results --cumulative
HYDRA-Win.exe --cli C:\assemblies --out C:\results
```

This runs exactly what the window runs.

| Option | What it does |
| --- | --- |
| `--out FOLDER` | Where the results go (required) |
| `--cumulative` | Also write `Cumulative_results.xlsx` |
| `--gene-identity PCT`, `--gene-coverage PCT` | What a resistance gene needs to be counted |
| `--count-other-databases` | Also count genes AMRFinderPlus does not report |
| `--partial-coverage PCT` | Least coverage at which a partial gene is listed |
| `--mutation-identity PCT`, `--mutation-coverage PCT` | What a gene needs to be read for point mutations |
| `--min-identity PCT`, `--min-coverage PCT` | Search cut-offs for every nucleotide database |
| `--db-cutoff DATABASE=IDENTITY/COVERAGE` | Cut-offs for one database, e.g. `card=95/auto`. Repeatable |
| `--min-contig BP` | Do not search contigs shorter than this |
| `--threads N` | Number of threads (default: all cores) |
| `--offline` | Don't download missing databases |
| `--log FILE` | Also write the log to `FILE` |
| `--db-status` | Show which databases are installed, and why a missing one failed |
| `--fetch-db` | Download the first-launch databases, then exit |
| `--import-db FOLDER` | Install the first-launch databases from a folder copied from another PC, then exit |
| `--version` | Print the version |

FASTQ files are skipped with one warning. The exit code is non-zero if a genome
failed, an input was missing or could not be read, or a workbook could not be saved.

## More detail

* [How HYDRA-Win makes its calls](how-it-works.md): the rules for resistance
  genes, point mutations and species, the typing for each organism and its limits, and
  what HYDRA-Win does and does not include.
* [Databases and licences](databases.md): every database, where it comes from, its
  licence and its citation.
* [Building and testing](building.md): how the release is built and tested, and
  how to run HYDRA-Win from source.

## Credit and licence

HYDRA-Win is by Giovanni Lorenzin · IOWA-BioTech and is MIT-licensed, like the rest of
[Hydra](https://github.com/iowa69/hydra), whose engine it runs. Please cite Hydra and the
databases you rely on (see [Databases and licences](databases.md)).
