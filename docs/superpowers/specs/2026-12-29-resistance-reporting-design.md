# Resistance reporting that works for every species

Design, 29 December 2026. Branch `next-1.5.1`, on top of the released 1.5.0.
Reviewed once by an engineer who had not seen the conversation; their findings
are folded in and marked where they changed the design.

## Why

Three complaints, all from using the released version:

1. **The download does not say which version it is.** The zip is published as
   `HYDRA-Win-windows-x64.zip` and unzips to a folder called `HYDRA-Win`. Two
   versions side by side on a desktop are indistinguishable.
2. **The cumulative Summary cannot be compared.** Every gene of a genome sits in
   one cell as comma-separated text: EC958's 216 virulence genes are a single
   string. You cannot sort, filter, count, or line two genomes up against each
   other. The same is true of the MLST profile, one cell of `arcC(3) aroE(3)…`.
3. **The score does not work.** It is a 0-3 ladder over ESBL, carbapenemase and
   colistin only. `mecA` scores 0. `vanA` scores 0. `cfr` scores 0. A
   daptomycin *mprF* mutation scores 0. It was built for *Klebsiella*, where it
   was validated against Kleborate, and says almost nothing anywhere else.

The user is a clinical microbiologist comparing sets of isolates, normally of
one species. What they need is a table they can read across, and a loud mark on
anything that threatens a last-line agent.

## The governing constraint

**Minimal intervention.** The analysis, the counting rules and the existing
outputs are, in the user's words, near perfect. Everything here is additive:
new columns and a new module. The work must not perturb what 1.5.0 produces.

Explicitly **not touched**:

- `src/hydra_win/calls.py` — the confident-call bar
- `amr_rows()`, `primary_genes()`, `category_counts()` — which genes are counted
- `resistance_score()`, `virulence_score()`, `INTRINSIC_DETERMINANTS`,
  `is_intrinsic()` — the Kleborate-validated path stays exactly as it is
- `src/hydra_amr/**` — the engine. The alert needs only the class and subclass
  already carried on every hit, so the engine needs no change at all.
- the per-category matrix sheets, `All_hits`, `AMR_to_check`, and the whole
  single-genome workbook except one new block

This also settles the reviewer's largest question — whether the confident-call
bar should move into the engine so the CLI could share it. It should not. That
refactor would touch the engine's own counts and risk the 0-3 score. The
Windows workbook gets this first; the `hydra` command follows separately.

## Goals

- The version appears in the zip name and in the unzipped folder name.
- The cumulative Summary becomes a presence/absence matrix: one column per gene,
  one column per MLST locus, no comma-separated lists.
- Resistance is readable for every species, from the catalogue's own labels.
- Two kinds of red flag (below), anchored on WHO AWaRe.

## Non-goals

- Predicting MIC or phenotype. Hydra reports markers found in a genome. Every
  flag names the determinant it rests on, and the wording stays "marker found",
  never "resistant".
- Inventing rules the databases carry no evidence for.
- Changing which genes are counted.

## Anti-goal — what would make this a failure

**A flag that fires on ordinary isolates.** Measured against the shipped
catalogue, not supposed:

| would wrongly fire | because |
|---|---|
| any *Klebsiella* | `fosA` is chromosomal, subclass FOSFOMYCIN |
| any *S. aureus* | `fosB` (FOSFOMYCIN) and `mepA` (subclass TIGECYCLINE) are chromosomal |
| most staphylococci | `erm(C)` carries STREPTOGRAMIN B |
| any SHV-12 *Klebsiella* | `blaSHV-12` is labelled `CEFIDEROCOL/CEPHALOSPORIN` |
| any *P. aeruginosa* | `blaPDC-219` and friends, the intrinsic AmpC, same label |
| ceftolozane-tazobactam, by broad class | matches 2,708 proteins — every cephalosporinase |

## What the databases can actually do

Checked against the installed catalogue.

- `meta.tsv` annotates **8,585 of 8,876** AMR reference proteins with a
  subclass, and the vocabulary names **85 individual antibiotics**, including
  DAPTOMYCIN, LINEZOLID, TEDIZOLID, CEFIDEROCOL, AVIBACTAM, TANIBORBACTAM,
  XERUBORBACTAM, PLAZOMICIN, TIGECYCLINE, COLISTIN, VANCOMYCIN, CEFTAROLINE.
- `AMRProt-mutation.tsv` carries the mutational mechanisms: daptomycin, 64
  entries (*mprF*, *walK*, *cls*, *pgsA*, *rpoB/rpoC*, *liaFSR*); linezolid, 9
  (*rplC*, *rplD*, *rplV*); the new inhibitor combinations (*ftsI*, *cirA*,
  *envZ*, *baeS*, and *blaKPC-31/-35/-62/-160*).
- Acquired linezolid genes: *cfr* and five relatives, *optrA*, *poxtA*.

Nothing new has to be downloaded. The work is to stop discarding this.

## Approaches considered

**A. Widen the 0-3 ladder.** Rejected: one ordinal cannot mean the same thing
across species, and its top would be redefined with every new agent.

**B. Hand-written clinical rules per species**, Kleborate-style, extended to
*S. aureus*, enterococci, *Acinetobacter*, *Pseudomonas*. Rejected as the
mechanism: a list we invent and maintain, covering only the species we write.

**C. Mechanical match — the subclass token names the agent.** Rejected, and this
is the reviewer's finding. It fails both ways at once: `optrA`, one of the genes
that motivated the feature, is labelled `FLORFENICOL/OXAZOLIDINONE` and would
never fire; while `blaSHV-12`, an everyday ESBL, is labelled CEFIDEROCOL and
would fire on routine isolates.

**D. A curated table, one row per agent, checked against the catalogue by a
test.** Chosen. The determinants that count are listed explicitly, so neither
failure above can happen. To stop the table rotting as NCBI adds genes, a test
lists every catalogue gene carrying a Reserve-agent token that the table does
not classify — so a database update reports itself instead of passing silently.

## The design

### 1. Version in the download

The build already produces `HYDRA-Win-v1.5.0-windows-x64.zip`; the release step
then renames it to a fixed name so `releases/latest/download/…` keeps working.
Instead:

- publish under the versioned name, and name the unzipped folder
  `HYDRA-Win-v1.5.0` (PyInstaller `COLLECT(name=…)`)
- the README and `docs/windows.md` buttons point at the release **page**
  (`releases/latest`), so they never go stale
- `databases.py` accepts `HYDRA-Win-v*/db` **and** keeps accepting
  `HYDRA-Win/db`, so a `db` folder copied from 1.5.0 still imports
- `tools/ci.py` and the smoke test follow the versioned folder

### 2. The cumulative Summary as a matrix

| block | columns |
|---|---|
| identity | Assembly, Species, Species confidence, MLST scheme, ST, Organism typing (headline), Input file |
| **MLST loci** | one per locus, namespaced by scheme, holding the allele as written (`5`, `~5`, `5?`, `-`). Replaces the single `MLST profile` cell. |
| counts | the existing `(n)` columns, unchanged |
| **flags** | the red-flag columns (below) |
| scores | the existing 0-3 score and its flags, kept |
| **genes** | one column per gene — AMR, stress, plasmid replicons, point mutations and virulence — grouped by category and drug class in a header row, as `AMR_matrix` already does |
| QC and warnings | unchanged |

**Cell content:** the identity percentage of the best call, blank when absent.
Presence/absence to read and filter, and it keeps how good the match was. The
existing matrix sheets already work this way.

**Virulence genes are included** (user, 29 December). The width worry was an
artefact: 345 virulence columns came from a run mixing three species, which is
not how the sheet is used. A column exists only for a gene found in at least one
genome of the run, and a real run is one species, so the union stays near one
genome's own count. A 50-genome *E. coli* run lands around 400-550 columns.

**Column names** use `label()`, as the matrix sheets do. Where a family-level
call carries a closest allele, that goes in the cell's note rather than the
header, so two calls of one family stay one column. `category_counts()` is not
changed, so a genome with two different alleles of one family counts 2 and fills
1 cell; a test records that rather than changing the count.

**Width guard**, a backstop only: Excel allows 16,384 columns. The writer counts
first and, if the matrix would not fit, keeps the matrix sheets and omits the
Summary's gene block with a note saying so.

The comma-separated gene cells are what goes. Every call is still on `All_hits`.

### 3. Two kinds of red flag

The reviewer found that a strict WHO Reserve anchor flags neither MRSA nor VRE,
because methicillin is not an AWaRe agent and vancomycin is Watch, not Reserve.
The user settled it: both must be flagged. They are different things, so they
get different columns.

**Reserve threatened** — a marker against a WHO AWaRe Reserve agent itself. The
drug you would escalate *to* may not work. Examples: `cfr`, `optrA`, `poxtA`
(linezolid); `mcr` (colistin); `tet(X4)`, `tmexCD-toprJ` (tigecycline);
`blaKPC-31` (ceftazidime-avibactam); `drcABRS` (daptomycin).

**Escalation forced** — the isolate already needs a Reserve agent. `mecA`/`mecC`
(MRSA), `vanA`/`vanB` (VRE), and any carbapenemase. These are not Reserve-agent
resistance; they are why the patient is on one.

Both are red. Keeping them apart is what makes each readable: HS11286 is
properly flagged "escalation: carbapenemase", not "cefiderocol resistant".

A genome raises a flag when all three hold:

1. the call is **counted** — it passes the confident-call bar of 1.5.0; and
2. the determinant is **in the curated table** for that agent; and
3. it is **not intrinsic to the called species**.

Condition 3 keys on **Hydra's own species call**, not the AMRFinderPlus
taxgroup. The reviewer caught this: there are only 32 taxgroups and they do not
include *E. gallinarum*, *E. casseliflavus*, *Bacillus* or *Listeria*, so an
exclusion list keyed that way would compile, pass the tests and do nothing for
the very species it was written for. The new list lives in the new module and
leaves `INTRINSIC_DETERMINANTS` alone, so the validated ciprofloxacin behaviour
is untouched.

**Two levels, because the evidence differs:**

- **Flag (red)** — an acquired gene in the table.
- **Check (amber)** — a point mutation or a loss of function: *mprF*, *walK*,
  *rplC*, *cirA*, *ftsI*, *envZ*. Not every *mprF* variant means daptomycin
  non-susceptibility, and HS11286's truncated *cirA* is a genuine cefiderocol
  question rather than an answer.

**Three states, not two.** `AMRProt-mutation.tsv` is scoped to 32 taxgroups;
for a species outside them no point mutation is ever called, so a
mutation-based column would be vacuously empty and a reader would take the blank
as "no marker". This codebase has been bitten by that twice already (PATCH 9 in
`lineage.py`, and the typing matrix's coloured "not determined"). So a cell is
*flagged*, *clear*, or **not assessed for this species**, shown greyed.

### Where the flags appear

- genome workbook: a `Reserve alerts` block at the top of Summary, red
- cumulative workbook: the flag columns above
- the window: in the genome's row and in the log line
- the `hydra` command: later, separately, per the governing constraint

### Presentation

The user asked for this polished. Rotated headers and frozen panes as the
existing matrices use; the flag columns immediately left of the gene block so
they are on screen with the genome name; red and amber from the workbook's
existing palette, no new colours; every flag cell carries a note naming the
determinant and the rule that fired; "not assessed" greyed, never blank.

## Settled with the user, 29 December

- The anchor is the **WHO AWaRe Reserve group** (30 agents, from
  `aware.essentialmeds.org/list`), **plus** `mecA`/`mecC`, `vanA`/`vanB` and
  carbapenemases as escalation markers.
- **Virulence genes go into the Summary matrix** with everything else.
- A point mutation shows as **check**, not flag.
- **Minimal intervention**: additive only; the engine and the counting rules
  stay as they are.

## What is left to the builder

- Exact column order inside the gene block, and which agents share a column
  (tedizolid with linezolid, polymyxin B with colistin, eravacycline and
  omadacycline with tigecycline).
- Colour choices within the existing palette; column widths.
- Whether the curated table is a Python literal or a shipped TSV.

## Checks this change must pass

The headline check is **not** "no flags on the reference genomes" — that was
wrong, because two of them should legitimately flag. It is that every flag they
raise is one we can justify, and none of the false ones above appears:

| genome | expected |
|---|---|
| USA300 | escalation: MRSA (`mecA`). **No** Reserve-threatened flag. Specifically no fosfomycin (`fosB`), no tigecycline (`mepA`), no quinupristin-dalfopristin (`erm(C)`). |
| HS11286 | escalation: carbapenemase. Reserve threatened: colistin (`pmrB` truncation, already counted). Check: cefiderocol (`cirA` truncation). **No** fosfomycin flag from `fosA`, no tigecycline flag from `oqxAB`. |
| EC958 | ESBL only; no Reserve-threatened flag, no escalation flag. |

Plus:

- a built fixture carrying `cfr`, `optrA`, `vanA` and `mcr-1` raises exactly the
  expected flags — no reference genome here carries them
- the catalogue-drift test: every gene bearing a Reserve token is either in the
  table or listed by the test as unclassified
- the 0-3 score, the counts and the matrix sheets are byte-identical to 1.5.0 on
  all three reference genomes — the proof that the work stayed additive
- the full suite, and the Windows build, as for 1.5.0
