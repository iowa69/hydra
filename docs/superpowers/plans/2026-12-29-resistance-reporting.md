# Resistance Reporting Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Put the version in the download's name, turn the cumulative Summary into a gene-by-gene matrix, and flag genomes whose markers threaten or force a WHO AWaRe Reserve antibiotic.

**Architecture:** One new module, `src/hydra_win/reserve.py`, holds a curated table of Reserve agents and the rule that reads it; `excel.py` gains new columns that call it. Nothing in `src/hydra_amr/` changes, and no existing counting or scoring function is touched — the flags read the class and subclass already carried on every `Hit`.

**Tech Stack:** Python 3.9+, openpyxl, pytest. tkinter for the window. PyInstaller for the build.

**Spec:** `docs/superpowers/specs/2026-12-29-resistance-reporting-design.md`

## Global Constraints

- **Additive only.** These must be byte-identical afterwards on the three reference genomes: `resistance_score()`, `virulence_score()`, `INTRINSIC_DETERMINANTS`, `is_intrinsic()`, `calls.py`, `amr_rows()`, `primary_genes()`, `category_counts()`, every per-category matrix sheet, `All_hits`, `AMR_to_check`.
- **No change to `src/hydra_amr/`.**
- Wording is "marker found", never "resistant". Every flag names its determinant.
- A cell is one of three states: flagged, clear, or **not assessed for this species**. Never a bare blank where the evidence was never applied.
- Determinant matching is a **case-insensitive full-match regex** against the gene name, so `fosA` cannot match `fosA3`.
- Target version string for this work: `1.5.1`.
- The `db` folder from 1.5.0 must still import after the folder rename.

## Review Focus

1. **A genome with no species call** (`species.name == "unknown"`, `organism is None`): the intrinsic exclusion must exclude nothing rather than crash, and mutation-only columns read "not assessed". Test in Task 2.
2. **One gene in two categories** — `acrB` is an AMR call in CARD and a virulence call in VFDB, in the same genome. Columns are keyed `(category, gene)`, so both appear, under their own group headers. Test in Task 5.
3. **A cumulative run of a single genome** — the matrix must still be written, with one data row. Test in Task 5.
4. **A run mixing species** — rare but must not break: MLST loci columns from two schemes coexist, namespaced per scheme, and a genome typed under the other scheme leaves them blank. Test in Task 4.
5. **More columns than Excel allows** — the gene block is dropped with a visible note rather than writing a file Excel refuses to open. Test in Task 5.

---

### Task 1: The version in the download

**Files:**
- Modify: `packaging/hydra-win.spec:46,52`
- Modify: `.github/workflows/build.yml:56` (zip name), `:166` (the rename on release)
- Modify: `tools/ci.py` (`APP = "HYDRA-Win"`, `cmd_package`, `cmd_smoke`, `cmd_build_db`)
- Modify: `src/hydra_win/databases.py:579-582` (`HYDRA-Win/db` lookup)
- Modify: `README.md:35`, `docs/windows.md:8,32`
- Test: `tests/test_databases.py`, `tests/test_versions.py`

**Interfaces:**
- Produces: the unzipped folder is `HYDRA-Win-v<version>`; the published asset is `HYDRA-Win-v<version>-windows-x64.zip`.

- [ ] **Step 1: Write the failing tests**

```python
# tests/test_databases.py
def test_a_db_folder_from_the_old_layout_still_imports(tmp_path):
    old = tmp_path / "HYDRA-Win" / "db"          # 1.5.0 and earlier
    ...
    assert databases.database_root(old.parent) == old

def test_a_db_folder_from_the_versioned_layout_imports(tmp_path):
    new = tmp_path / "HYDRA-Win-v1.5.1" / "db"
    ...
    assert databases.database_root(new.parent) == new
```

```python
# tests/test_versions.py
def test_the_windows_download_links_point_at_the_release_page():
    for name in ("README.md", "docs/windows.md"):
        text = (ROOT / name).read_text(encoding="utf-8")
        assert "releases/latest/download/HYDRA-Win" not in text
        assert "releases/latest" in text
```

- [ ] **Step 2: Run them and verify they fail**

Run: `python -m pytest tests/test_databases.py -k layout tests/test_versions.py -v`
Expected: FAIL — the versioned layout is not recognised, and the README still links a fixed file name.

- [ ] **Step 3: Rename the folder and the asset**

In `packaging/hydra-win.spec`, `COLLECT(name=...)` and `EXE(name=...)` take `HYDRA-Win-v{version}` read from `hydra_win.__version__`. In `build.yml`, drop the `mv windows/*.zip release/HYDRA-Win-windows-x64.zip` line so the versioned name is published as built. In `tools/ci.py`, resolve the app folder by glob `HYDRA-Win*` instead of the constant where it names a built folder.

- [ ] **Step 4: Teach `databases.py` both layouts**

Extend the root search at `databases.py:579-582` to try `folder`, `folder/db`, `folder/HYDRA-Win/db`, and `folder/HYDRA-Win-v*/db` (first match wins, sorted for determinism).

- [ ] **Step 5: Point the buttons at the release page**

`README.md` and `docs/windows.md`: the Windows button links to `https://github.com/iowa69/hydra/releases/latest`, and the prose says the zip is named for its version.

- [ ] **Step 6: Run the tests**

Run: `python -m pytest tests/test_databases.py tests/test_versions.py tests/test_paths.py -q`
Expected: PASS

- [ ] **Step 7: Commit**

```bash
git add -A && git commit -m "The download carries its version in its name"
```

---

### Task 2: The Reserve table and the rule

**Files:**
- Create: `src/hydra_win/reserve.py`
- Test: `tests/test_reserve.py`

**Interfaces:**
- Consumes: `hydra_amr.records.Hit`, `SampleResult`.
- Produces:

```python
@dataclass(frozen=True)
class Agent:
    name: str                       # "Linezolid"
    kind: str                       # "reserve" | "escalation"
    genes: tuple[str, ...] = ()     # full-match regexes on the gene name
    mutations: tuple[str, ...] = () # full-match regexes on the mutated protein
    tokens: tuple[str, ...] = ()    # catalogue subclass tokens this agent owns
    taxgroups: tuple[str, ...] = () # where mutation evidence exists; () = anywhere

@dataclass(frozen=True)
class Flag:
    agent: str
    level: str          # "flag" | "check" | "not assessed"
    determinant: str    # the gene or mutation that fired, "" when not assessed
    why: str            # one sentence for the cell note

AGENTS: tuple[Agent, ...]
INTRINSIC_TO: dict[str, tuple[str, ...]]   # regex -> species-name fragments
def flags(result: SampleResult, counted: Sequence[Hit]) -> list[Flag]
def unclassified(meta_rows: Iterable[tuple[str, str, str]]) -> list[str]
```

`flags()` returns one `Flag` per agent in `AGENTS` order, including `level="not assessed"` ones. `unclassified()` takes `(gene, class, subclass)` rows and returns gene names carrying a token owned by some agent but matched by no agent's `genes`.

- [ ] **Step 1: Write the failing tests**

```python
# tests/test_reserve.py — the anti-goal table from the spec, as tests
@pytest.mark.parametrize("gene, species", [
    ("fosA", "Klebsiella pneumoniae"), ("fosB", "Staphylococcus aureus"),
    ("mepA", "Staphylococcus aureus"), ("erm(C)", "Staphylococcus aureus"),
    ("blaSHV-12", "Klebsiella pneumoniae"), ("blaPDC-219", "Pseudomonas aeruginosa"),
    ("oqxA", "Klebsiella pneumoniae")])
def test_an_ordinary_gene_of_that_species_raises_nothing(gene, species):
    assert _fired(reserve.flags(_result(species), [_hit(gene)])) == []

@pytest.mark.parametrize("gene, agent", [
    ("cfr", "Linezolid"), ("cfr(B)", "Linezolid"), ("optrA", "Linezolid"),
    ("poxtA", "Linezolid"), ("mcr-1.1", "Colistin"), ("tet(X4)", "Tigecycline"),
    ("blaKPC-31", "Ceftazidime-avibactam"), ("vanA", "VRE"), ("mecA", "MRSA")])
def test_a_reserve_determinant_fires(gene, agent):
    assert (agent, "flag") in _fired(reserve.flags(_result("Enterococcus faecium"), [_hit(gene)]))

def test_fosA3_is_acquired_even_in_klebsiella():          # regex is a full match
    assert ("Fosfomycin", "flag") in _fired(
        reserve.flags(_result("Klebsiella pneumoniae"), [_hit("fosA3")]))

def test_a_mutation_is_a_check_not_a_flag():
    hit = _mutation("mprF", "L431F")
    assert ("Daptomycin", "check") in _fired(
        reserve.flags(_result("Staphylococcus aureus", organism="Staphylococcus_aureus"), [hit]))

def test_a_species_the_mutation_data_never_covers_says_not_assessed():
    got = {f.agent: f.level for f in reserve.flags(_result("Proteus mirabilis"), [])}
    assert got["Daptomycin"] == "not assessed"

def test_an_unknown_species_excludes_nothing_and_does_not_crash():
    assert ("Fosfomycin", "flag") in _fired(
        reserve.flags(_result("unknown", organism=None), [_hit("fosA")]))
```

- [ ] **Step 2: Run them and verify they fail**

Run: `python -m pytest tests/test_reserve.py -v`
Expected: FAIL — `No module named 'hydra_win.reserve'`

- [ ] **Step 3: Write the table**

`AGENTS` covers the WHO AWaRe Reserve agents that the shipped catalogue can evidence, plus the two escalation entries. Agents sharing determinants share one entry, named for both: Linezolid/tedizolid, Colistin/polymyxin B, Tigecycline/eravacycline/omadacycline. Starting content, each `genes` entry a regex:

| name | kind | genes | mutations | taxgroups |
|---|---|---|---|---|
| Linezolid (tedizolid) | reserve | `cfr(\(\w\))?`, `cfr-\w+`, `optrA`, `poxtA\d*(-\w+)?` | `rplC`, `rplD`, `rplV` | *S. aureus*, *E. faecium*, *E. faecalis*, *S. pneumoniae* |
| Daptomycin | reserve | `drc[ABRS]` | `mprF`, `walK`, `cls`, `pgsA`, `liaF`, `liaR`, `liaS`, `dltC`, `vraS`, `yybT`, `gshF`, `cdsA` | *S. aureus*, *E. faecium*, *E. faecalis*, *S. pneumoniae* |
| Colistin (polymyxin B) | reserve | `mcr-[\d.]+`, `mcr-\d+\.\d+` | `pmrA`, `pmrB`, `pmrC`, `mgrB`, `phoP`, `phoQ`, `lpxA`, `lpxC`, `lpxD`, `crrB`, `eptB` | the colistin taxgroups |
| Tigecycline (eravacycline, omadacycline) | reserve | `tet\(X[3-9]\)`, `tmex[CD]\d`, `toprJ\d` | `ramR`, `rpsJ`, `adeL`, `adeS` | the tigecycline taxgroups |
| Ceftazidime-avibactam (aztreonam-avibactam) | reserve | `blaKPC-(31\|35\|62\|160\|21\|27)`, `blaGES-55`, `blaCMY-219` | `envZ`, `ftsI`, `baeS`, `baeR`, `ampD`, `acrB`, `cpxA` | the avibactam taxgroups |
| Cefiderocol | reserve | — | `cirA`, `baeR`, `baeS`, `ftsI` | the cefiderocol taxgroups |
| Plazomicin | reserve | `aac\(2'\)-Ia`, `aph\(2''\)-IVa`, `grdA`, `armA`, `rmt[A-H]\d*` | — | () |
| Quinupristin-dalfopristin | reserve | `vat\(\w\)`, `vga\(\w\)(-\w+)?`, `cfr(\(\w\))?` | — | () |
| Lefamulin | reserve | `cfr(\(\w\))?`, `lsa\(\w\)`, `vga\(\w\)(-\w+)?` | — | () |
| Fosfomycin (IV) | reserve | `fosA[2-9]\d*`, `fosA1\d`, `fosC2`, `fosL\d` | — | () |
| Ceftaroline (ceftobiprole) | reserve | `mecA-ceftar` | `pbp2a`, `pbp4` | *S. aureus* |
| MRSA | escalation | `mecA`, `mecB`, `mecC`, `mecD` | — | () |
| VRE | escalation | `van[ABDEFGILMN]`, `van[ABDEFGILMN]-\w+` | — | () |
| Carbapenemase | escalation | `blaKPC-\d+`, `blaNDM-\d+`, `blaVIM-\d+`, `blaIMP-\d+`, `blaOXA-(23\|24\|40\|48\|58\|181\|232)\S*`, `blaGES-\d+`, `blaSPM-\d+`, `blaSIM-\d+`, `blaGIM-\d+` | — | () |

`tokens` per agent are the catalogue subclass tokens it owns, for Task 8's drift test: LINEZOLID, TEDIZOLID, OXAZOLIDINONE, DAPTOMYCIN, LIPOPEPTIDE, COLISTIN, TIGECYCLINE, AVIBACTAM, CEFIDEROCOL, PLAZOMICIN, STREPTOGRAMIN A, PLEUROMUTILIN, FOSFOMYCIN, CEFTAROLINE, METHICILLIN, VANCOMYCIN, CARBAPENEM.

`INTRINSIC_TO` starts with the spec's table, matched by substring against `result.species.name`:

```python
INTRINSIC_TO = {
    r"fosA": ("Klebsiella", "Enterobacter", "Serratia", "Pseudomonas"),
    r"fosB": ("Staphylococcus", "Bacillus", "Listeria"),
    r"mepA": ("Staphylococcus",),
    r"oqx[AB]\d*": ("Klebsiella",),
    r"vanC\d?(/\d)?": ("Enterococcus gallinarum", "Enterococcus casseliflavus"),
    r"van[RSTXY]+-C\w*": ("Enterococcus gallinarum", "Enterococcus casseliflavus"),
    r"blaPDC-\d+": ("Pseudomonas",),
    r"blaSHV-\d+": ("Klebsiella",),       # CEFIDEROCOL token, but SHV is everywhere here
    r"icr-Mo": ("Moraxella",),
    r"alm[EFG]": ("Vibrio",),
    r"vanG\S*": ("Clostridioides",),
}
```

- [ ] **Step 4: Implement `flags()` and `unclassified()`**

`flags()` walks `AGENTS`; for each, matches `counted` hits against `genes` (level `flag`) and against `mutations` via the mutated protein name (level `check`); drops any match whose gene matches an `INTRINSIC_TO` regex whose species fragments appear in `result.species.name`; and when an agent produced nothing, reports `not assessed` if its evidence is mutation-only and `result.species.organism` is outside its `taxgroups`, otherwise `clear`.

- [ ] **Step 5: Run the tests**

Run: `python -m pytest tests/test_reserve.py -v`
Expected: PASS

- [ ] **Step 6: Commit**

```bash
git add src/hydra_win/reserve.py tests/test_reserve.py
git commit -m "A curated table of the WHO AWaRe Reserve agents, and the rule that reads it"
```

---

### Task 3: Flags in the single-genome workbook

**Files:**
- Modify: `src/hydra_win/excel.py` — `write_genome_summary()` (`:843`)
- Test: `tests/test_reserve_workbook.py`

**Interfaces:**
- Consumes: `reserve.flags()` from Task 2.
- Produces: `excel.counted_hits(result) -> list[Hit]`, the counted calls of every category, for Tasks 3 and 6 to share.

- [ ] **Step 1: Write the failing test**

```python
def test_the_genome_summary_shows_a_reserve_block(tmp_path):
    result = _result_with("cfr")
    excel.write_genome_workbook(result, tmp_path / "g.xlsx", excel.RunInfo())
    rows = _kv_rows(load_workbook(tmp_path / "g.xlsx")["Summary"])
    assert rows["Linezolid (tedizolid)"].startswith("marker found: cfr")

def test_the_block_never_says_resistant(tmp_path):
    ...
    assert "resistant" not in text.lower()
```

- [ ] **Step 2: Run it and verify it fails**

Run: `python -m pytest tests/test_reserve_workbook.py -v`
Expected: FAIL — no such row

- [ ] **Step 3: Add `counted_hits(result)` and the Summary block**

`counted_hits()` returns `amr_rows(result)[0]`, plus `category_rows(result, cat)[0]` for stress, virulence and plasmid, plus the primary mutation hits. `write_genome_summary()` gains a `Reserve alerts` section above `Scores`, one row per fired flag, red fill for `flag`, amber for `check`, grey italic for `not assessed`; the text is `marker found: <determinant>` plus the agent's sentence.

- [ ] **Step 4: Run the tests**

Run: `python -m pytest tests/test_reserve_workbook.py tests/test_excel.py -q`
Expected: PASS

- [ ] **Step 5: Commit**

```bash
git add -A && git commit -m "The genome workbook names the Reserve agents a marker threatens"
```

---

### Task 4: MLST loci as columns

**Files:**
- Modify: `src/hydra_win/excel.py` — `cumulative_summary_rows()` (`:1349`)
- Test: `tests/test_excel_matrix.py`

**Interfaces:**
- Produces: `excel.mlst_locus_columns(results) -> list[tuple[str, str]]`, `(scheme, locus)` in scheme then locus order.

- [ ] **Step 1: Write the failing test**

```python
def test_each_mlst_locus_gets_its_own_column():
    titles, rows = excel.cumulative_summary_rows([_saureus_st8()])
    assert "arcC" in titles and "aroE" in titles
    assert "MLST profile" not in titles
    assert rows[0][titles.index("arcC")] == "3"

def test_two_schemes_namespace_their_loci():          # Review Focus 4
    titles, rows = excel.cumulative_summary_rows([_saureus_st8(), _ecoli_st43()])
    assert "saureus: arcC" in titles and "ecoli: dinB" in titles
    assert rows[0][titles.index("ecoli: dinB")] == ""      # the S. aureus genome
```

- [ ] **Step 2: Run them and verify they fail**

Run: `python -m pytest tests/test_excel_matrix.py -k mlst -v`
Expected: FAIL — `MLST profile` is still one column

- [ ] **Step 3: Implement**

`mlst_locus_columns()` collects `result.mlst.alleles` keys per scheme. A single scheme in the run gives bare locus names; two or more give `scheme: locus`. `cumulative_summary_rows()` drops `MLST profile` and emits these columns, each holding the allele exactly as `alleles` stores it (`5`, `~5`, `5?`, `-`), blank when the genome has no call under that scheme.

- [ ] **Step 4: Run the tests**

Run: `python -m pytest tests/test_excel_matrix.py tests/test_excel_fixes.py -q`
Expected: PASS

- [ ] **Step 5: Commit**

```bash
git add -A && git commit -m "The cumulative Summary gives every MLST locus its own column"
```

---

### Task 5: The gene matrix in the cumulative Summary

**Files:**
- Modify: `src/hydra_win/excel.py` — `cumulative_summary_rows()`, `write_cumulative_workbook()` (`:1694`)
- Test: `tests/test_excel_matrix.py`

**Interfaces:**
- Produces: `excel.summary_gene_columns(results) -> list[tuple[str, str, str]]` — `(category, drug class, gene)`, and `excel.SUMMARY_COLUMN_LIMIT = 16384`.

- [ ] **Step 1: Write the failing tests**

```python
def test_each_counted_gene_gets_a_column_holding_its_identity():
    titles, rows = excel.cumulative_summary_rows([_ec958()])
    assert "AMR genes" not in titles                  # the comma-separated cell is gone
    assert rows[0][titles.index("blaCTX-M-15")] == 100.0

def test_a_gene_absent_from_a_genome_is_blank():
    titles, rows = excel.cumulative_summary_rows([_ec958(), _usa300()])
    assert rows[1][titles.index("blaCTX-M-15")] == ""

def test_one_gene_in_two_categories_gets_two_columns():       # Review Focus 2
    cols = excel.summary_gene_columns([_with_acrB_as_amr_and_virulence()])
    assert [c for c in cols if c[2] == "acrB"] == [("AMR", "EFFLUX", "acrB"),
                                                   ("Virulence", "", "acrB")]

def test_a_single_genome_run_still_writes_the_matrix(tmp_path):   # Review Focus 3
    excel.write_cumulative_workbook([_ec958()], tmp_path / "c.xlsx")
    assert load_workbook(tmp_path / "c.xlsx")["Summary"].max_row >= 2

def test_too_many_columns_drops_the_block_with_a_note(monkeypatch, tmp_path):  # Review Focus 5
    monkeypatch.setattr(excel, "SUMMARY_COLUMN_LIMIT", 10)
    excel.write_cumulative_workbook([_ec958()], tmp_path / "c.xlsx")
    ws = load_workbook(tmp_path / "c.xlsx")["Summary"]
    assert "too many genes" in _notes_text(ws).lower()
    assert load_workbook(tmp_path / "c.xlsx")["Virulence_matrix"].max_column > 4
```

- [ ] **Step 2: Run them and verify they fail**

Run: `python -m pytest tests/test_excel_matrix.py -v`
Expected: FAIL — the gene cells are still comma-separated strings

- [ ] **Step 3: Implement the columns**

`summary_gene_columns()` reuses `matrix_data()` per category — AMR with stress, mutations, virulence, plasmids — so the Summary and the matrix sheets cannot disagree, and keys columns on `(category, class, gene)`. `cumulative_summary_rows()` drops the seven comma-separated columns (`AMR genes`, the to-check and other-catalogue columns, stress, mutations, virulence, plasmids) and emits one column per gene holding the best call's identity rounded to one decimal, `""` when absent. The to-check and other-catalogue text keeps its column; only gene lists become columns.

- [ ] **Step 4: Implement the writing**

`write_cumulative_workbook()` writes a group header row above the gene block (category, then drug class) with the existing `SECTION_FILL`, reuses `_fit_rotated()` for the gene names, freezes panes left of the gene block, and sets `auto_filter` over the identity columns. When `len(titles) > SUMMARY_COLUMN_LIMIT`, it omits the gene block and writes the note `The genes are on the matrix sheets: too many genes in this run for one Summary row.`

- [ ] **Step 5: Run the tests**

Run: `python -m pytest tests/test_excel_matrix.py tests/test_excel.py tests/test_excel_fixes.py -q`
Expected: PASS

- [ ] **Step 6: Commit**

```bash
git add -A && git commit -m "The cumulative Summary is a gene matrix, not a column of comma-separated lists"
```

---

### Task 6: The flag columns in the cumulative Summary

**Files:**
- Modify: `src/hydra_win/excel.py` — `cumulative_summary_rows()`, `write_cumulative_workbook()`
- Test: `tests/test_reserve_workbook.py`

**Interfaces:**
- Consumes: `reserve.flags()`, `reserve.AGENTS`, `excel.counted_hits()`.

- [ ] **Step 1: Write the failing test**

```python
def test_every_agent_has_a_column_and_fires_only_where_it_should():
    titles, rows = excel.cumulative_summary_rows([_usa300(), _hs11286()])
    assert rows[0][titles.index("MRSA")] == "mecA"
    assert rows[0][titles.index("Fosfomycin (IV)")] == ""        # fosB is intrinsic
    assert rows[1][titles.index("Carbapenemase")] != ""

def test_a_not_assessed_cell_says_so_rather_than_being_blank():
    titles, rows = excel.cumulative_summary_rows([_proteus()])
    assert rows[0][titles.index("Daptomycin")] == "not assessed"
```

- [ ] **Step 2: Run it and verify it fails**

Run: `python -m pytest tests/test_reserve_workbook.py -k column -v`
Expected: FAIL — no such columns

- [ ] **Step 3: Implement**

One column per entry in `reserve.AGENTS`, placed immediately left of the gene block, holding the determinant that fired or `""` or `not assessed`. `write_cumulative_workbook()` fills `flag` red and `check` amber from the existing palette, greys `not assessed`, and attaches `_note()` with the agent's sentence.

- [ ] **Step 4: Run the tests**

Run: `python -m pytest tests/test_reserve_workbook.py tests/test_excel_matrix.py -q`
Expected: PASS

- [ ] **Step 5: Commit**

```bash
git add -A && git commit -m "The cumulative Summary flags the Reserve agents each genome threatens"
```

---

### Task 7: The window

**Files:**
- Modify: `src/hydra_win/gui.py`, `src/hydra_win/core.py` (the per-genome log line)
- Test: `tests/test_gui_run.py`

**Interfaces:**
- Consumes: `reserve.flags()`.

- [ ] **Step 1: Write the failing test**

```python
def test_a_flagged_genome_says_so_in_the_log(gui_app):
    ...
    assert "MRSA (mecA)" in gui_app.log_text()
```

- [ ] **Step 2: Run it and verify it fails**

Run: `python -m pytest tests/test_gui_run.py -k flag -v`
Expected: FAIL

- [ ] **Step 3: Implement**

The per-genome log line gains the fired flags, agent and determinant, after the typing line. The genome row's existing columns are unchanged; a flagged genome's row is tinted with the window's existing warning colour.

- [ ] **Step 4: Run the tests**

Run: `xvfb-run -a python -m pytest tests/test_gui_run.py tests/test_gui.py -q`
Expected: PASS

- [ ] **Step 5: Commit**

```bash
git add -A && git commit -m "The window names the Reserve flags of each genome"
```

---

### Task 8: The guards

**Files:**
- Test: `tests/test_reserve_guards.py`

**Interfaces:**
- Consumes: `reserve.unclassified()`, the installed catalogue.

- [ ] **Step 1: Write the tests**

```python
def test_the_reference_genomes_raise_only_the_flags_we_can_justify():
    # the spec's expectation table, read from the committed smoke-test workbooks
    assert _fired("USA300") == {("MRSA", "flag")}
    assert _fired("EC958") == set()
    assert {a for a, _ in _fired("HS11286")} == {"Carbapenemase", "Colistin (polymyxin B)",
                                                 "Cefiderocol"}

def test_a_fixture_carrying_the_reserve_genes_raises_them():
    got = _fired_for(["cfr", "optrA", "vanA", "mcr-1.1"], "Enterococcus faecium")
    assert {a for a, _ in got} >= {"Linezolid (tedizolid)", "VRE", "Colistin (polymyxin B)"}

@pytest.mark.skipif(not _catalogue(), reason="no installed catalogue")
def test_no_catalogue_gene_bearing_a_reserve_token_is_unclassified():
    assert reserve.unclassified(_catalogue_rows()) == []
```

- [ ] **Step 2: Run them**

Run: `python -m pytest tests/test_reserve_guards.py -v`
Expected: the first two PASS; the third lists whatever the table misses.

- [ ] **Step 3: Close the gaps the third test reports**

Add each unclassified gene to the agent that owns it, or to `INTRINSIC_TO` with a one-line reason. Do not silence the test.

- [ ] **Step 4: Prove the work stayed additive**

Re-run the three reference genomes and compare against the 1.5.0 workbooks from
the released build. Every per-category matrix sheet, `All_hits`, `AMR_to_check`,
the `(n)` counts and the 0-3 score row must be identical; only the Summary's own
columns may differ.

Run: `python tools/compare_workbooks.py <1.5.0 smoke-test dir> <new dir>`
Expected: `only Summary differs` for all three.

- [ ] **Step 5: Run the whole suite**

Run: `/tmp/claude-1000/s/505441118566/scratchpad/suite.sh`
Expected: no failures; the same pass count as 1.5.0 plus the new tests.

- [ ] **Step 5: Commit**

```bash
git add -A && git commit -m "Guards: the reference genomes, a built fixture, and catalogue drift"
```

---

### Task 9: Documentation

**Files:**
- Modify: `docs/windows.md` (the Summary section, `:102`), `README.md`, `packaging/RELEASE_NOTES.md`, `docs/databases.md`
- Modify: the four version files to `1.5.1`
- Test: `tests/test_versions.py`

- [ ] **Step 1: Write the version to all four files**

`pyproject.toml`, `src/hydra_amr/__init__.py`, `conda-recipe/meta.yaml`, `CITATION.cff` → `1.5.1`; `CITATION.cff` date → the release date.

- [ ] **Step 2: Document the flags and the matrix**

`docs/windows.md` gains a section on the two kinds of flag, what each rests on, and that a flag is a marker rather than a susceptibility result, citing WHO AWaRe. `RELEASE_NOTES.md` gets a "What's new in 1.5.1" section ahead of the 1.5.0 notes.

- [ ] **Step 3: Run the version and claim tests**

Run: `python -m pytest tests/test_versions.py tests/test_names_and_claims.py -q`
Expected: PASS

- [ ] **Step 4: Commit**

```bash
git add -A && git commit -m "Version 1.5.1, and the documentation for the Reserve flags"
```
