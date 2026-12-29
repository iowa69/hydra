"""Excel workbooks: one per genome, plus the optional cumulative workbook.

Both are built from upstream :class:`hydra_amr.records.SampleResult` objects
with openpyxl only. Colours are written as explicit cell fills rather than
conditional formatting, so they look the same in Excel, LibreOffice and any
viewer, and the tests can check them.
"""

from __future__ import annotations

import math
import re
import textwrap
from collections import OrderedDict
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Iterable, Sequence

from openpyxl import Workbook
from openpyxl.comments import Comment
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter
from openpyxl.worksheet.worksheet import Worksheet

from hydra_amr.records import Hit, SampleResult, TypingResult
from hydra_amr.typing.lineage import resistance_score
from hydra_amr.typing.organisms import _hinf_nmen_common as capsule_wording
from hydra_amr.typing.organisms import registry as organisms

from . import calls as confidence
from . import reserve
from .calls import tool_bar

# ---------------------------------------------------------------- categories
AMR = "AMR"
STRESS = "Stress"
MUTATION = "Point mutation"
VIRULENCE = confidence.VIRULENCE
PLASMID = confidence.PLASMID
TYPING = "Typing"
OTHER = "Other"
CATEGORY_ORDER = (AMR, STRESS, MUTATION, VIRULENCE, PLASMID, TYPING, OTHER)

#: Per-genome sheet names, in workbook order.
GENOME_SHEETS = ("Summary", "AMR_genes", "AMR_to_check", "Point_mutations", "Virulence", "Plasmids",
                 "Typing", "All_hits", "Pivot")
#: Cumulative workbook sheet names, in workbook order.
CUMULATIVE_SHEETS = ("Summary", "AMR_matrix", "AMR_to_check", "Mutations_matrix",
                     "Virulence_matrix", "Plasmids_matrix", "Typing_matrix", "All_hits")

MUTATION_METHODS = ("POINTX", "POINTN", "POINTP", "POINTR", "DISRUPTX", "SUSCEPTIBLEX")


def category(hit: Hit) -> str:
    """The workbook category a hit belongs to."""
    if hit.resolution == "POINT" or hit.method in MUTATION_METHODS:
        return MUTATION
    etype = (hit.element_type or "").upper()
    if etype == "AMR":
        return AMR
    if etype == "STRESS":
        return STRESS
    if etype == "VIRULENCE":
        return VIRULENCE
    if etype == "PLASMID":
        return PLASMID
    if etype in ("SEROTYPE", "TYPING"):
        return TYPING
    return OTHER


def label(hit: Hit) -> str:
    """Gene name, or the mutation itself (``gyrA_S83L``, ``ompK35_G134AfsTer11``)."""
    detail = getattr(hit, "mutation", None)
    if category(hit) == MUTATION and detail is not None and detail.symbol:
        return detail.symbol
    if category(hit) == MUTATION and hit.note:
        first = hit.note.split()[0].rstrip(";,")
        if first.startswith(hit.gene) and first != hit.gene:
            return first
    return hit.gene


#: Which categories each raw sheet holds.
SHEET_CATEGORIES = {
    "AMR_genes": (AMR, STRESS),
    "Point_mutations": (MUTATION,),
    "Virulence": (VIRULENCE,),
    "Plasmids": (PLASMID,),
}

# --------------------------------------------------------------------- style
HEADER_FILL = PatternFill("solid", fgColor="1F4E78")
HEADER_FONT = Font(bold=True, color="FFFFFF")
TITLE_FONT = Font(bold=True, size=14, color="1F4E78")
SECTION_FILL = PatternFill("solid", fgColor="D9E1F2")
SECTION_FONT = Font(bold=True, color="1F4E78")
REDUNDANT_FONT = Font(color="808080")
PARTIAL_FONT = Font(italic=True)
#: A row whose gene is cut by a contig end. The call is kept -- hiding it would
#: hide a real finding behind an assembly artefact -- but it is not a confirmed
#: loss of function and nothing in the row may let it pass for one, so it is
#: greyed and struck through wherever a reader meets only a single cell of it
#: (a matrix cell, a pivot cell), as well as saying so in words.
NOT_CONFIRMED_FONT = Font(italic=True, strike=True, color="7F7F7F")
#: The contig-end test lives in calls.py so the workbook and the Reserve flags
#: apply one rule.
is_contig_end = confidence.is_contig_end


def weak_font(hit: Hit) -> Font | None:
    """The font for a call that is not a confirmed result, or None."""
    if is_contig_end(hit):
        return NOT_CONFIRMED_FONT
    if hit.resolution == "PARTIAL":
        return PARTIAL_FONT
    return None
THIN = Side(style="thin", color="BFBFBF")
CELL_BORDER = Border(left=THIN, right=THIN, top=THIN, bottom=THIN)

#: (lower bound of %identity, fill colour, legend label), best first.
IDENTITY_BANDS = (
    (99.95, "63BE7B", "100%"),
    (98.0, "A9D18E", "98-99.9%"),
    (95.0, "FFEB84", "95-97.9%"),
    (90.0, "FFC266", "90-94.9%"),
    (0.0, "F8696B", "<90%"),
)
MUTATION_COLOUR = "8EA9DB"
CATEGORY_COLOURS = {
    AMR: "FCE4D6", STRESS: "FFF2CC", MUTATION: "DDEBF7", VIRULENCE: "E2EFDA",
    PLASMID: "EDE7F6", TYPING: "EDEDED", OTHER: "FFFFFF",
}


def identity_colour(identity: float | None) -> str | None:
    if identity is None:
        return None
    for floor, colour, _label in IDENTITY_BANDS:
        if identity >= floor:
            return colour
    return IDENTITY_BANDS[-1][1]


def _fill(colour: str | None) -> PatternFill | None:
    return PatternFill("solid", fgColor=colour) if colour else None


_ILLEGAL = re.compile(r"[\x00-\x08\x0b\x0c\x0e-\x1f]")
#: Not characters at all, such as the undecodable part of a file name: a workbook
#: that holds one is damaged.
_NOT_TEXT = re.compile("[\ud800-\udfff\ufffe\uffff]")


def _clean(value):
    """Excel refuses control characters; strip them from free text."""
    if isinstance(value, str):
        return _NOT_TEXT.sub("\ufffd", _ILLEGAL.sub("", value))
    return value


class _Sheet(Worksheet):
    """A sheet that cleans whatever is written to it."""

    def cell(self, row, column, value=None):
        return super().cell(row, column, _clean(value))


class _Book(Workbook):
    """A workbook, empty at first, of such sheets."""

    def __init__(self):
        super().__init__()
        self.remove(self.active)

    def create_sheet(self, title=None, index=None):
        ws = super().create_sheet(title, index)
        ws.__class__ = _Sheet  # openpyxl always makes its own kind
        return ws


def _note(text: str) -> Comment:
    """A cell note in a box as large as its text: Excel hides what does not fit."""
    text = _clean(text)
    return Comment(text, "HYDRA-Win", width=320, height=20 + 16 * _lines(text, 48))


def _no_formulas(wb: Workbook) -> None:
    """Keep text that starts with '=', such as a contig name, as text: openpyxl takes
    it for a formula, and the workbooks hold none."""
    for ws in wb:
        for row in ws.iter_rows():
            for cell in row:
                if cell.data_type == "f":
                    cell.data_type = "s"


#: What the engine advises when typing data is missing: commands HYDRA-Win has not got.
_ENGINE_ADVICE = re.compile(
    r"(?P<install>Install it with:\s+hydra db .*)"
    r"|(?:[Rr]e-)?[Rr]un (?:the module's fetch\(\)(?: first)?|the \w+ fetch step|'hydra db [^']*')"
    r"(?: or 'hydra db [^']*')?"
    r"|(?<=\()hydra db [^)]*(?=\))", re.DOTALL)
APP_ADVICE = "open Databases… and use Retry download or Import from folder"
#: The folder or file it names before that advice, which says nothing to a user.
_ENGINE_PATH = re.compile(
    r" (?:\(|under |at )(?:[A-Za-z]:)?[\\/][^;]*?(?=, so the |; " + APP_ADVICE + ")")


def app_advice(text: str) -> str:
    """A caveat or warning of the engine, with advice that can be followed in HYDRA-Win."""
    advised = _ENGINE_ADVICE.sub(
        lambda found: ("To install it, " if found["install"] else "") + APP_ADVICE, text or "")
    return text if advised == text else _ENGINE_PATH.sub("", advised)


# ---------------------------------------------------------------- hit tables
HIT_COLUMNS: tuple[tuple[str, str], ...] = (
    ("Contig", "sequence"),
    ("Start", "start"),
    ("End", "end"),
    ("Strand", "strand"),
    ("Gene", "gene"),
    # The verdict sits next to the name, so no reader takes a gene to check or
    # one only another catalogue lists for a detection.
    ("Confident call", "_confident"),
    ("Closest allele (when named by family)", "closest"),
    ("Database", "database"),
    ("Identity (%)", "identity_pct"),
    ("Coverage (%)", "coverage_pct"),
    ("Drug class", "drug_class"),
    ("Subclass", "subclass"),
    ("Product", "product"),
    ("Accession", "accession"),
    ("Element type", "element_type"),
    ("Element subtype", "element_subtype"),
    ("Method", "method"),
    ("Resolution", "resolution"),
    ("Reference span", "coverage"),
    ("Gaps", "gaps"),
    ("Primary call", "primary"),
    ("Note", "note"),
)


def hit_values(hit: Hit, confident: str = "") -> list:
    """The raw columns of one hit; *confident* is its Confident call cell."""
    out = []
    for _title, attr in HIT_COLUMNS:
        if attr == "_confident":
            out.append(confident)
            continue
        value = getattr(hit, attr)
        if attr in ("identity_pct", "coverage_pct"):
            value = round(float(value), 2)
        elif attr == "primary":
            value = "yes" if value else "no (same locus as a better call)"
        out.append(_clean(value))
    return out


#: The leading columns of the Point_mutations sheet: what changed, where, and
#: what it means. The raw hit columns follow them.
MUTATION_COLUMNS: tuple[tuple[str, str, int], ...] = (   # title, MutationDetail field, width
    ("Mutation", "symbol", 24),
    ("Type of call", "type_label", 30),
    ("Gene", "gene", 9),
    ("Protein change", "protein_change", 15),
    ("Protein change (HGVS)", "protein_hgvs", 22),
    ("Nucleotide change", "nucleotide_change", 24),
    ("Isolate codon / base (read from the assembly)", "observed", 28),
    ("Reference codon / base (from a reference sequence)", "reference", 18),
    ("Reference codon (INFERRED by parsimony, no reference CDS)", "reference_inferred", 18),
    ("Base changed", "base_change", 24),
    ("Mutation position on contig", "location", 30),
    ("Gene position on contig", "gene_location", 30),
    ("Intact reference (disruptions)", "intact", 24),
    ("Resistance it is associated with", "resistance", 26),
    ("Kleborate-style call", "kleborate", 20),
    ("What it means", "description", 70),
    ("Basis of the base change", "nucleotide_basis", 50),
    ("Not resolved", "unresolved", 40),
)
#: Raw columns already shown among the leading ones.
_MUTATION_RAW_SKIP = ("gene",)
NO_REFERENCE_CDS = "n/a (no reference CDS)"

DISRUPTION_COLOUR = "F4B183"
CONTIG_END_COLOUR = "D9D9D9"
DIVERGENT_COLOUR = "C9B3E6"
INFERRED_FILL = "FFF2CC"


def mutation_detail(hit: Hit):
    return getattr(hit, "mutation", None)


def mutation_values(hit: Hit) -> list:
    """The leading Point_mutations values for one hit."""
    detail = mutation_detail(hit)
    out = []
    for _title, field_name, _width in MUTATION_COLUMNS:
        if field_name == "gene":
            out.append(hit.gene)
            continue
        if detail is None:
            out.append(label(hit) if field_name == "symbol" else
                       ("not described (no alignment detail)" if field_name == "unresolved"
                        else ""))
            continue
        value = getattr(detail, field_name, "")
        if field_name == "symbol":
            value = value or label(hit)
        if field_name == "reference" and not value and detail.call_type in (
                "substitution", "nonsense", "insertion", "deletion", "disruption_stop",
                "disruption_frameshift"):
            value = NO_REFERENCE_CDS
        out.append(_clean(value))
    return out


def type_colour(hit: Hit) -> str:
    detail = mutation_detail(hit)
    kind = detail.call_type if detail is not None else ""
    if kind == "contig_end":
        return CONTIG_END_COLOUR
    if kind == "divergent":
        return DIVERGENT_COLOUR
    if kind.startswith("disruption"):
        return DISRUPTION_COLOUR
    return MUTATION_COLOUR


def change_text(hit: Hit) -> str:
    """The change in a few characters, for matrix cells: S83I, G134AfsTer11, n.2059A>G."""
    detail = mutation_detail(hit)
    if detail is None:
        return label(hit)
    if detail.call_type == "contig_end":
        return "cut by contig end - not assessed"
    if detail.call_type == "divergent":
        return f"divergent allele ({hit.identity_pct:.1f}% id)"
    if detail.protein_change:
        return detail.protein_change
    if detail.nucleotide_change:
        return detail.nucleotide_change
    return detail.symbol or label(hit)


def mutation_summary(hit: Hit) -> str:
    """One line: symbol, change, codon and place, resistance (All_hits, Summary sheets)."""
    detail = mutation_detail(hit)
    if detail is None:
        return label(hit) if category(hit) == MUTATION else ""
    parts = [detail.symbol or label(hit), detail.type_label]
    if detail.protein_hgvs:
        parts.append(detail.protein_hgvs)
    if detail.nucleotide_change:
        parts.append(detail.nucleotide_change)
    if detail.observed and detail.location:
        parts.append(f"{detail.observed} at {detail.location}")
    elif detail.location:
        parts.append(detail.location)
    if detail.resistance:
        parts.append(detail.resistance)
    return "; ".join(p for p in parts if p)


def mutation_lines(result: SampleResult) -> list[str]:
    """'gyrA_S83I (quinolone resistance)' for every primary mutation call, in order."""
    out = []
    for hit in sort_hits(h for h in result.hits if h.primary and category(h) == MUTATION):
        detail = mutation_detail(hit)
        what = detail.resistance if detail is not None else (hit.drug_class or "").lower()
        if detail is not None and detail.call_type == "contig_end":
            what = ("gene cut by a contig end: NOT evidence of disruption, loss of "
                    "function not assessed")
        out.append(f"{label(hit)} ({what})" if what else label(hit))
    return out


def sort_hits(hits: Iterable[Hit]) -> list[Hit]:
    return sorted(hits, key=lambda h: (CATEGORY_ORDER.index(category(h)), h.sequence,
                                       min(h.start, h.end), h.gene, h.database))


def _write_header(ws: Worksheet, row: int, titles: Sequence[str], rotate: bool = False) -> None:
    for col, title in enumerate(titles, start=1):
        cell = ws.cell(row=row, column=col, value=title)
        cell.fill = HEADER_FILL
        cell.font = HEADER_FONT
        cell.border = CELL_BORDER
        cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=not rotate,
                                   text_rotation=90 if rotate else 0)


def _autosize(ws: Worksheet, minimum: int = 6, maximum: int = 60,
              skip_rows: int = 0) -> None:
    widths: dict[int, int] = {}
    for row in ws.iter_rows(min_row=skip_rows + 1):
        for cell in row:
            if cell.value is None:
                continue
            text = str(cell.value)
            length = max((len(part) for part in text.split("\n")), default=0)
            widths[cell.column] = max(widths.get(cell.column, 0), length)
    for column, width in widths.items():
        ws.column_dimensions[get_column_letter(column)].width = max(minimum, min(maximum, width + 2))


def write_hit_table(ws: Worksheet, hits: Sequence[Hit], *, leading: Sequence[tuple[str, object]] = (),
                    with_category: bool = False, mutations: bool = False,
                    with_mutation_summary: bool = False,
                    labels: dict[int, str] | None = None) -> int:
    """Write *hits* as a filterable table. Returns the number of data rows.

    ``labels`` gives each hit's Confident call cell by id(); without it they are
    judged here, which needs every hit of the sample (a locus is judged from all
    the calls made on it).

    ``mutations`` puts the Point_mutations columns (what changed, where, what it
    means) first; ``with_mutation_summary`` adds a one-line description of each
    mutation call after the category (All_hits).
    """
    plain = [item[0] if isinstance(item, tuple) else item for item in hits]
    # A sheet with no AMR hit (Virulence, Plasmids, Point_mutations) would show
    # the verdict column empty on every row: leave it out there.
    judged = labels is not None or any(category(h) == AMR for h in plain)

    def kept(attr: str) -> bool:
        return not (mutations and attr in _MUTATION_RAW_SKIP) and (attr != "_confident" or judged)

    raw = [(t, a) for t, a in HIT_COLUMNS if kept(a)]
    lead_titles = [title for title, _ in leading]
    mutation_titles = [t for t, _f, _w in MUTATION_COLUMNS] if mutations else []
    titles = (lead_titles + (["Category"] if with_category else [])
              + (["Mutation: what changed"] if with_mutation_summary else [])
              + mutation_titles + [t for t, _ in raw])
    _write_header(ws, 1, titles)
    identity_col = titles.index("Identity (%)") + 1
    if labels is None:
        labels = confident_labels(plain)
    row = 1
    for item in hits:
        hit, lead_values = (item if isinstance(item, tuple) else (item, ()))
        row += 1
        values = (list(lead_values) + ([category(hit)] if with_category else [])
                  + ([_clean(mutation_summary(hit))] if with_mutation_summary else [])
                  + (mutation_values(hit) if mutations else [])
                  + [v for (t, a), v in zip(HIT_COLUMNS,
                                            hit_values(hit, labels.get(id(hit), "")))
                     if kept(a)])
        for col, value in enumerate(values, start=1):
            cell = ws.cell(row=row, column=col, value=value)
            cell.border = CELL_BORDER
            if not hit.primary:
                cell.font = REDUNDANT_FONT
        if mutations:
            # Everything wraps and sits at the top: a row is as tall as its
            # longest explanation, and every cell starts on the same line.
            for col in range(1, len(values) + 1):
                ws.cell(row=row, column=col).alignment = Alignment(vertical="top")
            first = len(lead_titles) + (1 if with_category else 0) + 1
            for offset, (_title, field_name, _width) in enumerate(MUTATION_COLUMNS):
                cell = ws.cell(row=row, column=first + offset)
                cell.alignment = Alignment(wrap_text=True, vertical="top")
                if field_name in ("symbol", "type_label"):
                    cell.fill = _fill(type_colour(hit))
                    cell.font = Font(bold=field_name == "symbol")
                elif field_name == "reference_inferred" and cell.value:
                    cell.fill = _fill(INFERRED_FILL)
        id_cell = ws.cell(row=row, column=identity_col)
        colour = MUTATION_COLOUR if category(hit) == MUTATION else identity_colour(hit.identity_pct)
        if colour:
            id_cell.fill = _fill(colour)
        font = weak_font(hit)
        if font is not None:
            ws.cell(row=row, column=identity_col + 1).font = font
    ws.freeze_panes = "B2" if mutations else "A2"
    ws.auto_filter.ref = f"A1:{get_column_letter(len(titles))}{max(row, 1)}"
    _autosize(ws, maximum=50)
    if mutations:
        first = len(lead_titles) + (1 if with_category else 0) + 1
        for offset, (_title, _field, width) in enumerate(MUTATION_COLUMNS):
            ws.column_dimensions[get_column_letter(first + offset)].width = width
        for offset in range(len(MUTATION_COLUMNS)):
            ws.cell(row=1, column=first + offset).alignment = Alignment(
                horizontal="center", vertical="center", wrap_text=True)
        ws.row_dimensions[1].height = 64
        inferred = titles.index("Reference codon (INFERRED by parsimony, no reference CDS)") + 1
        ws.cell(row=1, column=inferred).comment = _note(
            "AMRFinderPlus ships reference proteins, not coding sequences, for the "
            "point-mutation genes, so the reference codon cannot be read from a reference. "
            "This is the codon for the reference amino acid that differs least from the "
            "codon read in the isolate: an inference, not an observation.")
    if with_mutation_summary:
        col = titles.index("Mutation: what changed") + 1
        ws.column_dimensions[get_column_letter(col)].width = 60
    return row - 1


# ---------------------------------------------------------------- summaries
SCORE_LABELS = OrderedDict([
    ("resistance_score", "Gram-negative resistance score (0-3)"),
    ("has_esbl", "ESBL"),
    ("has_carbapenemase", "Carbapenemase"),
    ("has_colistin_resistance", "Colistin marker (gene or mutation)"),
    ("virulence_score", "Virulence score"),
    ("virulence_score_basis", "Virulence score basis"),
])

def _score_text(value) -> str:
    """A score for the headline. None is "not scored for this species"; 0 is a
    real score a rule arrived at, so the two must not render alike."""
    return "-" if value is None else str(value)


QC_LABELS = OrderedDict([
    ("contigs", "Contigs"), ("total_length", "Total length (bp)"), ("n50", "N50 (bp)"),
    ("n90", "N90 (bp)"), ("largest_contig", "Largest contig (bp)"),
    ("gc_percent", "GC (%)"), ("ambiguous_bases", "Ambiguous bases"),
])

COUNT_LABELS = OrderedDict([
    (AMR, "AMR genes"), (STRESS, "Stress genes (biocide/metal/heat)"),
    (MUTATION, "Point mutations / disruptions"), (VIRULENCE, "Virulence genes"),
    (PLASMID, "Plasmid replicons"), (TYPING, "Serotype loci"),
])


def count_title(cat: str) -> str:
    """A count's label. The count is of distinct names, while the sheets have one row
    per locus, so two copies of one gene are two rows and one in the count."""
    return f"{COUNT_LABELS[cat]} (distinct, n)"


#: Written instead of 0 or "none" where nothing was searched.
NOT_SCREENED = "not screened"


def not_screened(result: SampleResult, cat: str, missing: dict | None) -> bool:
    """Whether a database this category rests on was not installed for the run."""
    missing = missing or {}
    if cat in (AMR, STRESS):  # either AMRFinderPlus search finds these
        return "ncbi" in missing and "protein" in missing
    if cat == VIRULENCE:
        coli = result.species and result.species.genus in ("Escherichia", "Shigella")
        return "vfdb" in missing or bool(coli and "ecoli_vf" in missing)
    if cat == MUTATION:
        # Point mutations are catalogued per organism, so a species AMRFinderPlus
        # has no organism for is not screened for them however complete the
        # database is. result.species.organism is the organism actually used,
        # including one the run was given with -O.
        return "protein" in missing or not (result.species and result.species.organism)
    return {PLASMID: "plasmidfinder", TYPING: "ecoh"}.get(cat) in missing


def count_value(result: SampleResult, cat: str, count: int, missing: dict | None):
    """A count, or "not screened" for a 0 that no search stands behind."""
    return NOT_SCREENED if not count and not_screened(result, cat, missing) else count


def _yes_no(value):
    if isinstance(value, bool):
        return "yes" if value else "no"
    return value


#: The Summary's name for AMR genes found but below the confident-call bar.
TO_CHECK_TITLE = "AMR genes to check (below the confident-call bar)"
#: ... and for confident calls only catalogues other than AMRFinderPlus make.
OTHER_TITLE = "AMR genes in other catalogues only (not counted)"


#: The categories a gene bar can be applied to. AMR and stress genes are judged
#: against AMRFinderPlus's rules; virulence and plasmid calls have no protein
#: search behind them, so they are judged on the search cut-offs alone.
JUDGED_CATEGORIES = (AMR, STRESS, VIRULENCE, PLASMID)


def amr_verdicts(hits: Sequence[Hit], bar: confidence.Bar = confidence.AUTOMATIC,
                 cats: Sequence[str] = (AMR,)
                 ) -> list[tuple["Locus", confidence.Verdict]]:
    """Every primary gene locus of *cats* among *hits* (one sample), judged once."""
    out = []
    for lc in group_loci(list(hits)):
        # A redundant call that found no home becomes its own locus with the
        # flag unset. It is still a gene the reader must see, so it is judged
        # like any other instead of falling off both sheets.
        if lc.category in cats and (lc.primary.primary
                                    or not any(c.primary for c in lc.calls)):
            # The call shown is judged first: a stop codon the protein search
            # found must not be outvoted by a nucleotide match made primary.
            shown = lc.shown
            out.append((lc, confidence.judge(
                [shown] + [c for c in lc.calls if c is not shown], bar, lc.category)))
    return out


def verdict_text(locus: "Locus", verdict: confidence.Verdict,
                 bar: confidence.Bar = confidence.AUTOMATIC) -> str:
    """The Confident call cell of one locus."""
    # Only an AMR or stress gene can be one AMRFinderPlus declines to report;
    # VFDB and PlasmidFinder have no protein search behind them, so asking the
    # question of a virulence gene would label every one of them "not counted".
    if locus.category in (AMR, STRESS) and not confidence.is_reported(locus.calls, bar):
        return confidence.NOT_COUNTED + (f"; {verdict.reason}" if verdict.reason else "")
    if verdict.confident:
        return "confident" + (f" ({verdict.evidence})" if verdict.evidence else "")
    return f"check: {verdict.reason}"


def amr_rows(result: SampleResult) -> tuple[list[Hit], list[Hit], dict[int, str]]:
    """(counted genes, everything not counted, id -> Confident call cell).

    One row per locus, under the name and with the figures of the call it is
    reported by. The redundant calls on each locus are on All_hits and Pivot.
    """
    counted, check, other, labels = [], [], [], {}
    bar = confidence.bar_of(result)
    for locus, verdict in amr_verdicts(result.hits, bar):
        row = replace(locus.shown, primary=True)
        labels[id(row)] = verdict_text(locus, verdict, bar)
        if not confidence.is_reported(locus.calls, bar):
            other.append(row)
        else:
            (counted if verdict.confident else check).append(row)
    return sort_hits(counted), sort_hits(check) + sort_hits(other), labels


def category_rows(result: SampleResult, cat: str
                  ) -> tuple[list[Hit], list[Hit], dict[int, str]]:
    """(genes that clear the bar, genes that do not, id -> Confident call cell).

    One row per locus, as :func:`amr_rows` does for AMR genes. Keep the two
    lists alive for as long as the labels: they are keyed by id().
    """
    counted, check, labels = [], [], {}
    bar = confidence.bar_of(result)
    for locus, verdict in amr_verdicts(result.hits, bar, cats=(cat,)):
        row = replace(locus.shown, primary=True)
        labels[id(row)] = verdict_text(locus, verdict, bar)
        # verdict_text asks AMRFinderPlus's opinion of an AMR or stress gene,
        # so a stress gene only CARD or MEGARes reports is labelled "not
        # counted" - and must not then be counted. Virulence and plasmid
        # catalogues are never asked, so the question does not arise for them.
        reported = (cat not in (AMR, STRESS)
                    or confidence.is_reported(locus.calls, bar))
        (counted if verdict.confident and reported else check).append(row)
    return sort_hits(counted), sort_hits(check), labels


def score_counted_genes(result: SampleResult, known_esbl: frozenset[str] = frozenset()) -> None:
    """Rest the resistance score on the genes the Summary counts.

    Upstream scores every primary hit, so a fragment of blaKPC listed "to check"
    still read "Carbapenemase: yes". Mutations keep upstream's own rule.
    """
    counted, _, _ = amr_rows(result)
    rest = [h for h in result.hits if h.primary and category(h) != AMR]
    score, flags = resistance_score(counted + rest, known_esbl)
    result.scores["resistance_score"] = score
    for name in ("esbl", "carbapenemase"):
        result.scores[f"has_{name}"] = flags[name]
    result.scores["has_colistin_resistance"] = flags["colistin"]


def confident_labels(hits: Sequence[Hit],
                     bar: confidence.Bar = confidence.AUTOMATIC) -> dict[int, str]:
    """id(hit) -> its Confident call cell. Samples are judged separately."""
    by_sample: dict[str, list[Hit]] = {}
    for hit in hits:
        by_sample.setdefault(hit.sample, []).append(hit)
    out: dict[int, str] = {}
    for sample_hits in by_sample.values():
        judged: set[int] = set()
        spoken: set[int] = set()
        for locus, verdict in amr_verdicts(sample_hits, bar):
            out[id(locus.primary)] = verdict_text(locus, verdict, bar)
            spoken.add(id(locus.primary))
            judged.update(id(call) for call in locus.calls)
        for hit in sample_hits:
            # A locus with no primary call speaks for itself, so its own hit
            # keeps the verdict written above; blanking it here left the gene
            # showing "-" on All_hits with its verdict nowhere, which is what
            # judging those loci was meant to prevent.
            if (not hit.primary and category(hit) == AMR
                    and id(hit) in judged and id(hit) not in spoken):
                out[id(hit)] = "-"   # judged with the primary call on its locus
    return out


def _counted_verdicts(result: SampleResult):
    """(locus, verdict) for the AMR loci that may be counted (see calls.is_reported)."""
    bar = confidence.bar_of(result)
    return [(lc, v) for lc, v in amr_verdicts(result.hits, bar)
            if confidence.is_reported(lc.calls, bar)]


def _confident_amr(result: SampleResult) -> set[int]:
    return {id(lc.shown) for lc, v in _counted_verdicts(result) if v.confident}


def other_catalogue_genes(result: SampleResult) -> list[str]:
    """'ACRA (megares)' for each confident AMR call AMRFinderPlus does not report."""
    bar = confidence.bar_of(result)
    found = {id(lc.primary) for lc, v in amr_verdicts(result.hits, bar)
             if v.confident and not confidence.is_reported(lc.calls, bar)}
    seen: "OrderedDict[str, None]" = OrderedDict()
    for hit in sort_hits(h for h in result.hits if id(h) in found):
        seen.setdefault(f"{named(hit)} ({hit.database})", None)
    return list(seen)


def primary_genes(result: SampleResult, cat: str) -> list[str]:
    """Distinct gene names of the primary calls in one category, in order.

    AMR genes are the confident calls only (see :mod:`hydra_win.calls`); the
    others are in :func:`amr_to_check`.
    """
    seen: "OrderedDict[str, None]" = OrderedDict()
    if cat == AMR:
        keep = _confident_amr(result)
        hits = sort_hits(h for h in result.hits if id(h) in keep)
    elif cat in (STRESS, VIRULENCE, PLASMID):
        # The same bar the sheet applies, so the figure and the rows agree.
        hits = category_rows(result, cat)[0]
    else:
        hits = sort_hits(h for h in result.hits if h.primary and category(h) == cat)
    for hit in hits:
        seen.setdefault(named(hit), None)
    return list(seen)


def named(hit: Hit) -> str:
    """label(), plus the closest allele of a call named by its family."""
    closest = getattr(hit, "closest", "")
    return f"{label(hit)} (closest {closest})" if closest else label(hit)


def amr_to_check(result: SampleResult) -> list[str]:
    """'blaTEM-1 (partial: 72.4% of the reference gene)' for each AMR gene below the bar."""
    reasons = {id(lc.shown): v.reason for lc, v in _counted_verdicts(result)
               if not v.confident}
    seen: "OrderedDict[str, None]" = OrderedDict()
    for hit in sort_hits(h for h in result.hits if id(h) in reasons):
        seen.setdefault(f"{label(hit)} ({reasons[id(hit)]})", None)
    return list(seen)


def category_counts(result: SampleResult) -> dict[str, int]:
    return {cat: len(primary_genes(result, cat)) for cat in COUNT_LABELS}


def amr_classes(result: SampleResult) -> list[str]:
    """Drug classes with a confident gene or an established mutation behind them.

    A mutation counts on its own (gyrA S83I is quinolone resistance with no
    qnr gene present); one in a gene cut by a contig end does not.
    """
    keep = _confident_amr(result)
    return sorted({h.drug_class for h in result.hits if h.drug_class and (
        id(h) in keep
        or (h.primary and category(h) == MUTATION and not is_contig_end(h)))})


def typing_label(scheme: str) -> str:
    return scheme.replace("__", " ").replace("_", " ")


def species_text(result: SampleResult) -> str:
    return result.species.name if result.species else "unknown"


def headline(result: SampleResult, missing: dict | None = None) -> dict:
    """The few numbers the window shows in a genome's row once it is done."""
    counts = category_counts(result)
    m = result.mlst
    st = m.sequence_type if m and m.sequence_type not in (None, "", "-") else "-"
    mlst = f"ST{st} ({m.scheme})" if st != "-" and m.scheme not in (None, "", "-") else (
        f"ST{st}" if st != "-" else "-")
    if st == "-" and missing and "pubmlst" in missing:
        mlst = "not typed (no PubMLST)"
    # The table says what the workbook says: a 0 no search stands behind would
    # read in the window as "none found".
    shown = {cat: count_value(result, cat, counts[cat], missing)
             for cat in (AMR, MUTATION, VIRULENCE, PLASMID)}
    return {"species": species_text(result), "mlst": mlst,
            "typing": typing_headline(result) or organism_typing_absence(result),
            "amr": shown[AMR],
            "mutations": shown[MUTATION], "virulence": shown[VIRULENCE],
            "plasmids": shown[PLASMID]}


def organism_typing_absence(result: SampleResult) -> str:
    """Why there is no organism-specific call, in the width of a table cell.

    Four different things, and a reader must not have to guess which: no
    module covers this species, or one does and its data is not installed, or
    it failed, or it ran and determined nothing.
    """
    chosen = organisms.select(result.species, result.mlst)
    if not chosen:
        return "no module for this species"
    for warning in result.warnings:
        if "typing skipped" in warning:
            return "data not installed"
        if "typing failed" in warning:
            return "typing failed (see Warnings)"
    return "not determined"


@dataclass
class RunInfo:
    """Run-level facts stamped into every workbook."""

    app_version: str = ""
    upstream: str = ""
    date: str = ""
    databases: str = ""
    missing_databases: str = ""
    thresholds: str = ""
    notes: str = ""
    #: The user-adjustable settings actually used (label -> value), so every
    #: result can be traced to its thresholds.
    settings: dict = field(default_factory=dict)
    #: database -> what could not be done without it. Stated in every Summary
    #: sheet so a missing database is never read as a negative result.
    missing_analyses: dict = field(default_factory=dict)


NOT_TYPED = "not typed: PubMLST schemes not installed (not a negative result)"
MISSING_FILL = "F8CBAD"
#: A hit found but below the confident-call bar: amber, "look at this", not a negative.
CHECK_FILL = "FFE699"


def mlst_text(result: SampleResult, missing: dict | None = None) -> str:
    """The ST, or why there is none when PubMLST is not installed."""
    st = result.mlst.sequence_type
    if missing and "pubmlst" in missing and st in (None, "", "-"):
        return NOT_TYPED
    return st


def _kv(ws: Worksheet, row: int, key: str, value, *, colour: str | None = None) -> int:
    key_cell = ws.cell(row=row, column=1, value=key)
    key_cell.font = Font(bold=True)
    key_cell.border = CELL_BORDER
    key_cell.alignment = Alignment(vertical="top")
    value_cell = ws.cell(row=row, column=2, value=_clean(_yes_no(value)))
    value_cell.border = CELL_BORDER
    value_cell.alignment = Alignment(wrap_text=True, vertical="top")
    if colour:
        value_cell.fill = _fill(colour)
    return row + 1


def _section(ws: Worksheet, row: int, title: str) -> int:
    for col in (1, 2):
        cell = ws.cell(row=row, column=col, value=title if col == 1 else None)
        cell.fill = SECTION_FILL
        cell.font = SECTION_FONT
    return row + 1


def input_text(result: SampleResult) -> str:
    """The full path of the assembly: many are called contigs.fasta, and only the folder
    says which isolate one is."""
    return "; ".join(str(Path(p).absolute()) for p in result.inputs)


def counted_hits(result: SampleResult) -> list[Hit]:
    """Every call the Summary counts, of every category.

    The Reserve flags rest on these rather than on the raw hits, so a fragment of
    a gene below the confident-call bar cannot raise one.
    """
    out = list(amr_rows(result)[0])
    for cat in (STRESS, VIRULENCE, PLASMID):
        out += category_rows(result, cat)[0]
    out += [hit for hit in sort_hits(result.hits)
            if hit.primary and category(hit) == MUTATION]
    return out


#: The fill for each level of a Reserve flag. Both colours are the workbook's
#: own: the one it already uses for something missing, and the one for a call
#: that needs a second look.
FLAG_FILLS = {reserve.FLAG: MISSING_FILL, reserve.CHECK: CHECK_FILL}
#: What a cumulative Summary flag cell holds when nothing fired. A state that is
#: not a result reads as itself; a clear one reads as an empty cell.
FLAG_TEXTS = {reserve.CLEAR: "", reserve.NOT_ASSESSED: reserve.NOT_ASSESSED,
              reserve.GENES_ONLY: reserve.GENES_ONLY}


def flag_column_title(agent: reserve.Agent) -> str:
    """The cumulative Summary's title for one agent's column.

    Prefixed, for two reasons: the 0-3 score beside it already has a column called
    Carbapenemase, and fifteen rotated headings read as one block when they share
    a word.
    """
    return f"Alert: {agent.name}"


def score_value(result: SampleResult, key: str):
    """A Scores cell. A colistin "yes" resting on mutations alone says so."""
    value = _yes_no(result.scores.get(key, ""))
    if key == "has_colistin_resistance" and value == "yes":
        # Ask the scoring rule about one call at a time, so this cannot drift from it.
        behind = [hit for hit in counted_hits(result)
                  if resistance_score([hit])[1]["colistin"]]
        if behind and all(category(hit) == MUTATION for hit in behind):
            return "yes (mutation, to confirm)"
    return value


def write_genome_summary(ws: Worksheet, result: SampleResult, info: RunInfo) -> None:
    ws.cell(row=1, column=1, value=f"HYDRA-Win report: {result.sample}").font = TITLE_FONT
    row = 3
    if info.missing_analyses:
        row = _section(ws, row, "Analyses NOT performed (database not installed)")
        for name, impact in info.missing_analyses.items():
            row = _kv(ws, row, name, impact, colour=MISSING_FILL)
        row += 1
    # Before anything else: the antibiotics this genome's markers bear on.
    flags_for_genome = reserve.flags(result, counted_hits(result))
    fired = [f for f in flags_for_genome if f.level in (reserve.FLAG, reserve.CHECK)]
    not_assessed = [f for f in flags_for_genome
                    if f.level in (reserve.GENES_ONLY, reserve.NOT_ASSESSED)]
    if fired or not_assessed:
        row = _section(ws, row, "Last-line antibiotic markers (not a susceptibility result)")
        if not fired:
            row = _kv(ws, row, "Markers", "none found")
        for flag in fired:
            # Prefixed for the same reason the cumulative column is: the Scores
            # section below writes a row called Carbapenemase too, and a reader --
            # or a dict built from this sheet -- cannot tell the two apart.
            row = _kv(ws, row, f"Alert: {flag.agent}", flag.why,
                      colour=FLAG_FILLS.get(flag.level))
        if not_assessed:
            # Silence reads as all clear, so a drug the mutation data does not cover
            # for this species is named rather than left out.
            names = "; ".join(f.agent for f in not_assessed)
            row = _kv(ws, row, "Not fully assessed",
                      f"{names}. The point-mutation data does not cover this species; "
                      "this is not a susceptibility result.")
        row += 1
    row = _section(ws, row, "Identification")
    row = _kv(ws, row, "Assembly", result.sample)
    row = _kv(ws, row, "Input file", input_text(result))
    sp = result.species
    row = _kv(ws, row, "Species", sp.name)
    row = _kv(ws, row, "Species confidence", sp.confidence)
    row = _kv(ws, row, "Species evidence", sp.evidence or "-")
    row = _kv(ws, row, "Mutation catalogue (AMRFinderPlus organism)", sp.organism or "-")
    m = result.mlst
    row = _kv(ws, row, "MLST scheme", m.scheme)
    st = mlst_text(result, info.missing_analyses)
    row = _kv(ws, row, "MLST ST", st, colour=MISSING_FILL if st == NOT_TYPED else None)
    row = _kv(ws, row, "MLST profile", m.profile)
    row = _kv(ws, row, "MLST loci found",
              f"{m.loci_found}/{m.loci_total}" if m.loci_total else "-")
    if m.note:
        row = _kv(ws, row, "MLST note", m.note)

    row += 1
    row = _section(ws, row, "Scores")
    for key, title in SCORE_LABELS.items():
        if key in result.scores:
            row = _kv(ws, row, title, score_value(result, key))

    row += 1
    row = _section(ws, row, "Counts (distinct genes, primary calls)")
    row = _kv(ws, row, "Confident call", confidence.rule_text(confidence.bar_of(result)))
    counts = category_counts(result)
    to_check = amr_to_check(result)
    other = other_catalogue_genes(result)
    for cat, title in COUNT_LABELS.items():
        value = count_value(result, cat, counts[cat], info.missing_analyses)
        row = _kv(ws, row, count_title(cat), value,
                  colour=MISSING_FILL if value == NOT_SCREENED else CATEGORY_COLOURS[cat])
        if cat == AMR:
            row = _kv(ws, row, TO_CHECK_TITLE, len(to_check),
                      colour=CHECK_FILL if to_check else None)
            row = _kv(ws, row, OTHER_TITLE, len(other))
    row = _kv(ws, row, "AMR drug classes", len(amr_classes(result)))
    row = _kv(ws, row, "All hits (incl. redundant database calls)", len(result.hits))

    row += 1
    row = _section(ws, row, "Detected (primary calls)")
    for cat in (AMR, STRESS, MUTATION, VIRULENCE, PLASMID):
        genes = mutation_lines(result) if cat == MUTATION else primary_genes(result, cat)
        empty = NOT_SCREENED if not_screened(result, cat, info.missing_analyses) else "none"
        row = _kv(ws, row, f"{COUNT_LABELS[cat]} (names)",
                  ("; " if cat == MUTATION else ", ").join(genes) if genes else empty)
        if cat == AMR:
            row = _kv(ws, row, f"{TO_CHECK_TITLE} (names)", "; ".join(to_check) or "none",
                      colour=CHECK_FILL if to_check else None)
            row = _kv(ws, row, f"{OTHER_TITLE} (names)", ", ".join(other) or "none")
    row = _kv(ws, row, "AMR drug classes (names)", ", ".join(amr_classes(result)) or "none")
    row = _kv(ws, row, "AMR drug classes: basis",
              "confident AMR genes and established point mutations / disruptions")

    row += 1
    row = _section(ws, row, "Point mutations and gene disruptions: what changed")
    calls = sort_hits(h for h in result.hits if h.primary and category(h) == MUTATION)
    if not calls:
        row = _kv(ws, row, "Point mutations / disruptions",
                  NOT_SCREENED if not_screened(result, MUTATION, info.missing_analyses)
                  else "none detected")
    for hit in calls:
        detail = mutation_detail(hit)
        text = (detail.description or mutation_summary(hit)) if detail is not None \
            else mutation_summary(hit)
        row = _kv(ws, row, label(hit), text, colour=type_colour(hit))

    row += 1
    row = _section(ws, row, "Typing (the evidence for every call is on the Typing sheet)")
    row = _kv(ws, row, "Organism typing",
              typing_headline(result) or organism_typing_absence(result))
    for typing in sorted(result.typing,
                         key=lambda t: (t.organism == "", t.organism.lower())):
        call = typing.call
        if typing.lineage not in ("-", "", None):
            call = f"{call} (lineage {typing.lineage})"
        # The organism is not repeated on every row: the species is at the top
        # of this sheet, and the Typing sheet has a column for it.
        row = _kv(ws, row, typing.heading, call,
                  colour=MISSING_FILL if is_undetermined(typing.call) else None)
    if not result.typing:
        row = _kv(ws, row, "Lineage / serotype typing",
                  organism_typing_absence(result)
                  if organisms.select(result.species, result.mlst)
                  else "no scheme applies to this species")

    row += 1
    row = _section(ws, row, "Assembly QC")
    for key, title in QC_LABELS.items():
        if key in result.qc:
            row = _kv(ws, row, title, result.qc[key])
    row = _kv(ws, row, "Warnings", "; ".join(map(app_advice, result.warnings)) or "none")

    row += 1
    row = _section(ws, row, "Settings used")
    if info.settings:
        for title, value in info.settings.items():
            row = _kv(ws, row, title, value)
    else:
        row = _kv(ws, row, "Settings", "not recorded")

    row += 1
    row = _section(ws, row, "Run")
    for title, value in (("HYDRA-Win version", info.app_version),
                         ("Analysis engine", info.upstream), ("Date", info.date),
                         ("Databases (version)", info.databases),
                         ("Databases not available", info.missing_databases or "none"),
                         ("Thresholds", info.thresholds), ("Notes", info.notes)):
        row = _kv(ws, row, title, value)
    ws.column_dimensions["A"].width = 44
    ws.column_dimensions["B"].width = 100
    ws.freeze_panes = "A3"


TYPING_COLUMNS = ("Type", "Organism", "Scheme / database", "Call", "Lineage / detail",
                  "Loci found", "Evidence: what the call rests on",
                  "Caveats, limits and what could not be determined",
                  "Contig", "Start", "End", "Strand", "Identity (%)", "Coverage (%)")

#: Where the Typing sheet's header row sits. The two rows above it are the
#: title and the sentence explaining the evidence and caveats columns.
TYPING_HEADER_ROW = 4

#: A call that says the typing could not be made. Coloured, because a reader
#: skimming the sheet has to see the difference between "absent" and "not
#: looked for" without reading every caveat.
UNDETERMINED = ("not determined", "not typed", "not applicable", "-", "", None)

#: The organism heading used for the schemes that are not organism-specific:
#: Kleborate's lineage loci, the SCCmec cassette, the capsule loci.
ANY_ORGANISM = "any species (lineage and element schemes)"


def is_undetermined(call) -> bool:
    text = str(call or "").strip().lower()
    return text in UNDETERMINED or text.startswith("not determined")


#: Phrases a typing call uses when it names a type but could not establish it.
#: Taken from upstream rather than guessed at, so the two cannot drift apart:
#: this is the wording the capsule callers use for a gene cut by a contig end.
NOT_ASSESSED_CALLS = (capsule_wording.AT_CONTIG_END, capsule_wording.NOT_ASSESSED)


def is_not_assessed(call) -> bool:
    """A call that names a type but says it could not be confirmed.

    Not the same as undetermined - there is a type, and it is reported - but
    not the same as a clean call either, so a reader skimming the column has to
    be able to see the difference without reading the caveat.
    """
    text = str(call or "")
    return any(marker in text for marker in NOT_ASSESSED_CALLS)


def evidence_text(typing: TypingResult) -> str:
    """The ``alleles`` mapping, one ``key = value`` per line.

    One line per item rather than one run-on string: this is the part a
    microbiologist checks, and it holds residue lists, contig coordinates,
    identities and the database version. Excel wraps it, so it stays readable
    in a single cell.
    """
    return "\n".join(f"{key} = {value}" for key, value in typing.alleles.items())


def typing_headline(result: SampleResult) -> str:
    """One line naming what the organism-specific typing concluded."""
    return organisms.headline(result.typing)


def typing_rows(result: SampleResult) -> list[list]:
    rows: list[list] = []
    sp = result.species
    rows.append(["Species", "-", "Mash sketches / MLST scheme map", sp.name,
                 sp.confidence, "", sp.evidence or "no evidence recorded", "",
                 "", None, None, "", None, None])
    m = result.mlst
    rows.append(["MLST", "-", m.scheme, m.sequence_type,
                 m.source if m.scheme != "-" else "-",
                 f"{m.loci_found}/{m.loci_total}" if m.loci_total else "-",
                 f"profile = {m.profile}", m.note, "", None, None, "",
                 round(m.similarity, 2) if m.similarity else None, None])
    # Grouped by organism module, and inside a group kept in the order the
    # module reported them: that order is the module author's, and it reads
    # from the identifying call down to the accessory content.
    organism_first = sorted(result.typing,
                            key=lambda t: (t.organism == "", t.organism.lower()))
    for typing in organism_first:
        kind = "Organism typing" if typing.organism else "Lineage / element typing"
        rows.append([kind, typing.organism or ANY_ORGANISM, typing.heading, typing.call,
                     typing.lineage, typing.loci, evidence_text(typing), app_advice(typing.note),
                     "", None, None, "", None, None])
    for hit in sort_hits(h for h in result.hits if category(h) == TYPING):
        rows.append(["Serotype locus", "-", hit.database, hit.gene, hit.product, "",
                     "", hit.note, hit.sequence, hit.start, hit.end, hit.strand,
                     round(hit.identity_pct, 2), round(hit.coverage_pct, 2)])
    return rows


#: The most lines a row can show: Excel's tallest row, 409.5 points, holds about 27.
MAX_LINES = 25


def _lines(text, width: int) -> int:
    """How many lines *text* takes, wrapped in a column *width* characters wide."""
    return sum(len(textwrap.wrap(line, width)) or 1 for line in str(text or "").split("\n"))


def write_typing(ws: Worksheet, result: SampleResult) -> int:
    """The Typing sheet: every call, its evidence, and its caveats.

    One row per call. The evidence column is the module's own record of what it
    read the call from; the caveats column is what is provisional, what
    disagreed and what could not be determined. Both are shipped in full: a
    call a clinical microbiologist cannot check is a call they cannot use.
    """
    headline = typing_headline(result)
    ws.cell(row=1, column=1,
            value=f"Typing: {result.sample}"
                  f"{' - ' + headline if headline else ''}").font = TITLE_FONT
    ws.cell(row=2, column=1, value=(
        "One row per call. 'Evidence' is what the call was read from - alleles, "
        "residues, identity and coverage, contig coordinates, database version. "
        "'Caveats' is what is provisional, what disagreed, and what could not be "
        "determined. 'Not determined' is never a negative result: the caveat says "
        "why.")).alignment = Alignment(wrap_text=False, vertical="top")
    header_row = TYPING_HEADER_ROW
    _write_header(ws, header_row, TYPING_COLUMNS)
    rows = typing_rows(result)
    for r, values in enumerate(rows, start=header_row + 1):
        undetermined = is_undetermined(values[3])
        not_assessed = is_not_assessed(values[3])
        for c, value in enumerate(values, start=1):
            cell = ws.cell(row=r, column=c, value=_clean(value))
            cell.border = CELL_BORDER
            cell.alignment = Alignment(wrap_text=c in (7, 8), vertical="top")
            if undetermined and c == 4:
                cell.fill = _fill(MISSING_FILL)
            elif not_assessed and c == 4:
                # A type that is named but was not established: the call stays,
                # greyed and struck through so it cannot be read as confirmed.
                cell.font = NOT_CONFIRMED_FONT
    ws.freeze_panes = f"A{header_row + 1}"
    ws.auto_filter.ref = (f"A{header_row}:{get_column_letter(len(TYPING_COLUMNS))}"
                          f"{header_row + len(rows)}")
    _autosize(ws, maximum=60, skip_rows=header_row - 1)
    # Wider only for evidence that would need a taller row than Excel has, such as
    # the islands of a Salmonella: its end would be hidden.
    ws.column_dimensions["G"].width = next(
        (width for width in (60, 90, 120)
         if all(_lines(values[6], width) <= MAX_LINES for values in rows)), 150)
    ws.column_dimensions["H"].width = 70
    return len(rows)


# --------------------------------------------------------------------- pivot
@dataclass
class Locus:
    """One genomic locus and every database call made on it."""

    primary: Hit
    calls: list[Hit]

    @property
    def category(self) -> str:
        return category(self.primary)

    @property
    def shown(self) -> Hit:
        """The call this locus is named and judged by (see calls.amrfinderplus_call)."""
        if self.category != AMR:
            return self.primary
        return confidence.amrfinderplus_call(self.calls) or self.primary


def _shared_bases(a: Hit, b: Hit) -> int:
    """How many bases of *a* and *b* overlap, 0 when they do not."""
    lo_a, hi_a = sorted((a.start, a.end))
    lo_b, hi_b = sorted((b.start, b.end))
    return max(0, min(hi_a, hi_b) - max(lo_a, lo_b) + 1)


def _overlap(a: Hit, b: Hit) -> bool:
    lo_a, hi_a = sorted((a.start, a.end))
    lo_b, hi_b = sorted((b.start, b.end))
    return _shared_bases(a, b) >= 0.6 * min(hi_a - lo_a + 1, hi_b - lo_b + 1)


def group_loci(hits: Sequence[Hit]) -> list[Locus]:
    """Attach each redundant call to the primary call on the same locus.

    Mirrors upstream's own rule (same contig and element type, >= 60% overlap),
    which is how it chose one primary call per locus in the first place.
    """
    loci = [Locus(primary=h, calls=[h]) for h in hits if h.primary]
    for hit in hits:
        if hit.primary:
            continue
        # The best overlap, not the first: which loci a redundant call could
        # join must not depend on the order the hits arrive in, or two sheets
        # built from two orderings of one sample would disagree.
        candidates = [locus for locus in loci
                      if locus.category != MUTATION
                      and locus.primary.sequence == hit.sequence
                      and locus.primary.element_type == hit.element_type
                      and _overlap(locus.primary, hit)]
        home = max(candidates, key=lambda locus: (
            _shared_bases(locus.primary, hit), locus.primary.gene), default=None)
        if home is None:
            loci.append(Locus(primary=hit, calls=[hit]))
        else:
            home.calls.append(hit)
    loci.sort(key=lambda lc: (CATEGORY_ORDER.index(lc.category),
                              (lc.primary.drug_class or "~").upper(), lc.primary.gene.upper()))
    return loci


def _database_columns(hits: Sequence[Hit], preferred: Sequence[str]) -> list[str]:
    present = []
    for name in list(preferred) + sorted({h.database for h in hits}):
        if name not in present and any(h.database == name for h in hits):
            present.append(name)
    return present


def write_pivot(ws: Worksheet, result: SampleResult, databases: Sequence[str]) -> int:
    hits = [h for h in result.hits if category(h) != TYPING]
    loci = group_loci(hits)
    db_columns = _database_columns(hits, databases)

    ws.cell(row=1, column=1, value=f"{result.sample}: every locus x every database").font = TITLE_FONT
    m = result.mlst
    st = f"{m.scheme} ST{m.sequence_type}" if m.scheme != "-" else "no MLST call"
    scores = result.scores
    ws.cell(row=2, column=1, value=(
        f"Species: {result.species.name}   |   MLST: {st}   |   "
        f"Resistance score: {scores.get('resistance_score', '-')}   |   "
        f"Virulence score: {_score_text(scores.get('virulence_score'))}"))
    legend_row = 3
    ws.cell(row=legend_row, column=1, value="Cell = % identity of that database's call at the "
                                            "locus (for a mutation: the change itself). "
                                            "Legend:").font = Font(italic=True)
    col = 4
    for _floor, colour, band in IDENTITY_BANDS:
        cell = ws.cell(row=legend_row, column=col, value=band)
        cell.fill = _fill(colour)
        cell.alignment = Alignment(horizontal="center", shrink_to_fit=True)
        col += 1
    cell = ws.cell(row=legend_row, column=col, value="mutation")
    cell.fill = _fill(MUTATION_COLOUR)
    cell.alignment = Alignment(horizontal="center", shrink_to_fit=True)
    ws.cell(row=legend_row, column=col + 1, value="italic = partial coverage").font = PARTIAL_FONT

    header_row = 5
    lead = ["Category", "Drug class", "Gene", "Confident call"]
    first_db = len(lead) + 1
    bar = confidence.bar_of(result)
    verdicts = {id(lc.primary): verdict_text(lc, v, bar) for lc, v in amr_verdicts(hits, bar)}
    titles = (lead + db_columns +
              ["Best identity (%)", "Coverage (%)", "Databases", "Location"])
    _write_header(ws, header_row, titles)
    for c in range(first_db, first_db + len(db_columns)):
        ws.cell(row=header_row, column=c).alignment = Alignment(
            horizontal="center", vertical="bottom", text_rotation=90)
    ws.row_dimensions[header_row].height = 80
    for c in (len(titles) - 3, len(titles) - 2):
        ws.cell(row=header_row, column=c).comment = _note(
            "Identity and coverage of one call: the most identical of those that cover enough "
            "of the gene to be counted, or of all calls if none does.")

    row = header_row
    wide: set[int] = set()  # columns holding a text that must not be shrunk
    for locus in loci:
        row += 1
        p = locus.shown
        cat = locus.category
        cat_fill = _fill(CATEGORY_COLOURS[cat])
        for c, value in enumerate((cat, p.drug_class or "-", label(p),
                                   verdicts.get(id(locus.primary), "")), start=1):
            cell = ws.cell(row=row, column=c, value=_clean(value))
            cell.fill = cat_fill
            cell.border = CELL_BORDER
        cell.alignment = Alignment(wrap_text=True)  # the verdict, the last of them
        best_by_db: dict[str, Hit] = {}
        for call in locus.calls:
            current = best_by_db.get(call.database)
            if current is None or call.identity_pct > current.identity_pct:
                best_by_db[call.database] = call
        for offset, name in enumerate(db_columns):
            cell = ws.cell(row=row, column=first_db + offset)
            cell.border = CELL_BORDER
            call = best_by_db.get(name)
            if call is None:
                continue
            if cat == MUTATION:
                # A mutation row states the change, not the gene's identity.
                cell.value = _clean(change_text(call))
                # A caveat ("cut by contig end - not assessed") has to be readable.
                long = len(str(cell.value)) > 14
                cell.alignment = Alignment(horizontal="center", wrap_text=long,
                                           shrink_to_fit=not long)
                if long:
                    wide.add(first_db + offset)
                cell.fill = _fill(type_colour(call))
                cell.comment = _note(_clean(mutation_summary(call)))
            else:
                cell.value = round(call.identity_pct, 1)
                cell.number_format = "0.0"
                cell.alignment = Alignment(horizontal="center")
                cell.fill = _fill(identity_colour(call.identity_pct))
            font = weak_font(call)
            if font is not None:
                cell.font = font
            if cat != MUTATION and call.gene != p.gene:
                cell.comment = _note(f"{name}: {call.gene}")
        tail_col = first_db + len(db_columns)
        best = max(locus.calls, key=lambda h: (
            h.coverage_pct >= tool_bar(cat, bar, h.database).coverage, h.identity_pct))
        strand = p.strand or "+"
        where = f"{p.sequence}:{min(p.start, p.end)}-{max(p.start, p.end)} ({strand})"
        detail = mutation_detail(p) if cat == MUTATION else None
        if detail is not None and detail.location:
            where = f"{detail.location}; gene {where}"
        values = (round(best.identity_pct, 2), round(best.coverage_pct, 2), len(best_by_db), where)
        for offset, value in enumerate(values):
            cell = ws.cell(row=row, column=tail_col + offset, value=_clean(value))
            cell.border = CELL_BORDER
        best_cell = ws.cell(row=row, column=tail_col)
        best_cell.fill = _fill(MUTATION_COLOUR if cat == MUTATION
                               else identity_colour(best.identity_pct))
        tail_font = weak_font(best)
        if tail_font is not None:
            best_cell.font = tail_font

    ws.freeze_panes = ws.cell(row=header_row + 1, column=4)
    ws.column_dimensions["D"].width = 54
    ws.auto_filter.ref = f"A{header_row}:{get_column_letter(len(titles))}{max(row, header_row)}"
    ws.column_dimensions["A"].width = 16
    ws.column_dimensions["B"].width = 28
    ws.column_dimensions["C"].width = 26
    for c in range(first_db, first_db + len(db_columns)):
        ws.column_dimensions[get_column_letter(c)].width = 17 if c in wide else 7
    tail_col = first_db + len(db_columns)
    for offset, width in enumerate((10, 10, 10, 40)):
        ws.column_dimensions[get_column_letter(tail_col + offset)].width = width
    return len(loci)


# ------------------------------------------------------------ per-genome book
def write_genome_workbook(result: SampleResult, path: Path, info: RunInfo | None = None,
                          databases: Sequence[str] = ()) -> Path:
    info = info or RunInfo()
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    wb = _Book()
    ws = wb.create_sheet("Summary")
    write_genome_summary(ws, result, info)
    ordered = sort_hits(result.hits)
    counted, left_out, labels = amr_rows(result)
    # Virulence, plasmid and stress genes get the same treatment as AMR genes:
    # one row per locus under one name, with the verdict beside it. Each list
    # is kept alive here because its labels are keyed by id().
    graded = {cat: category_rows(result, cat)
              for cat in (STRESS, VIRULENCE, PLASMID)}
    for sheet, cats in SHEET_CATEGORIES.items():
        chosen = [h for h in ordered if category(h) in cats]
        if sheet == "AMR_genes":
            stress_ok, stress_check, stress_labels = graded[STRESS]
            write_hit_table(wb.create_sheet(sheet), counted + stress_ok,
                            with_category=True, labels={**labels, **stress_labels})
            write_hit_table(wb.create_sheet("AMR_to_check"), left_out + stress_check,
                            labels={**labels, **stress_labels})
        elif sheet == "Point_mutations":
            write_hit_table(wb.create_sheet(sheet), chosen, mutations=True)
        elif cats and cats[0] in graded:
            ok, check, grade = graded[cats[0]]
            write_hit_table(wb.create_sheet(sheet), ok + check, labels=grade)
        else:
            write_hit_table(wb.create_sheet(sheet), chosen)
    for sheet, cats in SHEET_CATEGORIES.items():
        # Headers alone would read as "searched, nothing found".
        if wb[sheet].max_row == 1 and not_screened(result, cats[0], info.missing_analyses):
            wb[sheet].cell(row=2, column=1,
                           value=f"{NOT_SCREENED}: database not installed (see Summary)")
    write_typing(wb.create_sheet("Typing"), result)
    # Labels are keyed by id(hit), so judging the engine's own ordering (the
    # one every other sheet is built from) does not change this sheet's rows.
    write_hit_table(wb.create_sheet("All_hits"), ordered, with_category=True,
                    with_mutation_summary=True,
                    labels=confident_labels(result.hits, confidence.bar_of(result)))
    write_pivot(wb.create_sheet("Pivot"), result, databases)
    _no_formulas(wb)
    wb.save(path)
    return path


# ------------------------------------------------------------ cumulative book
MATRICES = (
    ("AMR_matrix", (AMR, STRESS)),
    ("Mutations_matrix", (MUTATION,)),
    ("Virulence_matrix", (VIRULENCE,)),
    ("Plasmids_matrix", (PLASMID,)),
)


def mlst_locus_columns(results: Sequence[SampleResult]) -> list[tuple[str, str]]:
    """``(scheme, locus)`` for every MLST locus called in the run.

    One scheme in the run leaves the locus names bare; two or more namespace them
    by scheme, because ``mdh`` is a locus of the klebsiella scheme and of the
    E. coli Achtman scheme with unrelated allele numbering, and one shared column
    would put two different things under one heading.
    """
    schemes: "OrderedDict[str, list[str]]" = OrderedDict()
    for result in results:
        scheme = result.mlst.scheme
        if not scheme or scheme == "-" or not result.mlst.alleles:
            continue
        loci = schemes.setdefault(scheme, [])
        loci += [locus for locus in result.mlst.alleles if locus not in loci]
    return [(scheme, locus) for scheme in sorted(schemes)
            for locus in sorted(schemes[scheme])]


def mlst_locus_title(scheme: str, locus: str, schemes: int) -> str:
    return locus if schemes < 2 else f"{scheme}: {locus}"


#: Excel's own maximum column count. A run with more genes than will fit gets no
#: gene block at all rather than a truncated one, because a matrix silently cut
#: off at column 16,384 reads as "the rest of the genes were absent".
SUMMARY_COLUMN_LIMIT = 16384
#: Room kept for the Summary's own columns (identity, MLST loci, typing schemes,
#: scores, counts, flags, QC). Generous on purpose: a run can hold many schemes.
SUMMARY_LEAD_ALLOWANCE = 400
#: The categories that get gene columns, in the order they appear. The Summary
#: reports only what was found, so a column is a positive call in some genome.
SUMMARY_CATEGORIES = (AMR, STRESS, MUTATION, VIRULENCE, PLASMID)
#: The Summary's last columns, after the gene block. Named so the writer can find
#: where the gene block starts without counting the columns before it.
SUMMARY_TAIL = ("Contigs", "Total length (bp)", "N50 (bp)", "GC (%)",
                "Warnings", "Input file")
GENE_BLOCK_NOTE = ("Omitted: too many genes in this run for one Summary row. "
                   "Every gene is still on the matrix sheets.")


def summary_gene_columns(results: Sequence[SampleResult]) -> list[tuple[str, str, str]]:
    """Every gene that gets a Summary column, as ``(category, drug class, gene)``.

    The same gene can appear twice: ``acrB`` is an AMR call in one catalogue and a
    virulence call in another, and the two are different findings about the same
    locus, so each keeps its own column under its own category.

    Empty when the run holds more genes than one row can carry -- see
    :data:`SUMMARY_COLUMN_LIMIT`.
    """
    out, _dropped = summary_gene_columns_and_whether_dropped(results)
    return out


def summary_gene_columns_and_whether_dropped(
        results: Sequence[SampleResult]) -> tuple[list[tuple[str, str, str]], bool]:
    """As :func:`summary_gene_columns`, and whether the block was dropped for width.

    A caller that cannot tell "dropped" from "this run produced no gene column"
    writes "too many genes in this run" over a workbook that has none.
    """
    out: list[tuple[str, str, str]] = []
    for cat in SUMMARY_CATEGORIES:
        columns = (mutation_matrix_data(results)[0] if cat == MUTATION
                   else matrix_data(results, (cat,))[0])
        out += [(cat, cls, gene) for cls, gene in columns]
    if len(out) > SUMMARY_COLUMN_LIMIT - SUMMARY_LEAD_ALLOWANCE:
        return [], True
    return out, False


def summary_flag_first_column(titles: Sequence[str], genes: Sequence) -> int:
    """The 1-based column the Reserve flag block starts at: immediately left of
    the genes, so what a reader must act on sits before what they may browse."""
    return summary_gene_first_column(titles, genes) - len(reserve.AGENTS)


def summary_gene_first_column(titles: Sequence[str], genes: Sequence) -> int:
    """The 1-based column the Summary's gene block starts at."""
    return len(titles) - len(SUMMARY_TAIL) - len(genes) + 1


def summary_gene_cells(results: Sequence[SampleResult]
                       ) -> dict[str, dict[tuple[str, str], list[Hit]]]:
    """``cells[sample][category, gene]`` -- the calls behind each Summary gene cell.

    A mutation cell can rest on several changes of one gene (gyrA S83L and D87N),
    so every cell holds a list.
    """
    out: dict[str, dict[tuple[str, str], list[Hit]]] = {}
    for cat in SUMMARY_CATEGORIES:
        cells = (mutation_matrix_data(results)[1] if cat == MUTATION
                 else matrix_data(results, (cat,))[1])
        for sample, per in cells.items():
            into = out.setdefault(sample, {})
            for gene, found in per.items():
                into[cat, gene] = list(found) if isinstance(found, list) else [found]
    return out


def summary_gene_value(cat: str, hits: Sequence[Hit]):
    """What one Summary gene cell holds.

    A mutation cell states the change, as the Mutations_matrix does: the identity
    of a point call says nothing a reader can use, and "S83L" says everything.
    Every other cell holds the identity of the call, as the matrix sheets do.
    """
    if cat == MUTATION:
        return "; ".join(change_text(hit) for hit in sorted(hits, key=_residue_number))
    return round(hits[0].identity_pct, 1)


def summary_gene_fill(cat: str, hits: Sequence[Hit]) -> str:
    """The colour of one Summary gene cell, by the same rule as the matrix sheets."""
    if cat != MUTATION:
        return identity_colour(hits[0].identity_pct)
    colours = {type_colour(hit) for hit in hits}
    return next(colour for colour in (DISRUPTION_COLOUR, MUTATION_COLOUR,
                                      DIVERGENT_COLOUR, CONTIG_END_COLOUR)
                if colour in colours)


def _gene_titles(genes: Sequence[tuple[str, str, str]], taken: Sequence[str]) -> list[str]:
    """The header of each gene column, distinct from every other header.

    A gene named like an MLST locus or a typing column, or one gene in two
    categories, would otherwise give two columns one header, and a reader keying
    the sheet by header loses a value. Such a gene is labelled with its category
    in brackets; the header comment still says it in full.
    """
    raw = [gene for _cat, _cls, gene in genes]
    clash = {gene for gene in raw if raw.count(gene) > 1 or gene in taken}
    seen = set(taken)
    out: list[str] = []
    for cat, _cls, gene in genes:
        title = f"{gene} ({cat.lower()})" if gene in clash else gene
        while title in seen:
            title = f"{title} (2)"
        seen.add(title)
        out.append(title)
    return out


def cumulative_summary_rows(results: Sequence[SampleResult],
                            missing: dict | None = None) -> tuple[list[str], list[list]]:
    typing_schemes: list[tuple[str, str]] = []
    for result in results:
        for typing in result.typing:
            if (typing.organism, typing.scheme) not in typing_schemes:
                typing_schemes.append((typing.organism, typing.scheme))
    loci = mlst_locus_columns(results)
    schemes_in_run = len({scheme for scheme, _ in loci})
    genes = summary_gene_columns(results)
    cells = summary_gene_cells(results)
    fixed = (["Assembly", "Species", "Species confidence", "MLST scheme", "ST"]
             + [mlst_locus_title(scheme, locus, schemes_in_run) for scheme, locus in loci]
             + ["Organism typing (headline)"]
             + [_scheme_column(results, *key) for key in typing_schemes]
             + list(SCORE_LABELS.values())
             + [count_title(c) for c in COUNT_LABELS] + ["AMR drug classes (n)"]
             + [TO_CHECK_TITLE, OTHER_TITLE]
             + [flag_column_title(agent) for agent in reserve.AGENTS])
    titles = fixed + _gene_titles(genes, fixed + list(SUMMARY_TAIL)) + list(SUMMARY_TAIL)
    rows = []
    for result in results:
        typing = {(t.organism, t.scheme): t for t in result.typing}
        not_run = _modules_not_run(result)
        counts = category_counts(result)
        row = [result.sample, result.species.name, result.species.confidence,
               result.mlst.scheme, mlst_text(result, missing)]
        row += [result.mlst.alleles.get(locus, "") if result.mlst.scheme == scheme else ""
                for scheme, locus in loci]
        row += [typing_headline(result) or organism_typing_absence(result)]
        for key in typing_schemes:
            t = typing.get(key)
            row.append(("not determined" if key[0] in not_run else "") if t is None else (
                t.call if t.lineage in ("-", "", None) else f"{t.call} ({t.lineage})"))
        row += [score_value(result, key) for key in SCORE_LABELS]
        row += [count_value(result, c, counts[c], missing) for c in COUNT_LABELS]
        row += [len(amr_classes(result))]
        # The two columns that are not plain gene lists stay: they carry a reason
        # for each gene, which a matrix cell cannot.
        row += ["; ".join(amr_to_check(result)),
                ", ".join(other_catalogue_genes(result))]
        row += [flag.determinant if flag.level in FLAG_FILLS else FLAG_TEXTS[flag.level]
                for flag in reserve.flags(result, counted_hits(result))]
        found = cells.get(result.sample, {})
        for cat, _cls, gene in genes:
            hits = found.get((cat, gene))
            row.append(summary_gene_value(cat, hits) if hits else "")
        row += [result.qc.get("contigs"), result.qc.get("total_length"), result.qc.get("n50"),
                result.qc.get("gc_percent"), "; ".join(map(app_advice, result.warnings)),
                input_text(result)]
        rows.append([_clean(v) for v in row])
    return titles, rows


def _modules_not_run(result: SampleResult) -> set[str]:
    """The organisms whose module applies but was skipped or failed: a blank cell under
    their schemes would read as a negative."""
    return ({entry.title for entry in organisms.select(result.species, result.mlst)}
            - {typing.organism for typing in result.typing})


def _scheme_column(results: Sequence[SampleResult], organism: str, scheme: str) -> str:
    """A column title for one scheme, naming the organism when there is one.

    ``cps`` means a group B streptococcal serotype in one module and a
    meningococcal serogroup in another, and a batch may hold both, so the
    organism has to be part of the column title or the two merge.
    """
    title = _scheme_title(results, organism, scheme)
    return f"{organism}: {title}" if organism else title


def typing_matrix_data(results: Sequence[SampleResult]):
    """(columns, cells): columns are (organism, scheme); cells[sample][organism, scheme]."""
    cells: dict[str, dict[tuple[str, str], TypingResult]] = {}
    columns: set[tuple[str, str]] = set()
    for result in results:
        per = cells.setdefault(result.sample, {})
        for typing in result.typing:
            per[typing.organism, typing.scheme] = typing
            columns.add((typing.organism, typing.scheme))
    ordered = sorted(columns, key=lambda key: (key[0] == "", key[0].lower(), key[1].lower()))
    return ordered, cells


def write_typing_matrix(ws: Worksheet, results: Sequence[SampleResult]) -> int:
    """Assemblies x typing schemes, the call in each cell.

    The one view that answers "is this an outbreak": twenty genomes beside each
    other, every scheme in a column, so a shared serotype, emm type or clonal
    complex is visible down the column. A call that could not be made is
    coloured rather than left blank, because a blank reads as a negative.
    """
    columns, cells = typing_matrix_data(results)
    lead = ["Assembly", "Species", "ST", "Organism typing (headline)"]
    first = len(lead) + 1
    for c, title in enumerate(lead, start=1):
        ws.cell(row=1, column=c,
                value="Typing matrix" if c == 1 else None).font = Font(bold=True)
        ws.cell(row=2, column=c, value=title)
    for index, (organism, _scheme) in enumerate(columns):
        cell = ws.cell(row=1, column=first + index, value=organism or ANY_ORGANISM)
        cell.alignment = Alignment(text_rotation=90, horizontal="center",
                                   vertical="bottom")
        cell.font = Font(bold=True, color="1F4E78")
        cell.fill = SECTION_FILL
    _write_header(ws, 2, lead + [_scheme_title(results, *key) for key in columns])
    for index in range(len(columns)):
        ws.cell(row=2, column=first + index).alignment = Alignment(
            text_rotation=90, horizontal="center", vertical="bottom")
    ws.row_dimensions[1].height = 150
    ws.row_dimensions[2].height = 180
    row = 2
    for result in sorted(results, key=lambda r: r.sample):
        row += 1
        ws.cell(row=row, column=1, value=result.sample).border = CELL_BORDER
        ws.cell(row=row, column=2, value=result.species.name).border = CELL_BORDER
        ws.cell(row=row, column=3, value=result.mlst.sequence_type).border = CELL_BORDER
        ws.cell(row=row, column=4, value=typing_headline(result)
                or organism_typing_absence(result)).border = CELL_BORDER
        not_run = _modules_not_run(result)
        for index, key in enumerate(columns):
            typing = cells.get(result.sample, {}).get(key)
            cell = ws.cell(row=row, column=first + index,
                           value="" if typing is None else _clean(typing.call))
            cell.border = CELL_BORDER
            if typing is None:
                if key[0] in not_run:
                    cell.value = "not determined"
                    cell.fill = _fill(MISSING_FILL)
                continue
            if is_undetermined(typing.call):
                cell.fill = _fill(MISSING_FILL)
            elif is_not_assessed(typing.call):
                cell.font = NOT_CONFIRMED_FONT
            if typing.note:
                cell.comment = _note(app_advice(typing.note)[:2000])
    if not columns:
        ws.cell(row=row + 2, column=1,
                value="No typing scheme applied to any assembly in this run.")
    ws.freeze_panes = ws.cell(row=3, column=first)
    _autosize(ws, maximum=28, skip_rows=2)
    for index in range(len(columns)):
        ws.column_dimensions[get_column_letter(first + index)].width = 22
    ws.column_dimensions["D"].width = 34
    return max(0, row - 2)


def _scheme_title(results: Sequence[SampleResult], organism: str, scheme: str) -> str:
    titles = {typing.heading for result in results for typing in result.typing
              if (typing.organism, typing.scheme) == (organism, scheme)}
    if len(titles) == 1:
        return titles.pop()
    # A group C/G emm type has a heading of its own, which must not head the
    # emm types of the other genomes.
    return organisms.SCHEME_TITLES.get(scheme, typing_label(scheme))


def matrix_data(results: Sequence[SampleResult], cats: Sequence[str]):
    """(columns, cells): columns are (drug class, gene); cells[sample][gene] = best hit.

    The columns hold only the genes the Summary counts, under the same names;
    the rest, of every category, are on the AMR_to_check sheet.
    """
    cells: dict[str, dict[str, Hit]] = {}
    classes: dict[str, str] = {}
    for result in results:
        per = cells.setdefault(result.sample, {})
        bar = confidence.bar_of(result)
        # Every category the Summary grades is graded here too. Taking the raw
        # primary hits for virulence and plasmids left "Genes (n)" counting a
        # locus the Summary had already put on the to-check list, so one
        # workbook could say 42 on Summary and 43 on Virulence_matrix.
        graded_here = [c for c in cats if c in (STRESS, VIRULENCE, PLASMID)]
        chosen = [h for h in result.hits
                  if h.primary and category(h) in cats
                  and category(h) != AMR and category(h) not in graded_here]
        for cat in graded_here:
            chosen += category_rows(result, cat)[0]
        if AMR in cats:
            chosen += amr_rows(result)[0]
        for hit in chosen:
            name = label(hit)
            classes.setdefault(name, hit.drug_class or "")
            if not classes[name] and hit.drug_class:
                classes[name] = hit.drug_class
            current = per.get(name)
            rank = (hit.coverage_pct >= bar.coverage, hit.identity_pct)
            if current is None or rank > (current.coverage_pct >= bar.coverage,
                                          current.identity_pct):
                per[name] = hit
    columns = sorted(classes.items(), key=lambda kv: ((kv[1] or "~").upper(), kv[0].upper()))
    return [(cls, gene) for gene, cls in columns], cells


def _fit_rotated(ws: Worksheet, row: int, first: int, texts: Sequence[str]) -> None:
    """Make room for the rotated headings of *row*. They stay on the screen while the
    sheet scrolls, so a very long one gets more lines instead of a taller row."""
    points = [6.5 * len(text) + 10 for text in texts]
    height = min(200, max([110, *points]))
    ws.row_dimensions[row].height = height
    for column, needed in enumerate(points, start=first):
        ws.cell(row=row, column=column).alignment = Alignment(
            text_rotation=90, horizontal="center", vertical="bottom", wrap_text=needed > height)
        place = ws.column_dimensions[get_column_letter(column)]
        place.width = max(place.width, 2.8 * math.ceil(needed / height))


def write_matrix(ws: Worksheet, results: Sequence[SampleResult], cats: Sequence[str],
                 title: str, missing: dict | None = None) -> int:
    columns, cells = matrix_data(results, cats)
    # The AMR count is the Summary's own, so the two can never disagree; the
    # stress genes beside them have columns but are not resistance genes.
    lead = ["Assembly", "Species", "ST", "AMR genes (distinct, n)" if AMR in cats else "Genes (distinct, n)"]
    first = len(lead) + 1
    # Row 1: drug class above each gene; row 2: the header proper.
    for c, label in enumerate(lead, start=1):
        ws.cell(row=1, column=c, value=title if c == 1 else None).font = Font(bold=True)
    for offset, (cls, _gene) in enumerate(columns):
        cell = ws.cell(row=1, column=first + offset, value=cls or "-")
        cell.font = Font(bold=True, color="1F4E78")
        cell.fill = SECTION_FILL
    _write_header(ws, 2, lead + [gene for _cls, gene in columns])
    for offset in range(len(columns)):
        ws.column_dimensions[get_column_letter(first + offset)].width = 5.5
    _fit_rotated(ws, 1, first, [cls or "-" for cls, _gene in columns])
    _fit_rotated(ws, 2, first, [gene for _cls, gene in columns])
    mutation = MUTATION in cats
    for r, result in enumerate(results, start=3):
        per = cells.get(result.sample, {})
        count = category_counts(result)[AMR] if AMR in cats else len(per)
        count = count_value(result, cats[0], count, missing)
        lead_values = [result.sample, result.species.name, result.mlst.sequence_type, count]
        for c, value in enumerate(lead_values, start=1):
            cell = ws.cell(row=r, column=c, value=_clean(value))
            cell.border = CELL_BORDER
        for offset, (_cls, gene) in enumerate(columns):
            cell = ws.cell(row=r, column=first + offset)
            cell.border = CELL_BORDER
            hit = per.get(gene)
            if hit is None:
                continue
            cell.value = round(hit.identity_pct, 1)
            cell.number_format = "0.0"
            cell.alignment = Alignment(horizontal="center")
            cell.fill = _fill(MUTATION_COLOUR if mutation else identity_colour(hit.identity_pct))
            font = weak_font(hit)
            if font is not None:
                cell.font = font
    last_col = max(len(lead), len(lead) + len(columns))
    last_row = 2 + len(results)
    ws.freeze_panes = ws.cell(row=3, column=first)
    ws.auto_filter.ref = f"A2:{get_column_letter(last_col)}{last_row}"
    ws.column_dimensions["A"].width = max(12, min(50, max((len(r.sample) for r in results),
                                                          default=10) + 2))
    ws.column_dimensions["B"].width = 26
    ws.column_dimensions["C"].width = 8
    ws.column_dimensions["D"].width = 9
    if not columns and not all(not_screened(r, cats[0], missing) for r in results):
        ws.cell(row=3 + len(results), column=1,
                value="No gene of this category is counted in any assembly. Any that were "
                      "found but not counted are on AMR_to_check.").font = Font(italic=True)
    return len(columns)


def mutation_matrix_data(results: Sequence[SampleResult]):
    """(columns, cells): one column per gene; cells[sample][gene] = that gene's calls."""
    cells: dict[str, dict[str, list[Hit]]] = {}
    said: dict[str, dict[str, bool]] = {}  # gene -> resistance -> whether a call established it
    for result in results:
        per = cells.setdefault(result.sample, {})
        for hit in sort_hits(result.hits):
            if not hit.primary or category(hit) != MUTATION:
                continue
            gene = hit.gene
            detail = mutation_detail(hit)
            resistance = (detail.resistance if detail is not None and detail.resistance
                          else (hit.drug_class or "").lower())
            texts = said.setdefault(gene, {})
            texts[resistance] = texts.get(resistance, False) or not is_contig_end(hit)
            per.setdefault(gene, []).append(hit)
    # "Loss of function not established" heads a gene only if that is all there is.
    classes = {gene: "\n".join(sorted(text for text, established in texts.items() if text and (
        established or not any(texts.values())))) for gene, texts in said.items()}
    columns = sorted(classes.items(), key=lambda kv: ((kv[1] or "~").upper(), kv[0].upper()))
    return [(resistance, gene) for gene, resistance in columns], cells


def _residue_number(hit: Hit) -> int:
    """The position a change sits at, so one gene's changes read in order (S83L; D87N)."""
    match = re.search(r"-?\d+", change_text(hit))
    return int(match.group(0)) if match else 0


def write_mutation_matrix(ws: Worksheet, results: Sequence[SampleResult], title: str,
                          missing: dict | None = None) -> int:
    """Assemblies x genes; each cell states the change(s) the assembly carries."""
    columns, cells = mutation_matrix_data(results)
    lead = ["Assembly", "Species", "ST", "Mutations (n)"]
    first = len(lead) + 1
    ws.cell(row=1, column=1, value=title).font = Font(bold=True)
    ws.cell(row=2, column=1, value="Above each gene: the resistance its calls are associated "
                                   "with. Cell: the change the assembly carries (empty = none "
                                   "detected). Blue: substitution, rRNA or promoter change; "
                                   "orange: gene disruption; grey and struck through: gene cut "
                                   "by a contig end - NOT evidence of disruption, and loss of "
                                   "function was not assessed.").font = Font(italic=True, size=9)
    ws.merge_cells(start_row=2, start_column=1, end_row=2, end_column=4)
    ws.cell(row=2, column=1).alignment = Alignment(wrap_text=True, vertical="top")
    for offset, (resistance, _gene) in enumerate(columns):
        cell = ws.cell(row=2, column=first + offset, value=resistance or "-")
        cell.alignment = Alignment(wrap_text=True, horizontal="center", vertical="bottom")
        cell.font = Font(bold=True, color="1F4E78")
        cell.fill = SECTION_FILL
    _write_header(ws, 3, lead + [gene for _r, gene in columns])
    ws.row_dimensions[2].height = min(409, max(
        60, 15 * max((_lines(resistance, 16) for resistance, _gene in columns), default=0)))
    for r, result in enumerate(results, start=4):
        per = cells.get(result.sample, {})
        n = count_value(result, MUTATION, sum(len(v) for v in per.values()), missing)
        for c, value in enumerate([result.sample, result.species.name, result.mlst.sequence_type,
                                   n], start=1):
            cell = ws.cell(row=r, column=c, value=_clean(value))
            cell.border = CELL_BORDER
        for offset, (_r, gene) in enumerate(columns):
            cell = ws.cell(row=r, column=first + offset)
            cell.border = CELL_BORDER
            hits = per.get(gene)
            if not hits:
                continue
            hits = sorted(hits, key=_residue_number)
            cell.value = _clean("; ".join(change_text(h) for h in hits))
            cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
            colours = {type_colour(h) for h in hits}
            # The strongest finding: grey, "not assessed", only if there is nothing else.
            cell.fill = _fill(next(colour for colour in (
                DISRUPTION_COLOUR, MUTATION_COLOUR, DIVERGENT_COLOUR, CONTIG_END_COLOUR)
                if colour in colours))
            if all(type_colour(h) == CONTIG_END_COLOUR for h in hits):
                cell.font = NOT_CONFIRMED_FONT
            cell.comment = _note(_clean("\n".join(mutation_summary(h) for h in hits)))
    last_col = max(len(lead), len(lead) + len(columns))
    ws.freeze_panes = ws.cell(row=4, column=first)
    ws.auto_filter.ref = f"A3:{get_column_letter(last_col)}{3 + len(results)}"
    ws.column_dimensions["A"].width = max(12, min(50, max((len(r.sample) for r in results),
                                                          default=10) + 2))
    ws.column_dimensions["B"].width = 26
    ws.column_dimensions["C"].width = 8
    ws.column_dimensions["D"].width = 11
    for offset in range(len(columns)):
        ws.column_dimensions[get_column_letter(first + offset)].width = 17
    if not columns and not all(not_screened(r, MUTATION, missing) for r in results):
        ws.cell(row=4 + len(results), column=1,
                value="No point mutations or disruptions in any assembly.").font = Font(italic=True)
    return len(columns)


def write_cumulative_workbook(results: Sequence[SampleResult], path: Path,
                              info: RunInfo | None = None) -> Path:
    info = info or RunInfo()
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    wb = _Book()
    ws = wb.create_sheet("Summary")
    titles, rows = cumulative_summary_rows(results, info.missing_analyses)
    _write_header(ws, 1, titles)
    for r, values in enumerate(rows, start=2):
        for c, value in enumerate(values, start=1):
            cell = ws.cell(row=r, column=c, value=value)
            cell.border = CELL_BORDER
    ws.freeze_panes = "C2"
    ws.auto_filter.ref = f"A1:{get_column_letter(len(titles))}{len(rows) + 1}"
    _autosize(ws, maximum=60)
    # The gene block: a narrow rotated column each, the header filled in its
    # category's colour and noting the drug class, so the grouping survives
    # without a second header row that would move every other reader's row 1.
    genes = summary_gene_columns(results)
    cells = summary_gene_cells(results)
    # The Reserve flags: colour and a sentence on every cell that is not a plain
    # clear result, so nothing a reader must act on rests on a bare word.
    flag_first = summary_flag_first_column(titles, genes)
    for offset, agent in enumerate(reserve.AGENTS):
        head = ws.cell(row=1, column=flag_first + offset)
        head.comment = Comment(_clean(f"{agent.name} -- {agent.about}."), "HYDRA-Win")
        ws.column_dimensions[get_column_letter(flag_first + offset)].width = 5.5
    _fit_rotated(ws, 1, flag_first, [flag_column_title(a) for a in reserve.AGENTS])
    for r, result in enumerate(results, start=2):
        for offset, flag in enumerate(reserve.flags(result, counted_hits(result))):
            if flag.level == reserve.CLEAR:
                continue
            cell = ws.cell(row=r, column=flag_first + offset)
            cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
            cell.comment = Comment(_clean(flag.why), "HYDRA-Win")
            if flag.level in FLAG_FILLS:
                cell.fill = _fill(FLAG_FILLS[flag.level])
            else:
                cell.font = REDUNDANT_FONT
    if genes:
        first = summary_gene_first_column(titles, genes)
        for offset, (cat, cls, gene) in enumerate(genes):
            cell = ws.cell(row=1, column=first + offset)
            cell.fill = _fill(CATEGORY_COLOURS[cat])
            cell.font = Font(bold=True, color="1F4E78")
            cell.comment = Comment(_clean(f"{cat} | {cls or '-'} | {gene}"), "HYDRA-Win")
            ws.column_dimensions[get_column_letter(first + offset)].width = 5.5
        _fit_rotated(ws, 1, first, [gene for _cat, _cls, gene in genes])
        for r, result in enumerate(results, start=2):
            found = cells.get(result.sample, {})
            for offset, (cat, _cls, gene) in enumerate(genes):
                hits = found.get((cat, gene))
                if not hits:
                    continue
                cell = ws.cell(row=r, column=first + offset)
                if cat != MUTATION:
                    cell.number_format = "0.0"
                cell.alignment = Alignment(horizontal="center", vertical="center",
                                           wrap_text=cat == MUTATION)
                cell.fill = _fill(summary_gene_fill(cat, hits))
                if all(is_contig_end(hit) for hit in hits):
                    cell.font = NOT_CONFIRMED_FONT
                elif weak_font(hits[0]) is not None:
                    cell.font = weak_font(hits[0])
    note_row = len(rows) + 3
    run_rows = [(f"NOT PERFORMED ({name} not installed)", impact)
                for name, impact in info.missing_analyses.items()]
    if not genes and summary_gene_columns_and_whether_dropped(results)[1]:
        run_rows += [("Genes", GENE_BLOCK_NOTE)]
    run_rows += [("HYDRA-Win", info.app_version), ("Analysis engine", info.upstream),
                 ("Date", info.date), ("Databases", info.databases)]
    run_rows += list(info.settings.items())
    run_rows += [("Thresholds", info.thresholds), ("Notes", info.notes)]
    for label, value in run_rows:
        ws.cell(row=note_row, column=1, value=label).font = Font(bold=True)
        ws.cell(row=note_row, column=2, value=_clean(value))
        note_row += 1

    for sheet, cats in MATRICES:
        if MUTATION in cats:
            write_mutation_matrix(wb.create_sheet(sheet), results, sheet.replace("_", " "),
                                  info.missing_analyses)
        else:
            write_matrix(wb.create_sheet(sheet), results, cats, sheet.replace("_", " "),
                         info.missing_analyses)
        if sheet == "AMR_matrix":
            rows_left, labels = [], {}
            for result in results:
                _, left_out, own = amr_rows(result)
                labels.update(own)
                for cat in (STRESS, VIRULENCE, PLASMID):  # the other matrices leave genes out too
                    _, check, own = category_rows(result, cat)
                    labels.update(own)
                    left_out += check
                rows_left += [(hit, (result.sample,)) for hit in left_out]
            write_hit_table(wb.create_sheet("AMR_to_check"), rows_left, with_category=True,
                            leading=(("Assembly", None),), labels=labels)

    write_typing_matrix(wb.create_sheet("Typing_matrix"), results)

    long_rows, labels = [], {}
    for result in results:
        labels.update(confident_labels(result.hits, confidence.bar_of(result)))
        for hit in sort_hits(result.hits):
            long_rows.append((hit, (result.sample,)))
    write_hit_table(wb.create_sheet("All_hits"), long_rows,
                    leading=(("Assembly", None),), with_category=True,
                    with_mutation_summary=True, labels=labels)
    _no_formulas(wb)
    wb.save(path)
    return path
