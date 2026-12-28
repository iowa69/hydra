"""Tabular views over a set of :class:`~hydra.records.SampleResult`."""

from __future__ import annotations

from typing import Sequence

import pandas as pd

from ..config import CELL_MODES
from ..records import HIT_COLUMNS, SampleResult
from ..utils import HydraError

#: Columns of the flat gene layout, one row per detected gene.
GENE_COLUMNS = ("#FILE", "SEQUENCE", "START", "END", "STRAND", "GENE", "COVERAGE",
                    "COVERAGE_MAP", "GAPS", "%COVERAGE", "%IDENTITY", "DATABASE",
                    "ACCESSION", "PRODUCT", "RESISTANCE")

#: Columns of the element layout, which names the type of every element.
ELEMENT_COLUMNS = ("Name", "Contig id", "Start", "Stop", "Strand", "Element symbol",
                     "Element name", "Scope", "Element type", "Element subtype",
                     "Class", "Subclass", "Method", "Target length",
                     "Reference sequence length", "% Coverage of reference",
                     "% Identity to reference", "Accession of closest sequence")


def long_table(results: Sequence[SampleResult]) -> pd.DataFrame:
    """One row per detected element."""
    rows = [hit.as_row() for result in results for hit in result.hits]
    if not rows:
        return pd.DataFrame(columns=list(HIT_COLUMNS))
    frame = pd.DataFrame(rows)
    for column in HIT_COLUMNS:
        if column not in frame.columns:
            frame[column] = None
    return frame[list(HIT_COLUMNS)].sort_values(
        ["sample", "element_type", "class", "gene"], kind="stable").reset_index(drop=True)


def summary_table(results: Sequence[SampleResult]) -> pd.DataFrame:
    """One row per sample: species, ST, typing calls, counts and QC."""
    rows = [result.summary_row() for result in results]
    if not rows:
        return pd.DataFrame(columns=["sample"])
    frame = pd.DataFrame(rows)
    lead = [c for c in ("sample", "input_type", "species", "species_confidence",
                        "mlst_scheme", "ST") if c in frame.columns]
    rest = [c for c in frame.columns if c not in lead]
    return frame[lead + rest]


def mlst_table(results: Sequence[SampleResult]) -> pd.DataFrame:
    """Per-sample MLST detail including the individual allele calls."""
    rows = []
    for result in results:
        row = {
            "sample": result.sample,
            "scheme": result.mlst.scheme,
            "ST": result.mlst.sequence_type,
            "source": result.mlst.source if result.mlst.scheme != "-" else "-",
            "loci_exact": result.mlst.loci_found,
            "loci_total": result.mlst.loci_total,
            "note": result.mlst.note,
        }
        for locus, allele in result.mlst.alleles.items():
            row[locus] = allele
        rows.append(row)
    return pd.DataFrame(rows) if rows else pd.DataFrame(columns=["sample", "scheme", "ST"])


#: Columns of the long-form typing table.
TYPING_COLUMNS = ("sample", "species", "organism", "scheme", "scheme_name",
                  "call", "lineage", "loci", "evidence", "caveats")


def typing_table(results: Sequence[SampleResult]) -> pd.DataFrame:
    """One row per typing call, with the evidence it rests on and its caveats.

    The wide view in :func:`typing_overview` names the calls; this is the table
    that says what each one was read from. ``evidence`` is the module's
    ``alleles`` mapping -- alleles, residues, identities, coordinates, database
    versions -- and ``caveats`` is its ``note``: what could not be determined,
    what is provisional, what disagreed. Neither reached the reports before, so
    a call could be read without being checked.
    """
    rows = []
    for result in results:
        for typing in result.typing:
            rows.append(typing.as_detail_row(sample=result.sample,
                                             species=result.species.name or "-"))
    if not rows:
        return pd.DataFrame(columns=list(TYPING_COLUMNS))
    return pd.DataFrame(rows)[list(TYPING_COLUMNS)]


def typing_overview(results: Sequence[SampleResult]) -> pd.DataFrame:
    """Per-sample typing calls, one column per scheme, plus the scores.

    The headline view: what every sample was called. A scheme that carries a
    caveat gets a ``<scheme>_note`` column beside it, so a reader of this table
    alone is never shown a call whose qualification is hidden.
    """
    rows = []
    for result in results:
        row = {"sample": result.sample, "species": result.species.name}
        for typing in result.typing:
            row[typing.scheme] = typing.call
            row[f"{typing.scheme}_lineage"] = typing.lineage
            if typing.note:
                row[f"{typing.scheme}_note"] = typing.note
        row.update(result.scores)
        rows.append(row)
    return pd.DataFrame(rows) if rows else pd.DataFrame(columns=["sample"])


def _cell_value(hits: list, mode: str):
    """Reduce the hits sharing one matrix cell to a single value."""
    if not hits:
        return None
    if mode == "binary":
        return 1
    if mode == "count":
        return len(hits)
    if mode == "genes":
        return len({h.gene for h in hits})
    if mode == "identity":
        return round(max(h.identity_pct for h in hits), 2)
    if mode == "coverage":
        return round(max(h.coverage_pct for h in hits), 2)
    if mode == "depth":
        depths = [h.depth for h in hits if h.depth is not None]
        return round(max(depths), 2) if depths else None
    if mode == "fraction":
        fractions = [h.allele_fraction for h in hits if h.allele_fraction is not None]
        return round(max(fractions), 4) if fractions else None
    if mode == "symbol":
        best = max(hits, key=lambda h: (h.identity_pct, h.coverage_pct))
        return f"{best.identity_pct:.0f}/{best.coverage_pct:.0f}"
    raise HydraError(f"unknown cell mode '{mode}'; choose from {', '.join(CELL_MODES)}")


def matrix(results: Sequence[SampleResult], *, rows: str = "sample", columns: str = "gene",
           cell: str = "binary", element_types: Sequence[str] | None = None,
           databases: Sequence[str] | None = None, absent=0,
           drop_empty: bool = True, primary_only: bool = True) -> pd.DataFrame:
    """Pivot the hits into a rows x columns matrix.

    ``rows`` and ``columns`` accept ``sample``, ``gene``, ``class``, ``subclass``,
    ``database``, ``element_type`` or ``product``. Redundant cross-database calls
    for the same locus are excluded unless *primary_only* is turned off, so a
    gene present once is counted once however many databases reported it.
    """
    if cell not in CELL_MODES:
        raise HydraError(f"unknown --cell '{cell}'; choose from {', '.join(CELL_MODES)}")
    field_map = {
        "sample": lambda h: h.sample,
        "gene": lambda h: h.gene,
        "class": lambda h: h.drug_class or "unclassified",
        "subclass": lambda h: h.subclass or "unclassified",
        "database": lambda h: h.database,
        "element_type": lambda h: h.element_type,
        "product": lambda h: h.product or h.gene,
    }
    for axis, name in (("rows", rows), ("columns", columns)):
        if name not in field_map:
            raise HydraError(f"--{axis} must be one of {', '.join(sorted(field_map))} "
                             f"(got '{name}')")
    row_key = field_map[rows]
    col_key = field_map[columns]
    # A pivot keyed on database exists to compare databases, so it must keep
    # every database's own view of a locus.
    drop_redundant = primary_only and "database" not in (rows, columns)

    wanted_types = set(element_types) if element_types else None
    wanted_dbs = set(databases) if databases else None
    buckets: dict[tuple, list] = {}
    all_rows: list[str] = []
    all_cols: list[str] = []
    for result in results:
        label = result.sample
        if rows == "sample" and label not in all_rows:
            all_rows.append(label)
        for hit in result.hits:
            if drop_redundant and not hit.primary:
                continue
            if wanted_types and hit.element_type not in wanted_types:
                continue
            if wanted_dbs and hit.database not in wanted_dbs:
                continue
            r = row_key(hit)
            c = col_key(hit)
            if r not in all_rows:
                all_rows.append(r)
            if c not in all_cols:
                all_cols.append(c)
            buckets.setdefault((r, c), []).append(hit)

    if not all_cols and drop_empty:
        return pd.DataFrame(index=pd.Index(all_rows, name=rows))
    data = {}
    for c in sorted(all_cols):
        column_values = []
        for r in all_rows:
            value = _cell_value(buckets.get((r, c), []), cell)
            column_values.append(absent if value is None else value)
        data[c] = column_values
    frame = pd.DataFrame(data, index=pd.Index(all_rows, name=rows))
    frame.columns.name = columns
    return frame


def _coverage_glyph(hit, width: int = 15) -> str:
    """COVERAGE_MAP: ``=`` where the reference is covered, ``.`` where it is not."""
    if not hit.coverage or width <= 0:
        return ""
    spans, sep, total = hit.coverage.rpartition("/")
    if not sep:
        return ""
    try:
        length = int(total)
    except ValueError:
        return ""
    if length <= 0:
        return ""
    # HYDRA-WIN PATCH 16: measure how much of each bin is covered, instead of
    # testing the single base at its left edge. Sampling one base per bin let a
    # gene covered 2-1500 of 1500 render ".==============": one missing base at
    # position 1 blanked the first hundred, and an alignment shorter than a bin
    # that fell between two sampled positions vanished from the map entirely.
    intervals: list[tuple[float, float]] = []
    for span in spans.split(","):
        start, _, end = span.strip().partition("-")
        if not start:
            continue
        try:
            lo, hi = int(start), int(end or start)
        except ValueError:
            continue
        if lo > hi:
            lo, hi = hi, lo
        left, right = max(0.0, float(lo - 1)), min(float(length), float(hi))
        if right > left:
            intervals.append((left, right))
    if not intervals:
        return "." * width

    intervals.sort()
    merged = [intervals[0]]
    for left, right in intervals[1:]:
        prev_left, prev_right = merged[-1]
        if left <= prev_right:
            merged[-1] = (prev_left, max(prev_right, right))
        else:
            merged.append((left, right))

    bin_width = length / width
    # A bin counts as covered once it is half full, or - for an alignment
    # shorter than a bin - once it holds everything that was aligned at all.
    threshold = min(0.5 * bin_width, sum(r - l for l, r in merged))
    chars = []
    for cell in range(width):
        bin_lo, bin_hi = cell * bin_width, (cell + 1) * bin_width
        overlap = sum(max(0.0, min(r, bin_hi) - max(l, bin_lo)) for l, r in merged)
        chars.append("=" if overlap > 0 and overlap >= threshold else ".")
    return "".join(chars)


def gene_table(results: Sequence[SampleResult]) -> pd.DataFrame:
    """Flat gene layout: one row per detected gene, with span and identity."""
    rows = []
    for result in results:
        source = result.inputs[0] if result.inputs else result.sample
        for hit in result.hits:
            resistance = hit.subclass or hit.drug_class or ""
            # abricate puts the full "start-end/reflen" span in COVERAGE and an
            # alignment glyph in COVERAGE_MAP; scripts parse the former.
            rows.append({
                "#FILE": source, "SEQUENCE": hit.sequence, "START": hit.start, "END": hit.end,
                "STRAND": hit.strand, "GENE": hit.gene,
                "COVERAGE": hit.coverage,
                "COVERAGE_MAP": _coverage_glyph(hit), "GAPS": hit.gaps,
                "%COVERAGE": round(hit.coverage_pct, 2), "%IDENTITY": round(hit.identity_pct, 2),
                "DATABASE": hit.database, "ACCESSION": hit.accession, "PRODUCT": hit.product,
                "RESISTANCE": resistance,
            })
    return pd.DataFrame(rows, columns=list(GENE_COLUMNS))


def element_table(results: Sequence[SampleResult]) -> pd.DataFrame:
    """Element layout: every row states the type and subtype of what was found."""
    rows = []
    for result in results:
        for hit in result.hits:
            reference_length = ""
            if hit.coverage and "/" in hit.coverage:
                reference_length = hit.coverage.rsplit("/", 1)[1]
            rows.append({
                "Name": hit.sample, "Contig id": hit.sequence, "Start": hit.start,
                "Stop": hit.end, "Strand": hit.strand, "Element symbol": hit.gene,
                "Element name": hit.product, "Scope": "core" if hit.database == "ncbi" else "plus",
                "Element type": hit.element_type, "Element subtype": hit.element_subtype,
                "Class": hit.drug_class, "Subclass": hit.subclass, "Method": hit.method,
                "Target length": abs(hit.end - hit.start) + 1,
                "Reference sequence length": reference_length,
                "% Coverage of reference": round(hit.coverage_pct, 2),
                "% Identity to reference": round(hit.identity_pct, 2),
                "Accession of closest sequence": hit.accession,
            })
    return pd.DataFrame(rows, columns=list(ELEMENT_COLUMNS))


#: The mutation table: what exactly changed at each mutation or disruption call,
#: followed by where the call came from.
MUTATION_TABLE_COLUMNS = (
    "sample", "mutation", "mutation_type", "gene", "protein_change", "protein_change_hgvs",
    "nucleotide_change", "observed_codon", "reference_codon", "reference_codon_inferred",
    "base_change", "mutation_location", "gene_location", "intact_reference", "resistance",
    "kleborate_call", "mutation_description", "nucleotide_change_basis", "unresolved",
    "class", "subclass", "method", "identity_pct", "coverage_pct", "allele_fraction", "depth",
    "primary",
)


def mutation_table(results: Sequence[SampleResult]) -> pd.DataFrame:
    """One row per point-mutation or gene-disruption call, the change spelled out first."""
    rows = []
    for result in results:
        for hit in result.hits:
            if hit.mutation is None:
                continue
            row = hit.as_row()
            rows.append({column: row.get(column, "") for column in MUTATION_TABLE_COLUMNS
                         if column != "sample"} | {"sample": result.sample})
    frame = pd.DataFrame(rows, columns=list(MUTATION_TABLE_COLUMNS))
    return frame.sort_values(["sample", "gene", "mutation"], kind="stable").reset_index(drop=True) \
        if not frame.empty else frame


#: Methods whose hits belong in the heteroresistance view: a catalogued site
#: measured from reads, or a read-derived variant that matched the catalogue.
HETERORESISTANCE_METHODS = ("POINTR",)


def heteroresistance_table(results: Sequence[SampleResult],
                           include_uncatalogued: bool = False) -> pd.DataFrame:
    """Resistance point mutations called from reads, with their allele fractions.

    Restricted to catalogued resistance mutations by default. Read-derived
    variants in other genes are real observations but they are not resistance
    calls, and mixing them in would bury a single 23S signal under hundreds of
    rows of ordinary allele variation.
    """
    allowed = set(HETERORESISTANCE_METHODS) | ({"VARIANTR"} if include_uncatalogued else set())
    rows = []
    for result in results:
        for hit in result.hits:
            if hit.allele_fraction is None or hit.method not in allowed:
                continue
            if hit.element_type != "AMR":
                continue
            status = "heteroresistant" if "HETERORESISTANT" in hit.note.upper() else (
                "fixed" if "FIXED" in hit.note.upper() else "detected")
            rows.append({
                "sample": result.sample, "gene": hit.gene,
                "mutation": (hit.mutation.symbol if hit.mutation is not None
                             and hit.mutation.symbol else hit.note.split(";")[0]),
                "class": hit.drug_class, "subclass": hit.subclass,
                "allele_fraction": round(hit.allele_fraction, 4),
                "depth": hit.depth, "status": status, "reference": hit.sequence,
                "position": hit.start, "detail": hit.note,
            })
    return pd.DataFrame(rows, columns=["sample", "gene", "mutation", "class", "subclass",
                                       "allele_fraction", "depth", "status", "reference",
                                       "position", "detail"])


def class_summary(results: Sequence[SampleResult]) -> pd.DataFrame:
    """Sample x drug-class matrix of distinct resistance genes.

    Distinct genes rather than hits: a gene present on three replicons is one
    resistance determinant, not three.
    """
    return matrix(results, rows="sample", columns="class", cell="genes",
                  element_types=["AMR"], absent=0)
