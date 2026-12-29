"""Confident calls: the fixed bar a resistance gene must clear to be counted.

Upstream reports every hit above its detection thresholds (80% identity over
60% of the reference for most nucleotide databases), which is what an expert
screening for novel or partial genes wants. A reader who is not an expert
reads the Summary's "AMR genes: blaTEM-1" as "this isolate carries TEM-1",
and a 72%-covered or 86%-identical hit does not say that.

So the Summary, the window and the cumulative workbook count and list only
confident calls, and name everything else under "to check" with the reason.
Nothing is hidden: every hit is still in its sheet, now with a Call column.

The bar below is what Automatic means, and every run uses it unless the user
sets another (:class:`Bar`), which every workbook then states:

* For a call from the AMRFinderPlus protein search, the identity NCBI curates
  for that gene family (98% for the aac(3) and dfrA families, 85% for cfr),
  and 90% where it curates none: the rule AMRFinderPlus itself applies, read
  from the bundled family table (see hydra_amr.engines.families). For every
  other database, >= 90% identity, AMRFinderPlus's default.
* >= 90% coverage of the reference, and a complete gene. Below 90%
  AMRFinderPlus calls a hit PARTIAL, and so does upstream
  (``Thresholds.partial_coverage``).
* Not cut by a contig end, no internal stop codon, and not split by inserted
  sequence (a match spanning more than 60 bp beyond the reference it covers):
  in each case the gene's presence as a working gene is not established.

The bar applies to the locus: one database clearing it at that locus is
enough, because catalogues hold references of different lengths for the same
gene (NCBI's can include a signal peptide another catalogue lacks).
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from typing import Sequence

from hydra_amr.config import Thresholds
from hydra_amr.db.registry import DATABASES
from hydra_amr.records import Hit

#: ``Hit.resolution`` for a gene cut by a contig end, set upstream by
#: hydra_amr.engines.lesions.disclose_contig_end().
CONTIG_END_RESOLUTION = "CONTIG_END"


def is_contig_end(hit: Hit) -> bool:
    """Whether this call's gene runs off the end of its contig.

    Such a call is kept -- hiding it would hide a real finding behind an assembly
    artefact -- but it is not a confirmed loss of function, and nothing that reads
    it may let it pass for one. It lives here rather than in excel.py because the
    workbook and the Reserve flags must apply one rule, not two copies of it.
    """
    detail = getattr(hit, "mutation", None)
    return (hit.resolution == CONTIG_END_RESOLUTION
            or (detail is not None and detail.call_type == "contig_end"))

#: The confident-call bar (percent). See the module docstring for where each
#: number comes from.
CONFIDENT_IDENTITY = 90.0
CONFIDENT_COVERAGE = Thresholds().partial_coverage

#: Resolutions that never make a confident gene call, and why, in words.
NOT_ESTABLISHED = {
    "CONTIG_END": "cut by a contig end: presence not established",
    "INTERNAL_STOP": "internal stop codon: may not be functional",
}

#: Where HYDRA-Win's AMRFinderPlus protein search files its gene calls, and the
#: methods of a gene call (point mutations and disruptions are not genes).
AMRFINDERPLUS = "protein"
GENE_METHODS = ("EXACTX", "BLASTX", "PARTIALX", "INTERNAL_STOP")
#: What the gene sheets say of a locus only other catalogues call.
NOT_COUNTED = "not counted: AMRFinderPlus does not report this gene"


@dataclass(frozen=True)
class Bar:
    """What a gene must reach to be counted. The defaults are Automatic."""

    #: One identity for every gene, replacing NCBI's curated cut-offs, as
    #: ``amrfinder -i`` does; None keeps them (90% where NCBI sets none).
    identity: float | None = None
    coverage: float = CONFIDENT_COVERAGE
    #: Also count genes only catalogues other than AMRFinderPlus report.
    other_catalogues: bool = False
    #: Where a non-curated *identity* came from, for the reason text. Automatic
    #: now injects a per-catalogue identity (PlasmidFinder's, abricate's), so
    #: "set by user" can no longer be assumed of every figure that is not None.
    identity_source: str = "user"
    #: Whether a PARTIAL call can still be counted when it clears *coverage*.
    #: COMPLETE vs PARTIAL is AMRFinderPlus's own distinction, drawn at 90% of
    #: the reference, and the engine applies that one boundary to every
    #: nucleotide database. PlasmidFinder and abricate have no such concept and
    #: report on coverage alone, so for their catalogues the coverage floor is
    #: the whole rule and the flag would otherwise veto it.
    partial_counts: bool = False
    #: Whether the user set *coverage*: a typed 90 is not Automatic.
    coverage_set: bool = False
    #: database -> (identity, coverage) it was searched at, only where the user set them.
    searched: dict = field(default_factory=dict)


AUTOMATIC = Bar()


#: The workbook's categories whose own source tool says what counts as a call. AMR
#: and stress genes come from AMRFinderPlus and keep its curated per-family rules;
#: VFDB is normally run through abricate, and PlasmidFinder publishes its own
#: defaults. Both are the figures tabulated in docs/how-it-works.md.
VIRULENCE = "Virulence"
PLASMID = "Plasmid"
TOOL_BARS = {
    VIRULENCE: (80.0, 80.0, "abricate"),  # abricate, the usual way VFDB is run
    PLASMID: (95.0, 60.0, "PlasmidFinder"),  # PlasmidFinder's own web defaults
}


def tool_bar(cat: str, bar: Bar, database: str = "") -> Bar:
    """*bar* as it applies to a call of *cat* that *database* makes: on Automatic,
    that category's own tool rule.

    Judging a plasmid replicon against AMRFinderPlus's 90% coverage made
    HYDRA-Win stricter than PlasmidFinder itself, which asks 60%, so a real
    IncHI2A replicon that PlasmidFinder reports fell to the to-check list.
    Automatic is meant to match what each catalogue's own tool would say. A
    value the user sets is theirs: a search cut-off replaces the tool's figure for
    the database it was set for, and the counting rule replaces both in every
    category. Only a counted-gene identity or coverage below the usual 90%, set to
    count more, never raises the figure of a category that asks for less.
    """
    if cat not in TOOL_BARS:
        return bar
    identity, coverage, source = TOOL_BARS[cat]
    own_identity, own_coverage = bar.searched.get(database, (None, None))
    if own_identity is not None:
        identity, source = own_identity, "user"
    if own_coverage is not None:
        coverage = own_coverage
    if bar.identity is not None and (bar.identity >= CONFIDENT_IDENTITY
                                     or bar.identity < identity):
        identity, source = bar.identity, "user"
    if ((bar.coverage_set or bar.coverage != CONFIDENT_COVERAGE)
            and (bar.coverage >= CONFIDENT_COVERAGE or bar.coverage < coverage)):
        coverage = bar.coverage
    return replace(bar, identity=identity, identity_source=source, coverage=coverage,
                   partial_counts=True)


def bar_of(result) -> Bar:
    """The bar *result* was analysed with. It travels with the result, so a
    setting changed after a run cannot change what that run reported."""
    return getattr(result, "hydra_win_bar", AUTOMATIC)


def reported_by_amrfinderplus(hits: Sequence[Hit]) -> bool:
    """Whether the AMRFinderPlus protein search makes a gene call among *hits* (one locus).

    MEGARes and ARG-ANNOT also hold the chromosomal efflux pumps, regulators and
    housekeeping genes NCBI deliberately leaves out of AMRFinderPlus (acrA,
    cpxAR, mexQ...), and some sequences no other catalogue recognises. Counting
    them gave a typical E. coli 54-60 "AMR genes" where AMRFinderPlus finds
    3-10 (docs/amrfinder_comparison.md). So a gene is counted only where the
    protein search, which applies AMRFinderPlus's own rules, calls it too.
    """
    return amrfinderplus_call(hits) is not None


def amrfinderplus_call(hits: Sequence[Hit]) -> Hit | None:
    """The AMRFinderPlus protein search's gene call among *hits* (one locus), or None.

    It is the call a counted gene is named, judged and shown by, whichever
    database was made primary, so one gene has one name on every sheet.
    """
    found = [h for h in hits if h.database == AMRFINDERPLUS and h.method in GENE_METHODS]
    return max(found, key=lambda h: (h.primary, h.coverage_pct, h.identity_pct), default=None)


def is_reported(hits: Sequence[Hit], bar: Bar = AUTOMATIC) -> bool:
    """Whether this locus may be counted at all, given who calls it."""
    return bar.other_catalogues or reported_by_amrfinderplus(hits)


AMR_RULE_TEXT = (
             f"an AMR gene counts as detected only if one database at its locus matches it at "
             f">= {CONFIDENT_IDENTITY:g}% identity over >= {CONFIDENT_COVERAGE:g}% of the "
             "reference gene, complete (not cut by a contig end, no internal stop codon, not "
             "split by inserted sequence). In "
             "the AMRFinderPlus protein search the identity is instead the curated cut-off "
             "NCBI sets for that gene family, where it sets one (98% for the aac(3) and dfrA "
             "families, 85% for cfr), as AMRFinderPlus itself applies it. It is counted "
             "only where the AMRFinderPlus protein search calls it too: a confident call "
             "that only other catalogues make (mostly chromosomal efflux pumps and "
             "regulators NCBI leaves out of AMRFinderPlus) is listed under 'other "
             "catalogues only', not counted. Every other hit of that search is listed under "
             "'to check' with the reason. A weaker hit that only other catalogues make is not "
             "on this page: it is on the AMR_to_check sheet, and every hit stays on its sheet.")


def _other_rules(bar: Bar) -> str:
    """What stress genes, virulence genes and plasmids need, in words."""
    def needs(cat: str, database: str = "") -> str:
        own = tool_bar(cat, bar, database)
        return f">= {own.identity:g}% identity over >= {own.coverage:g}% of the reference"

    virulence = needs(VIRULENCE)
    exceptions: dict[str, list[str]] = {}
    for name in bar.searched:  # databases of resistance genes hold a few virulence genes too
        if DATABASES[name].element_type in ("AMR", "VIRULENCE") \
                and needs(VIRULENCE, name) != virulence:
            exceptions.setdefault(needs(VIRULENCE, name), []).append(name)
    virulence += "".join(f" ({', '.join(names)}: {figures})"
                         for figures, names in exceptions.items())
    return (" Stress genes are counted by the same rule; those left out are on the AMR_to_check "
            f"sheet. Virulence genes need {virulence}, plasmid replicons "
            f"{needs(PLASMID, 'plasmidfinder')}, whichever database calls them, complete or "
            "not, but not cut by a contig end, split or with an internal stop codon.")


def rule_text(bar: Bar = AUTOMATIC) -> str:
    """The counting rule in words, for the workbooks."""
    if replace(bar, searched={}) == AUTOMATIC:  # a search cut-off changes no AMR gene's rule
        return AMR_RULE_TEXT + _other_rules(bar)
    identity = (f">= {bar.identity:g}% identity (set by user, replacing NCBI's cut-off for "
                "each gene family)" if bar.identity is not None else
                f"the identity NCBI curates for its gene family, or >= {CONFIDENT_IDENTITY:g}% "
                "where it sets none")
    coverage = (f">= {bar.coverage:g}% of the reference gene"
                + (" (set by user)" if bar.coverage_set or bar.coverage != CONFIDENT_COVERAGE
                   else ""))
    who = ("whichever database calls it (set by user: Automatic counts only what the "
           "AMRFinderPlus protein search calls too)" if bar.other_catalogues else
           "and only where the AMRFinderPlus protein search calls it too; the others are "
           "listed under 'other catalogues only'")
    return (f"NOT the Automatic rule. An AMR gene counts as detected if one database at its locus "
            f"matches it at {identity}, over {coverage}, not cut by a contig end, with no "
            f"internal stop codon and not split by inserted sequence, {who}. Every other hit is "
            "listed under 'to check' with the reason"
            + ("" if bar.other_catalogues else ", or, if only other catalogues make it, on the "
               "AMR_to_check sheet alone") + ". Every hit is on All_hits." + _other_rules(bar))


RULE_TEXT = rule_text()


@dataclass(frozen=True)
class Verdict:
    confident: bool
    #: Why not, in a few words ("" when confident).
    reason: str = ""
    #: Which call cleared the bar, when it is not the first one judged.
    evidence: str = ""


def _contig_end(hit: Hit) -> bool:
    detail = getattr(hit, "mutation", None)
    return hit.resolution == "CONTIG_END" or (detail is not None
                                              and detail.call_type == "contig_end")


#: A match spanning more of the contig than the reference it covers, by more
#: than this many bases, joins the pieces of a gene split by other sequence:
#: an insertion sequence or transposon, or an assembly gap. AMRFinderPlus
#: reports only the larger piece, as partial. A few bases of indel are not that.
INSERTION_MIN = 60


def inserted_bases(hit: Hit) -> int:
    """Bases of other sequence inside the match; 0 for an uninterrupted gene."""
    spans, _, _ = (getattr(hit, "coverage", "") or "").partition("/")
    covered = 0
    for part in spans.split(","):
        lo, _, hi = part.partition("-")
        try:
            covered += int(hi) - int(lo) + 1
        except ValueError:
            return 0
    if covered <= 0:
        return 0
    # Protein references are measured in residues, the contig in bases.
    per_unit = 3 if hit.database == "protein" else 1
    excess = (int(hit.end) - int(hit.start) + 1) - per_unit * covered
    return excess if excess > INSERTION_MIN else 0


def required_identity(hit: Hit, bar: Bar = AUTOMATIC) -> float:
    """The identity this hit must reach: the user's, its family's curated one, else 90%."""
    if bar.identity is not None:
        return bar.identity
    curated = getattr(hit, "rule_identity", None)
    return float(curated) if curated is not None else CONFIDENT_IDENTITY


def _clears(hit: Hit, bar: Bar) -> bool:
    return (not _contig_end(hit) and hit.resolution not in NOT_ESTABLISHED
            and (bar.partial_counts or hit.resolution != "PARTIAL")
            and not inserted_bases(hit)
            and float(hit.identity_pct) >= required_identity(hit, bar)
            and float(hit.coverage_pct) >= bar.coverage)


def _pct(value) -> str:
    """63.7681 -> '63.8': one decimal is all a reader needs, and 100 stays 100."""
    return f"{round(float(value), 1):g}"


def _why_not(hit: Hit, bar: Bar) -> str:
    if _contig_end(hit):
        return NOT_ESTABLISHED["CONTIG_END"]
    if hit.resolution in NOT_ESTABLISHED:
        return NOT_ESTABLISHED[hit.resolution]
    if inserted_bases(hit):
        return (f"interrupted: the match is split by {inserted_bases(hit)} bp of other "
                "sequence (an insertion), so the gene may not be functional")
    # A PARTIAL flag that this bar does not act on must not be given as the
    # reason: for a catalogue judged on coverage alone the real disqualifier is
    # further down.
    if ((hit.resolution == "PARTIAL" and not bar.partial_counts)
            or float(hit.coverage_pct) < bar.coverage):
        return f"partial: {_pct(hit.coverage_pct)}% of the reference gene"
    if bar.identity is not None:
        where = ("set by user" if bar.identity_source == "user"
                 else f"{bar.identity_source} applies")
        return f"{_pct(hit.identity_pct)}% identity, below the {bar.identity:g}% {where}"
    if getattr(hit, "rule_identity", None) is not None:
        return (f"{_pct(hit.identity_pct)}% identity, below the "
                f"{required_identity(hit):g}% NCBI requires for this gene family: a related "
                "gene, not necessarily this one")
    return (f"{_pct(hit.identity_pct)}% identity: a related gene, not necessarily "
            "this one")


def judge(hits: Sequence[Hit], bar: Bar = AUTOMATIC, cat: str = "") -> Verdict:
    """Judge one locus of *cat* from every call made on it; the first is the one shown.
    Each call is held to the bar of its own database (:func:`tool_bar`)."""
    if not hits:
        return Verdict(False, "no call")
    first = hits[0]
    asked, bar = bar, tool_bar(cat, bar, first.database)
    if _clears(first, bar):
        return Verdict(True)
    if _contig_end(first) or inserted_bases(first) or first.resolution == "INTERNAL_STOP":
        # The gene runs off the contig, or is split by other sequence; another
        # catalogue's shorter reference fitting inside one piece does not make
        # the gene whole. Nor can a nucleotide match see a premature stop codon
        # the protein search found: one nonsense mutation still reads 99.7%.
        return Verdict(False, _why_not(first, bar))
    for other in hits[1:]:
        if _clears(other, tool_bar(cat, asked, other.database)):
            return Verdict(True, evidence=(f"{other.database}: {_pct(other.identity_pct)}% "
                                           f"identity, {_pct(other.coverage_pct)}% coverage"))
    return Verdict(False, _why_not(first, bar))
