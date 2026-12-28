"""Lineage / sublineage typing and genome-level risk scores.

The allele-based schemes (yersiniabactin, colibactin, aerobactin, salmochelin,
*rmpA*) come from Kleborate and are typed exactly as MLST is: best allele per
locus, then a profile lookup that also yields the lineage label.

The virulence score keeps the published 0-5 definition for the *Klebsiella
pneumoniae* species complex, and applies analogous species-specific rules
elsewhere. The resistance score is computed from the curated drug-class
annotation rather than a Klebsiella-specific gene list, so it is meaningful for
any Gram-negative.
"""

from __future__ import annotations

import csv
import re
from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

from ..config import Config
from ..db.manager import DatabaseStore
from ..records import CONTIG_END_RESOLUTION, Hit, SpeciesCall, TypingResult
from ..utils import LOG
from ..engines.blast import blast, check_db_exists, merge_hsps
from ..engines.nucl import QueryBatch

MIN_ALLELE_IDENTITY = 90.0
MIN_ALLELE_COVERAGE = 80.0

#: Human-readable names and the genera each scheme applies to. A module absent
#: from this table still runs, but only when the species is unknown.
MODULE_INFO: dict[str, dict] = {
    "klebsiella__ybst": {"label": "ybST", "locus": "Yersiniabactin",
                         "genera": ("Klebsiella", "Raoultella", "Enterobacter", "Citrobacter",
                                    "Escherichia", "Serratia")},
    "klebsiella__cbst": {"label": "cbST", "locus": "Colibactin",
                         "genera": ("Klebsiella", "Escherichia", "Citrobacter", "Enterobacter")},
    "klebsiella__abst": {"label": "AbST", "locus": "Aerobactin",
                         "genera": ("Klebsiella", "Escherichia", "Enterobacter", "Salmonella")},
    "klebsiella__smst": {"label": "SmST", "locus": "Salmochelin",
                         "genera": ("Klebsiella", "Escherichia", "Enterobacter")},
    "klebsiella__rmst": {"label": "RmST", "locus": "RmpADC", "genera": ("Klebsiella",)},
    "klebsiella__rmpa2": {"label": "rmpA2", "locus": "rmpA2", "genera": ("Klebsiella",)},
    "klebsiella_pneumo_complex__wzi": {"label": "wzi", "locus": "wzi",
                                       "genera": ("Klebsiella",)},
    "escherichia__ectyper": {"label": "serotype", "locus": "O/H antigen",
                             "genera": ("Escherichia", "Shigella")},
    "escherichia__pathovar": {"label": "pathovar_markers", "locus": "pathovar",
                              "genera": ("Escherichia", "Shigella")},
    "escherichia__mlst_achtman": {"label": "ST_achtman", "locus": "MLST",
                                  "genera": ("Escherichia", "Shigella")},
    "escherichia__mlst_pasteur": {"label": "ST_pasteur", "locus": "MLST",
                                  "genera": ("Escherichia", "Shigella")},
    "escherichia__mlst_lee": {"label": "ST_lee", "locus": "MLST",
                              "genera": ("Escherichia", "Shigella")},
}

#: Modules that ship allele FASTAs but are not lineage schemes. The ``__amr``
#: modules are resistance gene catalogues, which Hydra screens itself, and the
#: complex-specific ``__mlst`` modules duplicate the PubMLST schemes.
EXCLUDED_MODULES: frozenset[str] = frozenset({
    "klebsiella_pneumo_complex__amr",
    "escherichia__amr",
    "klebsiella_pneumo_complex__mlst",
    "klebsiella_oxytoca_complex__mlst",
})

#: Loci that describe virulence rather than lineage. Everything else in
#: MODULE_INFO is a typing scheme and must not raise a virulence score.
VIRULENCE_LOCI = frozenset({
    "Yersiniabactin", "Colibactin", "Aerobactin", "Salmochelin", "RmpADC", "rmpA2",
})

#: Virulence-score rules keyed by the genus (or genus+species) they apply to.
#: Each rule maps a score onto the set of loci that must be present.
VIRULENCE_RULES: dict[str, list[tuple[int, tuple[str, ...], tuple[str, ...]]]] = {
    # (score, all-of, none-of) evaluated highest score first
    "Klebsiella": [
        (5, ("Colibactin", "Aerobactin"), ()),
        (4, ("Aerobactin", "Yersiniabactin"), ()),
        (3, ("Aerobactin",), ()),
        (2, ("Colibactin",), ()),
        (1, ("Yersiniabactin",), ()),
    ],
    "Escherichia": [
        (3, ("Colibactin", "Aerobactin"), ()),
        (2, ("Aerobactin",), ()),
        (1, ("Yersiniabactin",), ()),
    ],
}


@dataclass
class SchemeProfile:
    loci: list[str]
    table: dict[tuple[str, ...], str]
    lineage: dict[str, str]
    lineage_column: str = ""


def _load_profiles(path: Path) -> SchemeProfile:
    loci: list[str] = []
    table: dict[tuple[str, ...], str] = {}
    lineage: dict[str, str] = {}
    lineage_column = ""
    if not path.exists():
        return SchemeProfile(loci, table, lineage)
    with open(path) as handle:
        header = handle.readline().rstrip("\n").split("\t")
        for name in header[1:]:
            if "lineage" in name.lower() or name.lower() in ("clonal_complex", "cc"):
                lineage_column = name
                continue
            loci.append(name)
        for line in handle:
            if not line.strip():
                continue
            row = line.rstrip("\n").split("\t")
            if len(row) < len(loci) + 1:
                continue
            st = row[0]
            table[tuple(row[1:len(loci) + 1])] = st
            if lineage_column and len(row) > len(loci) + 1:
                lineage[st] = row[len(loci) + 1].strip()
    return SchemeProfile(loci, table, lineage, lineage_column)


#: `delete_rmpA_1` ... `delete_rmpA_52` are 52 near-identical truncation variants of
#: one marker, not 52 markers. Serotype antigens (O121, H7) carry no underscore and
#: are never touched by this.
_MARKER_VARIANT = re.compile(r"^(?P<stem>.+?)_\d+$")


def _marker_stem(name: str) -> str:
    match = _MARKER_VARIANT.match(name)
    return match.group("stem") if match else name


def _best_per_marker(groups: list) -> list:
    """Collapse numbered variants of one marker to the best-scoring allele.

    Only collapses where a stem is shared by more than one key: a marker that
    happens to end in a number keeps its own name.
    """
    by_stem: dict = {}
    for key, value in groups:
        by_stem.setdefault(_marker_stem(key), []).append((key, value))
    out = []
    for stem, members in by_stem.items():
        if len(members) == 1:
            out.append(members[0])
        else:
            # value is (allele, identity, coverage)
            out.append(max(members, key=lambda kv: (kv[1][1], kv[1][2])))
    return sorted(out, key=lambda kv: _marker_sort_key(kv[0]))



class LineageTyper:
    """Types every installed lineage scheme in a single BLAST pass."""

    def __init__(self, store: DatabaseStore, config: Config):
        self.store = store
        self.config = config
        entry = store.require_installed("lineage")
        self.root = store.root / entry["path"]
        self.modules: list[str] = [m for m in entry.get("modules", [])
                                   if m not in EXCLUDED_MODULES]
        self.fasta = self.root / "blast" / "alleles.fna"
        self._profiles: dict[str, SchemeProfile] = {}

    def profiles(self, module: str) -> SchemeProfile:
        if module not in self._profiles:
            self._profiles[module] = _load_profiles(self.root / module / "profiles.tsv")
        return self._profiles[module]

    def applicable_modules(self, species: SpeciesCall | None) -> list[str]:
        """Modules worth reporting for a species (all of them when species is unknown)."""
        genus = species.genus if species else ""
        if not genus:
            return list(self.modules)
        out = []
        for module in self.modules:
            info = MODULE_INFO.get(module)
            if info is None or genus in info["genera"]:
                out.append(module)
        return out

    def type_batch(self, batch: QueryBatch, workdir: Path, threads: int | None = None,
                   species_by_sample: dict[str, SpeciesCall] | None = None,
                   ) -> dict[str, list[TypingResult]]:
        check_db_exists(self.fasta, "nucl")
        threads = threads or self.config.threads
        out_tab = workdir / "lineage.blastn.tsv"
        LOG.info("lineage typing: %d schemes", len(self.modules))
        hsps = blast(
            "blastn", batch.path, self.fasta, out_tab,
            threads=threads, evalue=1e-20, task="megablast", word_size=20,
            perc_identity=MIN_ALLELE_IDENTITY - 5.0, max_target_seqs=10000,
        )
        merged = merge_hsps(hsps)

        # sample -> module -> locus -> (allele, identity, coverage, bitscore)
        found: dict[str, dict[str, dict[str, tuple[str, float, float, float]]]] = \
            defaultdict(lambda: defaultdict(dict))
        for hit in merged:
            if hit.identity_pct < MIN_ALLELE_IDENTITY or hit.coverage_pct < MIN_ALLELE_COVERAGE:
                continue
            piece = batch.id_map.get(hit.qseqid)
            if piece is None:
                continue
            module, _, rest = hit.sseqid.partition("#")
            parts = rest.split(".")
            if len(parts) < 2:
                continue
            locus, allele = parts[0], ".".join(parts[1:])
            if not self.profiles(module).table:
                # Schemes with no profile table keep every allele in one FASTA,
                # so the file stem is the same for all of them. Where the alleles
                # are *named* - serotype antigens, pathovar markers - each name
                # is its own thing to report. Where they are *numbered*, as in
                # wzi, they are alleles of one locus and only the best belongs
                # in the output.
                if not allele.split(".")[0].isdigit():
                    locus = _marker_group(allele)
            sample = piece.sample
            candidate = (allele, hit.identity_pct, hit.coverage_pct, hit.bitscore)
            current = found[sample][module].get(locus)
            if current is None or _better(candidate, current):
                found[sample][module][locus] = candidate

        results: dict[str, list[TypingResult]] = {}
        species_by_sample = species_by_sample or {}
        for sample in sorted(batch.samples()):
            modules = self.applicable_modules(species_by_sample.get(sample))
            results[sample] = self._call_sample(found.get(sample, {}), modules)
        return results

    def _call_sample(self, by_module: dict[str, dict[str, tuple]],
                     modules: list[str]) -> list[TypingResult]:
        out: list[TypingResult] = []
        for module in modules:
            hits = by_module.get(module, {})
            info = MODULE_INFO.get(module, {})
            label = info.get("label", module.split("__")[-1])
            profile = self.profiles(module)
            scheme_loci = profile.loci or sorted(hits)
            if not hits:
                out.append(TypingResult(scheme=label, call="-", lineage="-",
                                        loci_found=0, loci_total=len(scheme_loci)))
                continue
            alleles: dict[str, str] = {}
            exact = 0
            for locus in scheme_loci:
                hit = hits.get(locus)
                if hit is None:
                    alleles[locus] = "-"
                elif hit[1] >= 100.0 and hit[2] >= 100.0:
                    alleles[locus] = hit[0]
                    exact += 1
                else:
                    alleles[locus] = f"{hit[0]}*"
            call = "-"
            lineage = "-"
            note = ""
            if profile.table:
                key = tuple(alleles[locus] for locus in scheme_loci)
                st = profile.table.get(key)
                if st is not None:
                    call = st
                    lineage = profile.lineage.get(st, "-")
                elif exact or any(v != "-" for v in alleles.values()):
                    call = "NA"
                    note = "locus present, allele combination not in profile table"
                    lineage = _majority_lineage(profile, alleles, scheme_loci)
            elif hits:
                # No profile table: report every marker or antigen found, best
                # allele per group. A single-locus scheme such as wzi has one
                # group and so still reports just its allele.
                groups = sorted(hits.items(), key=lambda kv: _marker_sort_key(kv[0]))
                antigens = [key for key, _v in groups if _ANTIGEN_NAME.fullmatch(key)]
                if antigens and len(antigens) == len(groups):
                    # Conventional serotype notation, e.g. O121:H7.
                    call = ":".join(antigens)
                else:
                    # The allele is the answer: a marker scheme names its
                    # alleles after the marker, a single-locus scheme such as
                    # wzi numbers them. Numbered variants of one marker collapse
                    # to their best allele -- rmpA2's scheme holds 52 truncation
                    # variants of a single marker, and joining them all produced
                    # a 700-character cell that named nothing.
                    call = "/".join(str(value[0]) for _key, value in _best_per_marker(groups))
                lineage = "-"
            present = sum(1 for value in alleles.values() if value != "-")
            out.append(TypingResult(scheme=label, call=call, lineage=lineage or "-",
                                    alleles=alleles, loci_found=present,
                                    loci_total=len(scheme_loci), note=note))
        return out


_ANTIGEN = re.compile(r"^([OH]\d+)[-_]")
_ANTIGEN_NAME = re.compile(r"[OH]\d+")


def _marker_group(allele: str) -> str:
    """The thing an allele of a profile-less scheme identifies.

    ``O88-4-wzx`` and ``O88-2-wzy`` are two genes of the same O antigen, while
    ``H7-6-fliC`` is a different antigen and has to stay separate; a pathovar
    marker such as ``ipaH_c`` is its own group.
    """
    match = _ANTIGEN.match(allele)
    if match:
        return match.group(1)
    return allele.split("-")[0]


def _marker_sort_key(group: str) -> tuple:
    """O antigens before H antigens, each in numeric order, then everything else."""
    match = re.fullmatch(r"([OH])(\d+)", group)
    if match:
        return (0 if match.group(1) == "O" else 1, int(match.group(2)), group)
    return (2, 0, group)


def _majority_lineage(profile: SchemeProfile, alleles: dict[str, str],
                      scheme_loci: list[str]) -> str:
    """Lineage for an unlisted allele combination, or ``-`` when it is ambiguous.

    Only a combination one allele away from a known profile is annotated, and
    only when every profile that close agrees on the lineage. A looser
    nearest-neighbour rule is wrong often enough to mislead: on the *E. coli*
    Achtman scheme, accepting a half-match names the wrong clonal complex for a
    third of novel profiles.
    """
    if not profile.lineage:
        return "-"
    observed = [alleles[locus].rstrip("*") for locus in scheme_loci]
    if any(value == "-" for value in observed):
        return "-"
    best_shared = -1
    nearest: set[str] = set()
    for key, st in profile.table.items():
        shared = sum(1 for a, b in zip(key, observed) if a == b)
        if shared > best_shared:
            best_shared = shared
            nearest = {profile.lineage.get(st, "")}
        elif shared == best_shared:
            nearest.add(profile.lineage.get(st, ""))
    # One differing allele at most, and no disagreement among equally close profiles.
    if best_shared < len(scheme_loci) - 1 or len(nearest) != 1:
        return "-"
    lineage = next(iter(nearest)).strip()
    return f"{lineage} (single-locus variant)" if lineage else "-"


def _better(candidate: tuple, current: tuple) -> bool:
    def rank(value: tuple) -> tuple:
        exact = value[1] >= 100.0 and value[2] >= 100.0
        return (exact, value[2], value[1], value[3])
    return rank(candidate) > rank(current)


# ---------------------------------------------------------------------- scores
def _has_class(hits: list[Hit], *, drug_class: str = "", subclass: str = "",
               gene_prefix: str = "") -> bool:
    for hit in hits:
        if hit.element_type != "AMR":
            continue
        # A gene cut by a contig end is reported, but its loss of function was
        # never established, so it cannot carry a score that says resistance is
        # present. The row stays; only this derived flag ignores it.
        if hit.resolution == CONTIG_END_RESOLUTION:
            continue
        if drug_class and drug_class.upper() in (hit.drug_class or "").upper():
            return True
        if subclass and subclass.upper() in (hit.subclass or "").upper():
            return True
        if gene_prefix and hit.gene.lower().startswith(gene_prefix.lower()):
            return True
    return False


#: Beta-lactamase families that are chromosomal, intrinsic or narrow-spectrum.
#: They are catalogued under a cephalosporin subclass but are not ESBLs, and
#: counting them would make every E. coli (which all carry blaEC) score 1.
_NOT_ESBL_FAMILIES = (
    "blaec", "ampc", "blaampc", "blaact", "blamir", "blacmy", "bladha", "blafox",
    "blamox", "blaadc", "blacfe", "blalat", "blabil", "blaoxa-1", "blaoxy",
    "blaokp", "blalen", "blasrt", "blacepa", "blapdc", "blaz",
)
#: Determinants that are part of the species' own chromosome rather than
#: something it acquired, keyed by the organisms they are intrinsic to.
#:
#: These are real resistance determinants and are reported as such, but on their
#: own they do not predict a resistant phenotype: oqxAB is the chromosomal efflux
#: pump of K. pneumoniae and sits in 1257 of 1279 clinical isolates here, so
#: treating it as evidence of fluoroquinolone resistance marks every isolate
#: resistant and the prediction carries no information. Clinical fluoroquinolone
#: resistance in this species is driven by the QRDR mutations in gyrA and parC.
#: Deliberately short. Every entry has to earn its place by making the
#: prediction better, and only oqxAB does: excluding it takes ciprofloxacin from
#: 0.500 to 0.832 balanced accuracy. Marking acrAB and fosA the same way -- both
#: equally chromosomal -- moved tigecycline and fosfomycin the wrong way, so they
#: are left out. Intrinsic is not the same as uninformative.
INTRINSIC_DETERMINANTS: dict[str, frozenset[str]] = {
    "oqxa": frozenset(_KPSC_NAMES := {
        "Klebsiella_pneumoniae", "Klebsiella_oxytoca",
        "Klebsiella_variicola", "Klebsiella_quasipneumoniae"}),
    "oqxb": frozenset(_KPSC_NAMES),
}


def is_intrinsic(gene: str, organism: str | None) -> bool:
    """Whether *gene* is part of *organism*'s own chromosome.

    Matched on the family, so oqxB19 and oqxB20 are recognised as oqxB.
    """
    if not organism:
        return False
    key = re.sub(r"\d+$", "", _strip_bla(gene))
    return organism in INTRINSIC_DETERMINANTS.get(key, frozenset())


#: Outer-membrane porins. Their loss raises the carbapenem MIC, so the
#: catalogues file them under a carbapenem subclass, but they are structural
#: proteins rather than beta-lactamases and must not satisfy the carbapenemase
#: test. Loss of function in them is reported in its own right.
_PORIN_GENES = ("ompk35", "ompk36", "ompk37", "ompc", "ompf", "oprd")
#: Gene-name fragments that identify a carbapenemase when curated subclass
#: annotation is missing, as it is for databases with no AMRFinderPlus family.
_CARBAPENEMASE_HINTS = ("kpc", "ndm", "vim", "imp", "oxa-23", "oxa-24", "oxa-40",
                        "oxa-48", "oxa-51", "oxa-58", "oxa-181", "oxa-232", "ges-",
                        "spm", "gim", "sim", "bic", "dim", "aim", "smb", "tmb", "frl")
#: Beta-lactamase families whose members are extended-spectrum as a family, taken
#: from the family descriptions AMRFinderPlus publishes ("CTX-M family
#: extended-spectrum class A beta-lactamase"). A curated subclass cannot stand in
#: for this: NCBI files blaOXA-1, blaDHA-1 and blaCTX-M-15 alike under
#: CEPHALOSPORIN, so reading the subclass calls a narrow-spectrum oxacillinase
#: and a plasmid AmpC extended-spectrum.
_ESBL_FAMILIES = (
    "ampc_kaer", "blaadc", "blabel", "blacess", "blacga", "blacha", "blachc",
    "blacia", "blacme", "blactx-m", "blakluc", "blal2", "blamun", "blaoch",
    "blaoxy", "blaper", "blapme", "blaraa", "blarahn", "blarasa", "blatla",
    "blatla2", "blaveb", "cepa", "cfxa2", "cfxa3", "cfxa4",
)
#: Families that carry both narrow- and extended-spectrum members, so the allele
#: decides. Listed individually because no family-level annotation can separate
#: blaSHV-1 from blaSHV-12.
#: Matched exactly, never by prefix: ``shv-2`` must not also match ``shv-28``,
#: which is chromosomal and narrow-spectrum.
_ESBL_HINTS = ("shv-2", "shv-3", "shv-4", "shv-5", "shv-12", "shv-13", "shv-15",
               "shv-18", "shv-24", "shv-30", "shv-31", "tem-3", "tem-10",
               "tem-12", "tem-24", "tem-52", "ges-1", "ges-9", "oxa-11",
               "oxa-14", "oxa-15", "oxa-16", "oxa-17", "sfo-1")


@lru_cache(maxsize=4)
def esbl_alleles(db_root: Path) -> frozenset[str]:
    """Alleles NCBI describes as extended-spectrum, normalised to bare names.

    AMRFinderPlus annotates each reference protein with a description that names
    the spectrum and the molecular class -- "extended-spectrum class A
    beta-lactamase SHV-12" against "broad-spectrum class A beta-lactamase
    SHV-28". That is the only field in any database Hydra ships that separates
    the two, and it separates them per allele rather than per family, which is
    what the question needs: blaSHV-1 and blaSHV-12 share a family and differ in
    spectrum.

    Class C enzymes are excluded. NCBI calls a derepressed AmpC
    extended-spectrum, but a plasmid AmpC is not an ESBL clinically and counting
    it disagrees with every curated list.

    Measured against Kleborate's curation over the 2188 beta-lactamase alleles
    both catalogue, this agrees on 95.25%; the drug subclass agrees on 76.8%.
    """
    meta = db_root / "prot" / "protein" / "meta.tsv"
    if not meta.exists():
        return frozenset()
    found: set[str] = set()
    with open(meta, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            product = (row.get("product") or "").lower()
            if "extended-spectrum" not in product or "class c" in product:
                continue
            gene = (row.get("gene") or "").strip()
            if gene:
                found.add(_strip_bla(gene))
    LOG.debug("loaded %d extended-spectrum alleles from %s", len(found), meta)
    return frozenset(found)


def _family_of(hit: Hit) -> str:
    # HYDRA-WIN PATCH 5: a call named by its gene family (blaCTX-M) is scored
    # by its closest allele (blaCTX-M-15), as it was before the renaming.
    return (getattr(hit, "closest", "") or hit.gene or "").lower()


def _strip_bla(name: str) -> str:
    """Reduce a gene label to a bare family-and-allele name.

    The same gene reaches here under one spelling per database: ``blaOXA-1``
    from NCBI, ``(Bla)blaOXA-1`` from ARG-ANNOT, ``blaOXA-1_1`` from ResFinder
    and ``OXA-1`` from CARD. Comparing the raw label against a family list
    matches only the first of those, so the exclusions fail silently and a
    narrow-spectrum oxacillinase is scored as an ESBL.
    """
    key = name.strip().lower()
    if key.startswith("(") and ")" in key:          # ARG-ANNOT's "(Bla)" prefix
        key = key.split(")", 1)[1]
    if key.startswith("bla"):
        key = key[3:]
    # ResFinder appends a copy number: blaOXA-1_1. Allele numbers are kept,
    # since blaSHV-1 and blaSHV-12 are different genes.
    if "_" in key:
        head, _, tail = key.rpartition("_")
        if tail.isdigit() and head:
            key = head
    return key


def _in_family(name: str, families: tuple[str, ...]) -> bool:
    """True when *name* is a member of one of *families*.

    Matching stops at a family boundary: ``blaCTX-M-15`` must not be read as a
    member of ``blaACT`` just because ``ct`` happens to start its name.
    """
    key = _strip_bla(name)
    for family in families:
        stem = _strip_bla(family)
        if key == stem or key.startswith(stem + "-"):
            return True
    return False


def resistance_score(hits: list[Hit],
                     known_esbl: frozenset[str] = frozenset()) -> tuple[int, dict[str, bool]]:
    """A 0-3 resistance score, generalised via drug-class annotation.

    0 = neither ESBL nor carbapenemase; 1 = ESBL only; 2 = carbapenemase;
    3 = carbapenemase plus colistin resistance.

    Intrinsic and AmpC-type beta-lactamases are excluded from the ESBL test, and
    gene names are consulted when a database supplies no curated subclass, so the
    score does not depend on which databases were screened.
    """
    beta_lactam = [h for h in hits if h.element_type == "AMR"
                   and ("BETA-LACTAM" in (h.drug_class or "").upper()
                        or _family_of(h).startswith("bla"))
                   # A porin is catalogued under a carbapenem subclass because
                   # losing it raises the carbapenem MIC, but ompK35 and ompK36
                   # are not beta-lactamases and their absence is not the
                   # presence of a carbapenemase. Counting them scored 95
                   # genomes as carbapenemase producers that carry none.
                   and not _in_family(_family_of(h), _PORIN_GENES)]
    has_carb = any("CARBAPENEM" in (h.subclass or "").upper() for h in beta_lactam) or \
        any(hint in _family_of(h) for h in beta_lactam for hint in _CARBAPENEMASE_HINTS)

    def is_esbl(hit: Hit) -> bool:
        name = _family_of(hit)
        allele = _strip_bla(name)
        if known_esbl:
            # Per-allele annotation, which is the only thing that separates
            # blaSHV-12 from blaSHV-28.
            return allele in known_esbl
        # No protein metadata installed: fall back to family-level annotation.
        # Coarser, since a family that mixes spectra can only be decided by the
        # allele, but still far better than reading the drug subclass, which
        # files blaOXA-1 and blaCTX-M-15 alike under CEPHALOSPORIN.
        if _in_family(name, _NOT_ESBL_FAMILIES):
            return False
        if _in_family(name, _ESBL_FAMILIES):
            return True
        return any(allele == hint for hint in _ESBL_HINTS)

    has_esbl = any(is_esbl(h) for h in beta_lactam)
    has_col = _has_class(hits, drug_class="COLISTIN", subclass="COLISTIN", gene_prefix="mcr")
    if has_carb and has_col:
        score = 3
    elif has_carb:
        score = 2
    elif has_esbl:
        score = 1
    else:
        score = 0
    return score, {"esbl": has_esbl, "carbapenemase": has_carb, "colistin": has_col}


def virulence_score(species: SpeciesCall,
                    typing: list[TypingResult]) -> tuple[int | None, str]:
    """Species-aware virulence score from the lineage typing results."""
    present = {t.scheme: t for t in typing}
    locus_present: set[str] = set()
    for module, info in MODULE_INFO.items():
        label = info.get("label")
        result = present.get(label)
        if result is not None and result.call not in ("-", ""):
            locus_present.add(info.get("locus", label))
    # Only genuine virulence loci count; MLST, serotype and wzi are typing
    # schemes, and including them would score an ordinary isolate for having a
    # sequence type.
    locus_present &= VIRULENCE_LOCI
    rules = VIRULENCE_RULES.get(species.genus)
    if rules is None:
        # HYDRA-WIN PATCH 9: VIRULENCE_LOCI is Kleborate's set of siderophore
        # loci and VIRULENCE_RULES covers only Klebsiella and Escherichia, so
        # for any other genus this counted how many Klebsiella loci a
        # non-Klebsiella isolate had. A Salmonella scored 0, printed in the
        # Summary directly above "Virulence genes: 218" - an asserted negative
        # with a number on it, which a reader takes to mean avirulent. Say the
        # score does not apply instead of answering a question nobody asked of
        # this species. Where one of the loci really is reported the count
        # still stands, because then it is evidence about this isolate.
        if not locus_present:
            return None, "not scored: no published score for this species"
        return min(len(locus_present), 5), "virulence loci detected"
    for score, required, forbidden in rules:
        if all(locus in locus_present for locus in required) and \
           not any(locus in locus_present for locus in forbidden):
            return score, f"{species.genus} rule"
    return 0, f"{species.genus} rule"
