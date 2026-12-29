"""Which last-line antibiotics a genome's markers bear on.

Two different things are worth shouting about, and they are not the same thing:

* **Reserve threatened** - a marker against a WHO AWaRe *Reserve* antibiotic.
  The drug you would escalate **to** may not work.
* **Escalation forced** - MRSA, VRE, a carbapenemase. These are not resistance
  to a Reserve agent; they are why the patient is on one. WHO's Reserve list
  holds neither methicillin nor vancomycin, so a strict reading of AWaRe would
  pass over an MRSA in silence.

The agent list is anchored on the WHO AWaRe Reserve group
(https://aware.essentialmeds.org/list), restricted to the agents the shipped
catalogue can actually evidence.

**Why the determinants are listed by hand.** The obvious rule - "the gene's
subclass names the agent" - fails in both directions against the real
catalogue:

* ``optrA`` is labelled ``FLORFENICOL/OXAZOLIDINONE``. It never names
  linezolid, so one of the determinants that matters most would be missed.
* ``blaSHV-12`` is labelled ``CEFIDEROCOL/CEPHALOSPORIN``. It is an everyday
  ESBL, so every SHV-12 *Klebsiella* would raise a cefiderocol alert.

So acquired genes are matched against an explicit list, per agent. It is
curated, and :func:`unclassified` keeps it honest: it reports any gene in the
installed catalogue that carries one of these agents' tokens and that the table
does not account for, so a database update announces itself instead of quietly
widening or narrowing what we flag.

**Point mutations are matched differently, on purpose.** The mutation
catalogue annotates each mutation individually, so the hit itself carries the
agent. Matching the *protein* name instead would make every rifampicin
``rpoB`` mutation a daptomycin finding, because ``rpoB`` carries both.

Nothing here says "resistant". A flag reports a marker found in an assembly.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Iterable, Sequence

from hydra_amr.records import Hit, SampleResult

from .calls import is_contig_end

#: A flag that rests on an acquired gene.
FLAG = "flag"
#: A flag that rests on a point mutation or a loss of function: it needs confirming.
CHECK = "check"
#: Nothing found, and the evidence for this agent does apply to this species.
CLEAR = "clear"
#: The acquired genes were looked for and not found, but the agent also rests on
#: point mutations and the catalogue holds none for this species. "Clear" would
#: claim more than was tested.
GENES_ONLY = "genes only"
#: The evidence for this agent was never applied to this species, so "nothing
#: found" would be an assertion we cannot make. See :func:`flags`.
NOT_ASSESSED = "not assessed"


@dataclass(frozen=True)
class Agent:
    """One antibiotic, or a group of antibiotics that share their determinants."""

    name: str
    #: "reserve" (the agent itself is threatened) or "escalation" (this is why a
    #: Reserve agent is needed).
    kind: str
    #: What the agent is, in one line, for the cell note.
    about: str
    #: Full-match regexes on an acquired gene's name. A match is a FLAG.
    genes: tuple[str, ...] = ()
    #: Class/subclass tokens. A *point mutation* carrying one is a CHECK.
    tokens: tuple[str, ...] = ()
    #: Class/subclass tokens read off an *acquired gene's own* label: a gene
    #: carrying one is a FLAG. For a family too large and too fast-moving to list
    #: by name, where the catalogue's own subclass is the better discriminator.
    gene_tokens: tuple[str, ...] = ()
    #: Fragments of a species name the agent is used against. Outside these the
    #: column is clear: "genes only" under Daptomycin for an E. coli would be a
    #: sentence about a drug nobody would give it, on every report.
    applies_to: tuple[str, ...] = ()
    #: AMRFinderPlus taxgroups the mutation evidence exists for. Only consulted
    #: for an agent with no genes of its own, which is where a blank cell would
    #: otherwise assert a negative nobody tested.
    taxgroups: tuple[str, ...] = ()


@dataclass(frozen=True)
class Flag:
    """What one agent's column says about one genome."""

    agent: str
    kind: str
    level: str
    determinant: str = ""
    why: str = ""


# The mutation taxgroups below are read from AMRProt-mutation.tsv as shipped;
# test_reserve_guards.py checks them against the installed catalogue.
#: The organisms each group of agents is used against, for Agent.applies_to.
_GRAM_POSITIVE = ("Staphylococcus", "Enterococcus", "Streptococcus", "Listeria",
                  "Clostridi", "Corynebacterium", "Bacillus")
_ENTEROBACTERALES = ("Escherichia", "Klebsiella", "Enterobacter", "Citrobacter",
                     "Serratia", "Proteus", "Providencia", "Morganella", "Salmonella",
                     "Shigella", "Raoultella", "Hafnia", "Edwardsiella", "Yersinia")
_GRAM_NEGATIVE = _ENTEROBACTERALES + ("Pseudomonas", "Acinetobacter", "Stenotrophomonas",
                                      "Burkholderia", "Achromobacter", "Haemophilus",
                                      "Neisseria", "Moraxella", "Vibrio", "Campylobacter",
                                      "Aeromonas")

_CEFIDEROCOL_TAXGROUPS = ("Acinetobacter_baumannii", "Escherichia",
                          "Klebsiella_pneumoniae", "Pseudomonas_aeruginosa")
_AVIBACTAM_TAXGROUPS = ("Enterobacter_cloacae", "Escherichia", "Klebsiella_pneumoniae",
                        "Pseudomonas_aeruginosa")
#: The boronates hold mutations for two taxgroups, not the avibactam four.
_BORONATE_TAXGROUPS = ("Klebsiella_pneumoniae", "Pseudomonas_aeruginosa")
_COLISTIN_TAXGROUPS = ("Acinetobacter_baumannii", "Escherichia", "Klebsiella_pneumoniae",
                       "Pseudomonas_aeruginosa", "Salmonella")
_TIGECYCLINE_TAXGROUPS = ("Acinetobacter_baumannii", "Enterococcus_faecalis",
                          "Enterococcus_faecium", "Escherichia", "Klebsiella_pneumoniae",
                          "Staphylococcus_aureus")

AGENTS: tuple[Agent, ...] = (
    # ---- why a Reserve agent is needed in the first place -------------------
    Agent("MRSA", "escalation",
          "methicillin resistance (PBP2a gene family): beta-lactam agents are not "
          "expected to be active. Confirm by cefoxitin screen or a PBP2a test",
          genes=(r"mec[ABCD]\d?",)),
    Agent("VRE", "escalation",
          "acquired vancomycin resistance, which leaves linezolid and daptomycin "
          "as the usual next step. vanC, intrinsic to E. gallinarum and "
          "E. casseliflavus, is deliberately not counted",
          genes=(r"van[ABDEGLMN]",)),
    # Read from the gene's own subclass, not from a list of family names. The
    # catalogue holds 1,758 carbapenem-hydrolysing proteins across some forty
    # families, and a hand-written list of numbered families caught blaOXA-245
    # by accident while missing blaOXA-72 -- the second commonest Acinetobacter
    # carbapenemase in the world -- and every GES carbapenemase. The subclass
    # discriminates cleanly: no ESBL and no AmpC carries it.
    Agent("Carbapenemase", "escalation",
          "a carbapenem-hydrolysing enzyme, which is what puts an isolate on "
          "ceftazidime-avibactam, meropenem-vaborbactam or cefiderocol. In "
          "Acinetobacter the species' own oxacillinase (the OXA-51, OXA-213 and "
          "OXA-134 families) carries this same label, and whether it confers "
          "resistance depends on the insertion sequence upstream of it; the "
          "shipped catalogue holds no field that separates those from an "
          "acquired enzyme. Porin loss raises the carbapenem MIC but is not a "
          "carbapenemase and is not counted",
          gene_tokens=("CARBAPENEM",)),

    # ---- the Reserve agents themselves --------------------------------------
    Agent("Linezolid (tedizolid)", "reserve",
          "WHO AWaRe Reserve. cfr, optrA and poxtA are acquired; rplC, rplD and "
          "rplV are ribosomal mutations",
          genes=(r"cfr", r"cfr\(\w\)", r"cfr-\w+", r"optrA", r"poxtA\d*(-\w+)?"),
          tokens=("LINEZOLID", "TEDIZOLID", "OXAZOLIDINONE"),
          applies_to=_GRAM_POSITIVE,
          taxgroups=("Enterococcus_faecium", "Staphylococcus_aureus",
                     "Streptococcus_pneumoniae")),
    Agent("Daptomycin", "reserve",
          "WHO AWaRe Reserve. Mostly mutational: mprF, walK, cls, liaFSR. Not "
          "every variant of these means non-susceptibility, so they are a check",
          genes=(r"drc[ABRS]",),
          tokens=("DAPTOMYCIN", "LIPOPEPTIDE"),
          applies_to=_GRAM_POSITIVE,
          taxgroups=("Enterococcus_faecalis", "Enterococcus_faecium",
                     "Staphylococcus_aureus", "Streptococcus_pneumoniae")),
    Agent("Colistin (polymyxin B)", "reserve",
          "WHO AWaRe Reserve. mcr is the acquired, transferable determinant; "
          "mgrB, pmrAB and phoPQ changes are the commoner chromosomal route",
          genes=(r"mcr-[\d.]+(_set)?",),
          tokens=("COLISTIN", "POLYMYXIN"),
          applies_to=_GRAM_NEGATIVE,
          taxgroups=_COLISTIN_TAXGROUPS),
    Agent("Tigecycline (eravacycline, omadacycline)", "reserve",
          "WHO AWaRe Reserve. tet(X3) onwards and tmexCD-toprJ are the acquired "
          "determinants. The chromosomal efflux pumps mepA and oqxAB carry the "
          "same catalogue label and are deliberately not counted",
          genes=(r"tet\(X[3-9]\)", r"tet\(X\d\d\)", r"tmex[CD]\d", r"toprJ\d"),
          tokens=("TIGECYCLINE",),
          taxgroups=_TIGECYCLINE_TAXGROUPS),
    Agent("Ceftazidime-avibactam (aztreonam-avibactam)", "reserve",
          "WHO AWaRe Reserve. The KPC variants listed here are the ones that "
          "restore ceftazidime-avibactam resistance, often while making the "
          "isolate look carbapenem-susceptible again",
          genes=(r"blaKPC-(21|27|31|35|62|160)", r"blaGES-55", r"blaCMY-219"),
          tokens=("AVIBACTAM",),
          applies_to=_ENTEROBACTERALES + ("Pseudomonas",),
          taxgroups=_AVIBACTAM_TAXGROUPS),
    Agent("Meropenem-vaborbactam (imipenem-relebactam)", "reserve",
          "WHO AWaRe Reserve. The newer boronate inhibitors; metallo-enzymes "
          "defeat them, and the catalogue marks the enzymes and mutations that do too",
          genes=(r"blaCMY-185", r"blaVEB-9"),
          gene_tokens=("VABORBACTAM", "TANIBORBACTAM", "XERUBORBACTAM"),
          tokens=("VABORBACTAM", "TANIBORBACTAM", "XERUBORBACTAM"),
          applies_to=_ENTEROBACTERALES + ("Pseudomonas",),
          taxgroups=_BORONATE_TAXGROUPS),
    Agent("Cefiderocol", "reserve",
          "WHO AWaRe Reserve. Loss of the cirA/piuA iron transporters is the "
          "route that matters, so this rests on mutations rather than genes",
          tokens=("CEFIDEROCOL",),
          applies_to=_GRAM_NEGATIVE,
          taxgroups=_CEFIDEROCOL_TAXGROUPS),
    Agent("Plazomicin", "reserve",
          "WHO AWaRe Reserve. The 16S methyltransferases (armA, rmtB and kin) "
          "confer high-level resistance to aminoglycosides, including plazomicin. "
          "Confirm by susceptibility testing",
          genes=(r"aac\(2'\)-Ia", r"aph\(2''\)-IVa", r"grdA", r"armA", r"rmt[A-H]\d*"),
          tokens=("PLAZOMICIN",)),
    Agent("Quinupristin-dalfopristin", "reserve",
          "WHO AWaRe Reserve. The combination needs streptogramin A resistance - "
          "vat, vga, cfr. erm alone gives streptogramin B only and is far too "
          "common to raise a flag",
          genes=(r"vat\(\w\)", r"vga\(\w\)(-\w+)?", r"cfr", r"cfr\(\w\)"),
          tokens=("STREPTOGRAMIN A",)),
    Agent("Lefamulin", "reserve",
          "WHO AWaRe Reserve. The pleuromutilin determinants cfr, lsa and vga",
          genes=(r"cfr", r"cfr\(\w\)", r"lsa\(\w\)", r"vga\(\w\)(-\w+)?"),
          tokens=("PLEUROMUTILIN",),
          applies_to=_GRAM_POSITIVE,
          taxgroups=("Enterococcus_faecium",)),
    Agent("Fosfomycin (IV)", "reserve",
          "WHO AWaRe Reserve. The plasmid-borne fosA variants. Bare fosA is "
          "chromosomal in Klebsiella and Enterobacter, and fosB in the "
          "staphylococci; neither is counted. The target and transporter "
          "mutations (murA, ptsI, uhpT, glpT) are on the mutation sheets and "
          "not here: murA_G257D is in every USA300 and ptsI_V25I in reference "
          "ST131, so a cell that fired on them would fire on ordinary isolates",
          genes=(r"fosA\d+(\.\d+)?(_fam)?", r"fosC2", r"fosL\d")),
    Agent("Ceftaroline (ceftobiprole)", "reserve",
          "WHO AWaRe Reserve. The mecA variant whose PBP2a binds ceftaroline "
          "poorly. The catalogue reports it under the symbol mecA, so this reads "
          "the call's own subclass: the gene name mecA-ceftar never reaches a "
          "report",
          gene_tokens=("CEFTAROLINE",)),
)

#: Determinants that belong to a species' own chromosome, so finding one says
#: nothing about this isolate. Keyed by a full-match regex on the gene name,
#: valued by fragments of the species name it is intrinsic to.
#:
#: The gene lists above already leave most of these out - this is the second
#: line of defence, and it is what protects the flags if a list above is ever
#: widened. ``fosA`` is here and ``fosA3`` is not: the match is exact, and
#: fosA3 arrived on a plasmid.
INTRINSIC_TO: dict[str, tuple[str, ...]] = {
    r"fosA": ("Klebsiella", "Enterobacter", "Serratia", "Pseudomonas"),
    r"fosB": ("Staphylococcus", "Bacillus", "Listeria"),
    r"mepA": ("Staphylococcus",),
    r"oqx[AB]\d*": ("Klebsiella",),
    r"vanC\d?(/\d)?": ("Enterococcus gallinarum", "Enterococcus casseliflavus"),
    r"eat\(A\)": ("Enterococcus faecalis",),
    r"blaPDC-\d+": ("Pseudomonas",),
    r"icr-Mo": ("Moraxella",),
    r"alm[EFG]": ("Vibrio",),
    r"vanG\w*": ("Clostridioides",),
    # lsa(A) is a lefamulin determinant AND the chromosomal gene every
    # E. faecalis carries: the one entry here that the gene lists above cannot
    # express, because the gene is genuinely acquired in other species.
    r"lsa\(A\)": ("Enterococcus faecalis",),
}

#: The tokens whose catalogue genes the table has to account for. CARBAPENEM is
#: deliberately absent: it tags 1,758 reference proteins, nearly all of them
#: beta-lactamases that are not carbapenemases, and the escalation list above
#: names the enzymes that are.
DRIFT_TOKENS: tuple[str, ...] = (
    "LINEZOLID", "TEDIZOLID", "OXAZOLIDINONE", "DAPTOMYCIN", "LIPOPEPTIDE",
    "COLISTIN", "TIGECYCLINE", "AVIBACTAM", "VABORBACTAM", "TANIBORBACTAM",
    "XERUBORBACTAM", "CEFIDEROCOL", "PLAZOMICIN", "STREPTOGRAMIN A",
    "PLEUROMUTILIN", "METHICILLIN", "VANCOMYCIN", "FOSFOMYCIN",
)

#: Genes that carry one of DRIFT_TOKENS, are not intrinsic to one species, and
#: still must not raise a flag on their own. Each needs its reason.
NOT_ON_THEIR_OWN: dict[str, str] = {
    r"blaSHV-\d+": "a common ESBL family; its CEFIDEROCOL label covers rare variants only",
    r"blaOXA-15": "a narrow-spectrum oxacillinase, labelled CEFIDEROCOL for rare variants",
    r"erm\(\w+\)": "streptogramin B only; the combination needs an A determinant",
    r"tet\(X[12]?\)": "the original tet(X) does not reach tigecycline",
    # Every van gene whose letter is not one of the acquired ligases above: the
    # accessory and regulatory genes of the clusters (vanH, vanS, vanR, vanX,
    # vanY, vanZ...), the suffixed copies of glycopeptide-producing and
    # environmental organisms (vanA-Pa, vanH-Sc, vanXY-c2/3), and the ligases of
    # those organisms (vanF of Paenibacillus, vanI, vanO, vanP). A new acquired
    # ligase belongs in the VRE list, not here.
    r"van(?![ABDEGLMN]$)[A-Za-z]+[\w./-]*":
        "accessory, regulatory or producer-organism genes of a van cluster; the "
        "acquired ligase (vanA, vanB and kin) is the call",
    r"mecI_of_mec[AC]|mecR1":
        "the mec operon's sensor and repressor; mecA or mecC is the call",
    # ABC-F ribosomal protection proteins. Each is intrinsic to its own genus, and
    # between them they cover Brachyspira, Bacillus, Clostridium, Enterococcus and
    # the coagulase-negative staphylococci. vga, lsa and cfr are the acquired ones.
    r"eat\(\w\)|sal\(\w\)|vmlR|cplR|taeA|tva\(\w\)|nms|lmrC_abcf":
        "an intrinsic ABC-F ribosomal protection protein of its host genus",
    r"abaF|fom[AB]|fos-\w+|fos[A-Z]_\w+"
    r"|fos(A|B[-\w]*|C|D|E|F|G|H|I|K|LL|M\d|S|U\d|X\w*|Y|Z|_related)":
        "chromosomal or environmental fosfomycin genes, not the plasmid fosA variants",
    r"mgrB|pmr[ABCDE]|pho[PQ]|crrB|eptB|arnT|basR|basS|qse[BC]_rel":
        "regulators read through their point mutations, not their presence",
}


def _matches(patterns: Iterable[str], name: str) -> bool:
    return any(re.fullmatch(pattern, name, re.IGNORECASE) for pattern in patterns)


def is_mutation(hit: Hit) -> bool:
    """Whether *hit* is a point mutation or a loss of function rather than a gene."""
    return hit.mutation is not None or hit.method.upper().startswith("POINT")


def intrinsic_to(gene: str, species: str) -> bool:
    """Whether *gene* is part of *species*' own chromosome.

    With no species call there is nothing to be intrinsic to, so a marker stands.
    """
    if not species or species == "unknown":
        return False
    for pattern, species_fragments in INTRINSIC_TO.items():
        if re.fullmatch(pattern, gene, re.IGNORECASE):
            return any(fragment.lower() in species.lower() for fragment in species_fragments)
    return False


def _label(drug_class: str, subclass: str) -> str:
    """Class and subclass as one string to search.

    Joined by a bar, not a space: "MACROLIDE/STREPTOGRAMIN" and
    "AZITHROMYCIN/..." put together with a space contain "STREPTOGRAMIN A",
    which would make every msr(D) a quinupristin-dalfopristin finding.
    """
    return f"{drug_class or ''}|{subclass or ''}".upper()


def carries(drug_class: str, subclass: str, tokens: Sequence[str]) -> bool:
    """Whether a catalogue label names one of *tokens* as the antibiotic resisted.

    The label is a set of names separated by slashes and bars, and a token
    matches a name outright or as the second half of a combination: AVIBACTAM
    matches "CEFTAZIDIME-AVIBACTAM", because that is avibactam resistance.
    It does not match the first half -- "CEFTAROLINE-AVIBACTAM" is a word about
    avibactam, not about the anti-MRSA cephalosporin that heads it.
    """
    for part in re.split(r"[/|]", _label(drug_class, subclass)):
        part = part.strip()
        if any(part == token or part.endswith("-" + token) for token in tokens):
            return True
    return False


def _carries(hit: Hit, tokens: Sequence[str]) -> bool:
    return carries(hit.drug_class, hit.subclass, tokens)


def _elsewhere(agent: Agent, species: str) -> bool:
    """Whether *species* is outside the organisms *agent* is used against.

    Then the column is clear and says nothing: there is no silent negative in
    declining to comment on daptomycin for an E. coli. An unidentified genome is
    never "elsewhere" -- with no species there is nothing to rule the agent out.
    """
    if not agent.applies_to or not species or species == "unknown":
        return False
    return not any(fragment.lower() in species.lower() for fragment in agent.applies_to)


def flags(result: SampleResult, counted: Sequence[Hit] = ()) -> list[Flag]:
    """One :class:`Flag` per agent, in :data:`AGENTS` order.

    *counted* is the calls that passed the confident-call bar - see
    ``hydra_win.excel.counted_hits``. Judging the raw hits instead would let a
    fragment of a gene raise an alert.
    """
    species = (result.species.name if result.species else "") or ""
    organism = (result.species.organism if result.species else None) or ""
    out: list[Flag] = []
    for agent in AGENTS:
        gene_hit = mutation_hit = None
        for hit in counted:
            # A gene running off the end of a contig is not a finding: the rest of
            # the workbook strikes such a call through and says loss of function
            # was not assessed. A red cell naming the change would say otherwise,
            # on nothing but assembly quality.
            if intrinsic_to(hit.gene, species) or is_contig_end(hit):
                continue
            if is_mutation(hit):
                if agent.tokens and _carries(hit, agent.tokens) and mutation_hit is None:
                    mutation_hit = hit
            elif gene_hit is None and ((agent.genes and _matches(agent.genes, hit.gene))
                                       or (agent.gene_tokens
                                           and _carries(hit, agent.gene_tokens))):
                gene_hit = hit
        if gene_hit is not None:
            out.append(Flag(agent.name, agent.kind, FLAG, gene_hit.gene,
                            f"marker found: {gene_hit.gene}. {agent.about}."))
        elif mutation_hit is not None:
            name = (mutation_hit.mutation.symbol if mutation_hit.mutation
                    else mutation_hit.gene) or mutation_hit.gene
            out.append(Flag(agent.name, agent.kind, CHECK, name,
                            f"marker found, to confirm: {name}. {agent.about}."))
        elif agent.taxgroups and organism not in agent.taxgroups and not _elsewhere(
                agent, species):
            short = agent.name.split(" (")[0]
            where = (f"the point-mutation data for {short} covers "
                     f"{', '.join(agent.taxgroups)}, and this genome was called "
                     f"{species or 'unidentified'}")
            if agent.genes or agent.gene_tokens:
                out.append(Flag(agent.name, agent.kind, GENES_ONLY, "",
                                f"genes only: the acquired determinants were looked for and "
                                f"not found, but {where}. Not a clear result."))
            else:
                out.append(Flag(agent.name, agent.kind, NOT_ASSESSED, "",
                                f"not assessed: {where}. A blank here would not mean 'none'."))
        else:
            out.append(Flag(agent.name, agent.kind, CLEAR, "", ""))
    return out


def fired(result: SampleResult, counted: Sequence[Hit] = ()) -> list[Flag]:
    """Only the flags that have something to say."""
    return [f for f in flags(result, counted) if f.level in (FLAG, CHECK)]


def unclassified(rows: Iterable[tuple[str, str, str]]) -> list[str]:
    """Catalogue genes bearing a Reserve token that the table does not account for.

    *rows* are ``(gene, class, subclass)`` from the installed catalogue. A gene is
    accounted for when some agent lists it, or :data:`INTRINSIC_TO` or
    :data:`NOT_ON_THEIR_OWN` names it. Anything else is a gene a database update
    added under a Reserve agent's label while nobody was looking.
    """
    known = [pattern for agent in AGENTS for pattern in agent.genes]
    seen: dict[str, None] = {}
    for gene, drug_class, subclass in rows:
        label = _label(drug_class, subclass)
        if not any(token in label for token in DRIFT_TOKENS):
            continue
        # A gene the catalogue's own subclass classifies needs no name in a list.
        if any(agent.gene_tokens and carries(drug_class, subclass, agent.gene_tokens)
               for agent in AGENTS):
            continue
        if _matches(known, gene) or _matches(INTRINSIC_TO, gene) \
                or _matches(NOT_ON_THEIR_OWN, gene):
            continue
        seen.setdefault(gene, None)
    return sorted(seen)
