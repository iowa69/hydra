"""Guards on the Reserve table: the curated lists against the installed catalogue.

The table in ``hydra_win.reserve`` is curated by hand, which is the only way to
get ``optrA`` in and ``blaSHV-12`` out. The cost of curating is that a database
update can add a determinant the table has never heard of, and nothing would say
so. These tests are what says so.
"""

from __future__ import annotations

import csv
from pathlib import Path

import pytest

from hydra_amr.records import Hit, SampleResult, SpeciesCall
from hydra_win import reserve

CATALOGUE = Path.home() / ".local/share/hydra-win/db/prot/protein/meta.tsv"


def _catalogue_rows() -> list[tuple[str, str, str]]:
    """``(gene, class, subclass)`` for every AMR reference protein installed."""
    with CATALOGUE.open(encoding="utf-8", newline="") as handle:
        return [(row["gene"], row.get("class", ""), row.get("subclass", ""))
                for row in csv.DictReader(handle, delimiter="\t")
                if row.get("element_type") == "AMR"]


def _result_for(species, organism=None):
    result = SampleResult(sample="g")
    result.species = SpeciesCall(name=species, genus=species.split()[0], organism=organism)
    return result


def _hits_for(genes, subclass=""):
    """Gene calls carrying the subclass the catalogue gives them, which is what
    the escalation flag reads."""
    return [Hit(sample="g", database="ncbi", gene=gene, element_type="AMR",
                drug_class="BETA-LACTAM", subclass=subclass,
                identity_pct=100.0, coverage_pct=100.0) for gene in genes]


def _fired_for(genes, species, organism=None, subclass=""):
    return {(flag.agent, flag.level) for flag in
            reserve.fired(_result_for(species, organism), _hits_for(genes, subclass))}


def test_a_fixture_carrying_the_reserve_genes_raises_them():
    got = _fired_for(["cfr", "optrA", "vanA", "mcr-1.1"], "Enterococcus faecium",
                     "Enterococcus_faecium")
    assert {agent for agent, _level in got} >= {"Linezolid (tedizolid)", "VRE",
                                                "Colistin (polymyxin B)"}


def test_the_everyday_genes_of_the_three_reference_genomes_raise_nothing():
    """The expectation table of the design doc, as a unit test: what each reference
    genome's ordinary content must NOT raise. tools/ci.py runs the real thing."""
    assert _fired_for(["fosA", "oqxA", "oqxB", "blaSHV-11"], "Klebsiella pneumoniae",
                      "Klebsiella_pneumoniae") == set()
    assert _fired_for(["blaCTX-M-15", "blaTEM-1", "mdf(A)"], "Escherichia coli",
                      "Escherichia") == set()
    assert _fired_for(["fosB", "mepA", "blaZ", "erm(C)", "tet(38)"], "Staphylococcus aureus",
                      "Staphylococcus_aureus") == set()


@pytest.mark.skipif(not CATALOGUE.exists(), reason="no installed catalogue")
def test_no_catalogue_gene_bearing_a_reserve_token_is_unclassified():
    """Every reference protein labelled with one of the Reserve agents' antibiotics
    is either a determinant some agent lists, or named as one that must not fire.

    A database update that adds a new determinant fails here. Add it to the agent
    that owns it, or to NOT_ON_THEIR_OWN with its reason -- never by widening
    DRIFT_TOKENS.
    """
    assert reserve.unclassified(_catalogue_rows()) == []


# ---------------------------------------------------------------- the carbapenemases
def _carbapenem_genes() -> list[str]:
    return sorted({gene for gene, _cls, subclass in _catalogue_rows()
                   if "CARBAPENEM" in (subclass or "").upper()})


@pytest.mark.skipif(not CATALOGUE.exists(), reason="no installed catalogue")
def test_every_carbapenemase_in_the_catalogue_raises_the_escalation_flag():
    """The column a reader is told to read first must not be blank for an
    OXA-72 Acinetobacter or a GES-5 Klebsiella. Matching families by numbered
    prefix caught blaOXA-245 by luck and missed blaOXA-204."""
    missed = [gene for gene in _carbapenem_genes()
              if ("Carbapenemase", "flag") not in
              _fired_for([gene], "Klebsiella pneumoniae", "Klebsiella_pneumoniae",
                         subclass="CARBAPENEM")]
    assert missed == []


@pytest.mark.skipif(not CATALOGUE.exists(), reason="no installed catalogue")
def test_a_beta_lactamase_that_is_not_a_carbapenemase_raises_nothing():
    """The subclass is the discriminator, so check it discriminates: the ESBLs
    and the AmpCs must stay out of the escalation column."""
    rows = {gene: subclass for gene, _cls, subclass in _catalogue_rows()}
    for gene in ("blaTEM-1", "blaCTX-M-15", "blaSHV-12", "blaOXA-1", "blaCMY-2"):
        # A missing gene would pass vacuously: the catalogue must hold it.
        assert gene in rows, f"{gene} is no longer in the catalogue"
        assert "CARBAPENEM" not in rows[gene].upper(), gene
        assert _fired_for([gene], "Klebsiella pneumoniae", "Klebsiella_pneumoniae",
                          subclass=rows[gene]) == set()


@pytest.mark.parametrize("gene", ["blaOXA-72", "blaGES-5", "blaGES-24", "blaOXA-162",
                                  "blaOXA-204", "blaOXA-370", "blaBIC-1", "blaDIM-1",
                                  "blaTMB-1", "blaSMB-1", "blaFIM-1", "blaAIM-1"])
def test_the_carbapenemases_the_numbered_list_used_to_miss(gene):
    assert ("Carbapenemase", "flag") in _fired_for(
        [gene], "Klebsiella pneumoniae", "Klebsiella_pneumoniae", subclass="CARBAPENEM")


@pytest.mark.parametrize("gene", ["blaOXA-51", "blaOXA-66", "blaOXA-248", "blaOXA-400"])
def test_the_intrinsic_oxacillinase_of_acinetobacter_says_what_it_is(gene):
    """Every A. baumannii carries one, and the catalogue gives it the same
    CARBAPENEM subclass as an acquired enzyme. There is no field in the shipped
    data that separates them, so the flag stands and the note says so rather
    than the column pretending to a distinction it cannot make."""
    flags = [f for f in reserve.flags(_result_for("Acinetobacter baumannii",
                                                  "Acinetobacter_baumannii"),
                                      _hits_for([gene], "CARBAPENEM"))
              if f.agent == "Carbapenemase"]
    assert flags[0].level == "flag"
    assert "Acinetobacter" in flags[0].why


@pytest.mark.parametrize("gene", ["blaOXA-23", "blaOXA-24", "blaOXA-58", "blaOXA-143",
                                  "blaNDM-1", "blaGES-14"])
def test_an_acquired_carbapenemase_in_acinetobacter_still_fires(gene):
    assert ("Carbapenemase", "flag") in _fired_for(
        [gene], "Acinetobacter baumannii", "Acinetobacter_baumannii", subclass="CARBAPENEM")


@pytest.mark.skipif(not CATALOGUE.exists(), reason="no installed catalogue")
def test_the_declared_taxgroups_are_the_ones_the_catalogue_holds():
    """reserve.py says this test exists, so it had better. _BLI_TAXGROUPS named
    Escherichia and Enterobacter_cloacae for the boronates, which hold mutations
    for neither, and four agents declared none at all."""
    with (CATALOGUE.parent / "AMRProt-mutation.tsv").open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    key = next(iter(rows[0]))
    for agent in reserve.AGENTS:
        if not agent.tokens:
            continue
        actual = tuple(sorted({row[key] for row in rows
                               if reserve.carries(row.get("class", ""), row.get("subclass", ""),
                                                  agent.tokens)}))
        assert tuple(sorted(agent.taxgroups)) == actual, agent.name
