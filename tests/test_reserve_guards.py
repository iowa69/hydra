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


def _fired_for(genes, species, organism=None):
    result = SampleResult(sample="g")
    result.species = SpeciesCall(name=species, genus=species.split()[0], organism=organism)
    hits = [Hit(sample="g", database="ncbi", gene=gene, element_type="AMR",
                identity_pct=100.0, coverage_pct=100.0) for gene in genes]
    return {(flag.agent, flag.level) for flag in reserve.fired(result, hits)}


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
