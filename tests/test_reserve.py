"""The WHO AWaRe Reserve flags: which markers raise one, and which must not.

The tests that matter most here are the negative ones. A flag that fires on an
ordinary isolate of that species stops being read, so every chromosomal gene
the three reference genomes carry has a test saying it raises nothing.
"""

from __future__ import annotations

import pytest

from hydra_amr.records import Hit, MutationDetail, SampleResult, SpeciesCall
from hydra_win import reserve


def _gene(name, **kw):
    """An acquired gene call. Pass ``subclass`` where the agent reads it: the
    escalation column for carbapenemases is driven by the catalogue's subclass,
    because forty families cannot be listed by name without missing some."""
    return Hit(sample="g", database="ncbi", gene=name, element_type="AMR",
               identity_pct=100.0, coverage_pct=100.0, **kw)


def _mut(protein, change, drug_class="", subclass=""):
    """A point call, carrying the class and subclass the catalogue gives that mutation."""
    return Hit(sample="g", database="protein", gene=protein, element_type="AMR",
               method="POINTX", resolution="POINT", identity_pct=99.8, coverage_pct=100.0,
               drug_class=drug_class, subclass=subclass,
               mutation=MutationDetail(symbol=f"{protein}_{change}", protein_change=change,
                                       call_type="substitution"))


def _result(species, organism=None):
    out = SampleResult(sample="g")
    out.species = SpeciesCall(name=species, genus=species.split()[0], organism=organism)
    return out


def _fired(flags):
    return {(f.agent, f.level) for f in flags if f.level in ("flag", "check")}


def _levels(flags):
    return {f.agent: f.level for f in flags}


# ---------------------------------------------------------------- it stays quiet
@pytest.mark.parametrize("gene, species", [
    ("fosA", "Klebsiella pneumoniae"),          # chromosomal in KpSC
    ("fosB", "Staphylococcus aureus"),          # chromosomal in staphylococci
    ("mepA", "Staphylococcus aureus"),          # subclass TIGECYCLINE, chromosomal efflux
    ("oqxA", "Klebsiella pneumoniae"),
    ("oqxB", "Klebsiella pneumoniae"),
    ("blaSHV-12", "Klebsiella pneumoniae"),     # subclass CEFIDEROCOL, everyday ESBL
    ("blaPDC-219", "Pseudomonas aeruginosa"),   # the intrinsic AmpC
    ("erm(C)", "Staphylococcus aureus"),        # streptogramin B only, not the combination
    ("tet(X2)", "Acinetobacter baumannii"),     # not a tigecycline determinant
])
def test_an_ordinary_gene_of_that_species_raises_nothing(gene, species):
    assert _fired(reserve.flags(_result(species), [_gene(gene)])) == set()


def test_a_rifampicin_rpoB_mutation_is_not_a_daptomycin_finding():
    """rpoB carries daptomycin mutations and rifampicin ones. Matching the protein
    name would make every rifampicin-resistant S. aureus a daptomycin finding."""
    hit = _mut("rpoB", "H481Y", drug_class="RIFAMYCIN", subclass="RIFAMPIN")
    flags = reserve.flags(_result("Staphylococcus aureus", "Staphylococcus_aureus"), [hit])
    assert ("Daptomycin", "check") not in _fired(flags)


def test_porin_loss_is_not_a_carbapenemase():
    hit = _mut("ompK36", "G134AfsTer11", drug_class="CARBAPENEM", subclass="CARBAPENEM")
    flags = reserve.flags(_result("Klebsiella pneumoniae", "Klebsiella_pneumoniae"), [hit])
    assert ("Carbapenemase", "flag") not in _fired(flags)


# ---------------------------------------------------------------- it speaks up
@pytest.mark.parametrize("gene, agent", [
    ("cfr", "Linezolid (tedizolid)"),
    ("cfr(B)", "Linezolid (tedizolid)"),
    ("optrA", "Linezolid (tedizolid)"),         # labelled OXAZOLIDINONE, not LINEZOLID
    ("poxtA", "Linezolid (tedizolid)"),
    ("mcr-1.1", "Colistin (polymyxin B)"),
    ("mcr-9", "Colistin (polymyxin B)"),
    ("tet(X4)", "Tigecycline (eravacycline, omadacycline)"),
    ("tmexC1", "Tigecycline (eravacycline, omadacycline)"),
    ("blaKPC-31", "Ceftazidime-avibactam (aztreonam-avibactam)"),
    ("vanA", "VRE"),
    ("vanB", "VRE"),
    ("mecA", "MRSA"),
    ("mecC", "MRSA"),
])
def test_a_reserve_determinant_fires(gene, agent):
    flags = reserve.flags(_result("Enterococcus faecium", "Enterococcus_faecium"), [_gene(gene)])
    assert (agent, "flag") in _fired(flags)


@pytest.mark.parametrize("gene", ["blaNDM-1", "blaOXA-48", "blaKPC-2", "blaVIM-2"])
def test_a_carbapenemase_fires_on_the_subclass_its_call_carries(gene):
    flags = reserve.flags(_result("Klebsiella pneumoniae", "Klebsiella_pneumoniae"),
                          [_gene(gene, drug_class="BETA-LACTAM", subclass="CARBAPENEM")])
    assert ("Carbapenemase", "flag") in _fired(flags)


def test_an_acquired_fosA_is_a_finding_even_in_klebsiella():
    """fosA is chromosomal; fosA3 arrived on a plasmid. The regex is a full match,
    so excluding fosA must not excuse fosA3."""
    flags = reserve.flags(_result("Klebsiella pneumoniae"), [_gene("fosA3")])
    assert ("Fosfomycin (IV)", "flag") in _fired(flags)


def test_a_mutation_is_a_check_not_a_flag():
    hit = _mut("mprF", "L431F", drug_class="LIPOPEPTIDE", subclass="DAPTOMYCIN")
    flags = reserve.flags(_result("Staphylococcus aureus", "Staphylococcus_aureus"), [hit])
    assert ("Daptomycin", "check") in _fired(flags)
    assert ("Daptomycin", "flag") not in _fired(flags)


def test_a_loss_of_function_hydra_annotates_itself_counts():
    """cirA truncation is Hydra's own CEFIDEROCOL annotation, not NCBI's."""
    hit = _mut("cirA", "N467MfsTer15", drug_class="CEFIDEROCOL", subclass="CEFIDEROCOL")
    flags = reserve.flags(_result("Klebsiella pneumoniae", "Klebsiella_pneumoniae"), [hit])
    assert ("Cefiderocol", "check") in _fired(flags)


# ---------------------------------------------------------------- the third state
def test_a_species_the_mutation_data_never_covers_says_not_assessed():
    """Cefiderocol rests on point mutations, and those exist for four taxgroups.
    A blank cell for anything else would read as 'no marker'."""
    flags = reserve.flags(_result("Proteus mirabilis", None), [])
    assert _levels(flags)["Cefiderocol"] == "not assessed"


def test_a_species_the_mutation_data_covers_says_clear():
    flags = reserve.flags(_result("Klebsiella pneumoniae", "Klebsiella_pneumoniae"), [])
    assert _levels(flags)["Cefiderocol"] == "clear"


def test_an_agent_with_both_routes_says_genes_only_where_the_mutations_are_not_covered():
    """cfr and optrA were looked for in E. faecalis and not found. The ribosomal
    mutations the catalogue holds cover E. faecium, S. aureus and S. pneumoniae,
    and not faecalis -- so a bare blank would overclaim."""
    flags = reserve.flags(_result("Enterococcus faecalis", "Enterococcus_faecalis"), [])
    assert _levels(flags)["Linezolid (tedizolid)"] == "genes only"


def test_the_same_agent_says_clear_where_both_routes_were_applied():
    flags = reserve.flags(_result("Enterococcus faecium", "Enterococcus_faecium"), [])
    assert _levels(flags)["Linezolid (tedizolid)"] == "clear"


def test_a_gene_based_agent_is_assessed_for_every_species():
    """vanA can be found in anything; its column never reads 'not assessed'."""
    flags = reserve.flags(_result("Proteus mirabilis", None), [])
    assert _levels(flags)["VRE"] == "clear"


def test_a_determinant_intrinsic_to_the_called_species_raises_nothing():
    """lsa(A) is a lefamulin determinant, and the gene every E. faecalis carries."""
    assert _fired(reserve.flags(_result("Enterococcus faecalis"), [_gene("lsa(A)")])) == set()


def test_the_same_determinant_stands_in_a_species_it_is_not_intrinsic_to():
    flags = reserve.flags(_result("Staphylococcus aureus"), [_gene("lsa(A)")])
    assert ("Lefamulin", "flag") in _fired(flags)


def test_an_unknown_species_excludes_nothing_and_does_not_crash():
    """With no species call there is nothing to be intrinsic to, so the marker
    stands rather than being explained away."""
    flags = reserve.flags(_result("unknown", None), [_gene("lsa(A)")])
    assert ("Lefamulin", "flag") in _fired(flags)


# ---------------------------------------------------------------- what a flag says
def test_a_flag_names_its_determinant_and_never_says_resistant():
    flags = [f for f in reserve.flags(_result("Enterococcus faecium"), [_gene("cfr")])
             if f.level == "flag"]
    assert flags[0].determinant == "cfr"
    assert "marker" in flags[0].why.lower()
    assert "resistant" not in flags[0].why.lower()


def test_every_agent_gets_a_flag_object_in_a_stable_order():
    names = [f.agent for f in reserve.flags(_result("Escherichia coli", "Escherichia"), [])]
    assert names == [a.name for a in reserve.AGENTS]


def test_the_escalation_agents_are_marked_as_such():
    kinds = {a.name: a.kind for a in reserve.AGENTS}
    assert kinds["MRSA"] == "escalation" and kinds["VRE"] == "escalation"
    assert kinds["Carbapenemase"] == "escalation"
    assert kinds["Linezolid (tedizolid)"] == "reserve"


# ---------------------------------------------------------------- the curated edges
@pytest.mark.parametrize("gene, species", [
    # D-Ala-D-Lac ligases of glycopeptide producers and environmental organisms.
    # VRE means acquired resistance in an enterococcus, not a ligase anywhere.
    ("vanF", "Paenibacillus popilliae"),
    ("vanI", "Desulfitobacterium hafniense"),
    ("vanO", "Rhodococcus equi"),
    ("vanA-Pa", "Streptomyces coelicolor"),       # the producer's own copy
    ("vanH-A", "Enterococcus faecium"),           # an accessory gene of the cluster
    ("vanXY-c2/3", "Enterococcus gallinarum"),
    ("mecR1", "Staphylococcus aureus"),           # the operon's sensor, not PBP2a
    ("eat(A)", "Enterococcus faecalis"),          # intrinsic ABC-F
    ("sal(A)", "Staphylococcus sciuri"),
    ("fosA_PA1129", "Pseudomonas aeruginosa"),    # the chromosomal fosA
])
def test_a_determinant_the_table_deliberately_excludes_raises_nothing(gene, species):
    assert _fired(reserve.flags(_result(species), [_gene(gene)])) == set()


@pytest.mark.parametrize("gene, agent", [
    ("mecA1", "MRSA"),              # PBP2a family, per the catalogue's own family name
    ("mecC3", "MRSA"),
    ("fosA7.2", "Fosfomycin (IV)"),
    ("fosA5_fam", "Fosfomycin (IV)"),
    ("mcr-3_set", "Colistin (polymyxin B)"),
    ("blaVEB-9", "Meropenem-vaborbactam (imipenem-relebactam)"),
])
def test_a_determinant_the_catalogue_added_is_classified(gene, agent):
    flags = reserve.flags(_result("Klebsiella pneumoniae"), [_gene(gene)])
    assert (agent, "flag") in _fired(flags)


def test_the_class_and_subclass_are_not_run_together_into_a_token():
    """msr(D) is MACROLIDE/STREPTOGRAMIN + AZITHROMYCIN/..., and joining those with
    a space spells 'STREPTOGRAMIN A' across the boundary."""
    hit = _mut("msr(D)", "x", drug_class="MACROLIDE/STREPTOGRAMIN",
               subclass="AZITHROMYCIN/ERYTHROMYCIN/STREPTOGRAMIN B")
    flags = reserve.flags(_result("Streptococcus pneumoniae", "Streptococcus_pneumoniae"), [hit])
    assert ("Quinupristin-dalfopristin", "check") not in _fired(flags)


# ---------------------------------------------------------------- what not to say
@pytest.mark.parametrize("agent", ["Linezolid (tedizolid)", "Daptomycin"])
def test_a_gram_positive_agent_says_nothing_about_a_gram_negative(agent):
    """'Daptomycin: genes only' on every E. coli report is a sentence about a drug
    nobody would give it. The column is clear instead."""
    flags = reserve.flags(_result("Escherichia coli", "Escherichia"), [])
    assert _levels(flags)[agent] == "clear"


@pytest.mark.parametrize("agent", ["Cefiderocol",
                                   "Ceftazidime-avibactam (aztreonam-avibactam)"])
def test_a_gram_negative_agent_says_nothing_about_a_gram_positive(agent):
    flags = reserve.flags(_result("Staphylococcus aureus", "Staphylococcus_aureus"), [])
    assert _levels(flags)[agent] == "clear"


def test_an_agent_still_speaks_up_inside_the_organisms_it_is_used_against():
    flags = reserve.flags(_result("Enterococcus faecalis", "Enterococcus_faecalis"), [])
    assert _levels(flags)["Linezolid (tedizolid)"] == "genes only"
    flags = reserve.flags(_result("Proteus mirabilis", "Proteus"), [])
    assert _levels(flags)["Cefiderocol"] == "not assessed"


def test_an_unidentified_genome_rules_no_agent_out():
    """With no species there is nothing to say the agent is irrelevant, so the
    state stands rather than quietly becoming a clear result."""
    flags = reserve.flags(_result("unknown", None), [])
    assert _levels(flags)["Daptomycin"] == "genes only"
    assert _levels(flags)["Cefiderocol"] == "not assessed"


# ---------------------------------------------------------------- the fix pass
def test_a_gene_cut_by_a_contig_end_raises_nothing():
    """Everywhere else the workbook says a contig-end call is NOT evidence of
    disruption and that loss of function was not assessed. A red cell reading
    'cirA_N467MfsTer15' would say the opposite, on assembly quality alone."""
    hit = _mut("cirA", "N467MfsTer15", drug_class="CEFIDEROCOL", subclass="CEFIDEROCOL")
    hit.resolution = "CONTIG_END"
    flags = reserve.flags(_result("Klebsiella pneumoniae", "Klebsiella_pneumoniae"), [hit])
    assert _fired(flags) == set()


def test_a_token_matches_the_agent_it_names_and_not_a_combination_it_heads():
    """ftsI_Y334YTIPY is labelled CEFTAROLINE-AVIBACTAM. That is avibactam
    resistance, not a word about the anti-MRSA cephalosporin ceftaroline."""
    hit = _mut("ftsI", "Y334YTIPY", drug_class="BETA-LACTAM",
               subclass="AZTREONAM-AVIBACTAM/CEFTAROLINE-AVIBACTAM/CEFTAZIDIME-AVIBACTAM")
    flags = reserve.flags(_result("Escherichia coli", "Escherichia"), [hit])
    assert ("Ceftaroline (ceftobiprole)", "check") not in _fired(flags)
    assert ("Ceftazidime-avibactam (aztreonam-avibactam)", "check") in _fired(flags)


def test_an_agent_whose_mutations_skip_this_species_says_genes_only():
    """Enterobacter cloacae read 'clear' for colistin, tigecycline and the
    boronates: the catalogue holds mgrB and phoPQ mutations for Klebsiella and
    Escherichia, and none for Enterobacter."""
    levels = _levels(reserve.flags(_result("Enterobacter cloacae", "Enterobacter_cloacae"), []))
    assert levels["Colistin (polymyxin B)"] == "genes only"
    assert levels["Tigecycline (eravacycline, omadacycline)"] == "genes only"


def test_fosfomycin_rests_on_its_acquired_genes():
    """murA_G257D is in every USA300 and ptsI_V25I in a reference ST131. The
    spec's own acceptance table says neither genome raises a Reserve-threatened
    flag, so the column rests on the plasmid fosA variants."""
    hit = _mut("murA", "G257D", drug_class="FOSFOMYCIN", subclass="FOSFOMYCIN")
    flags = reserve.flags(_result("Staphylococcus aureus", "Staphylococcus_aureus"), [hit])
    assert ("Fosfomycin (IV)", "check") not in _fired(flags)
    assert ("Fosfomycin (IV)", "flag") in _fired(
        reserve.flags(_result("Klebsiella pneumoniae"), [_gene("fosA3")]))


# ---------------------------------------------------------------- guards for the fix pass
def test_a_gene_resistant_to_a_new_bli_raises_the_boronate_flag():
    """The boronate agent reads its token off an acquired gene's own label too: a
    metallo-enzyme the catalogue marks as defeating taniborbactam."""
    flags = reserve.flags(_result("Klebsiella pneumoniae", "Klebsiella_pneumoniae"),
                          [_gene("blaNDM-30", drug_class="BETA-LACTAM",
                                 subclass="CARBAPENEM/TANIBORBACTAM")])
    assert ("Meropenem-vaborbactam (imipenem-relebactam)", "flag") in _fired(flags)


def test_lefamulin_does_not_apply_to_gram_negatives():
    """Lefamulin is a pleuromutilin for Gram-positives. Against an Escherichia it
    must not read as a clear result for a drug nobody would give it for."""
    levels = _levels(reserve.flags(_result("Escherichia coli", "Escherichia"), []))
    assert levels["Lefamulin"] == "clear"   # not "genes only": the drug is not used here


def test_colistin_does_not_apply_to_gram_positives():
    levels = _levels(reserve.flags(_result("Staphylococcus aureus",
                                           "Staphylococcus_aureus"), []))
    assert levels["Colistin (polymyxin B)"] == "clear"


def test_a_call_whose_mutation_is_a_contig_end_raises_nothing_even_if_marked_complete():
    """The contig-end rule has two signals: the resolution, and the mutation's own
    call type. Either one alone must keep the call out of the flags."""
    hit = _mut("cirA", "N467MfsTer15", drug_class="CEFIDEROCOL", subclass="CEFIDEROCOL")
    hit.mutation.call_type = "contig_end"
    assert hit.resolution != "CONTIG_END"
    flags = reserve.flags(_result("Klebsiella pneumoniae", "Klebsiella_pneumoniae"), [hit])
    assert _fired(flags) == set()


def test_a_mecA_that_is_ceftaroline_resistant_raises_the_ceftaroline_flag():
    """The catalogue reports the ceftaroline-binding PBP2a as mecA, with the
    subclass naming ceftaroline: the gene route must read the subclass."""
    flags = reserve.flags(_result("Staphylococcus aureus", "Staphylococcus_aureus"),
                          [_gene("mecA", drug_class="BETA-LACTAM",
                                 subclass="CEFTAROLINE/METHICILLIN")])
    assert ("Ceftaroline (ceftobiprole)", "flag") in _fired(flags)


def test_no_agent_text_gives_treatment_advice():
    """The explanations say what a marker is, not what to prescribe. Treatment is
    the clinician's decision, and an explanation that prescribes one is a claim
    the software cannot back."""
    for agent in reserve.AGENTS:
        text = agent.about.lower()
        assert "treatment" not in text, agent.name
        assert "take out" not in text, agent.name
