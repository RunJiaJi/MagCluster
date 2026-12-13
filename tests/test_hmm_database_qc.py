"""Quality-control tests for the packaged Magnetosome HMM library and rules.yaml."""

import pyhmmer
from magcluster.data import get_hmm_path, load_rules
from magcluster.viz.clinker_export import FAMILY_COLOR_PALETTE, get_family_class


def test_hmm_and_rules_inventory_consistent():
    rules = load_rules()
    profiles = rules["profiles"]
    with pyhmmer.plan7.HMMFile(str(get_hmm_path())) as hf:
        hmms = list(hf)

    hmm_names = [
        h.name.decode() if isinstance(h.name, bytes) else str(h.name)
        for h in hmms
    ]
    assert len(hmm_names) == len(set(hmm_names)) == 98
    assert set(hmm_names) == set(profiles.keys())
    # Deprecated / chimeric profiles removed in v1.2 database curation
    assert "MamE_greigite" not in profiles
    assert "MamP_greigite" not in profiles
    assert "MamO_domain" not in profiles
    assert "MamT_greigite_partial" not in profiles


def test_all_hmms_have_native_ga_tc_nc_synced_with_rules():
    """Every packaged HMM carries native GA/TC/NC headers matching rules.yaml."""
    rules = load_rules()
    profiles = rules["profiles"]
    with pyhmmer.plan7.HMMFile(str(get_hmm_path())) as hf:
        for hmm in hf:
            name = hmm.name.decode() if isinstance(hmm.name, bytes) else str(hmm.name)
            meta = profiles[name]
            ga = hmm.cutoffs.gathering
            tc = hmm.cutoffs.trusted
            nc = hmm.cutoffs.noise
            assert ga is not None and tc is not None and nc is not None, f"Missing GA/TC/NC on {name}"
            assert float(ga[0]) == float(meta["ga_seq"]) == float(meta["trusted_cutoff"])
            assert float(ga[1]) == float(meta["ga_dom"])
            assert float(tc[0]) == float(meta["tc_seq"])
            assert float(tc[1]) == float(meta["tc_dom"])
            assert float(nc[0]) == float(meta["nc_seq"])
            assert float(nc[1]) == float(meta["nc_dom"])
            assert float(ga[0]) >= float(ga[1]) > 0.0


def test_all_hmms_compact_relative_to_median_length():
    """Guardrail preventing length-heterogeneous sequences from bloating or shrinking HMMs."""
    rules = load_rules()
    profiles = rules["profiles"]
    with pyhmmer.plan7.HMMFile(str(get_hmm_path())) as hf:
        for hmm in hf:
            name = hmm.name.decode() if isinstance(hmm.name, bytes) else str(hmm.name)
            med = int(profiles[name]["median_length"])
            ratio = hmm.M / med
            assert 0.80 <= ratio <= 1.25, (
                f"HMM {name} length M={hmm.M} deviates from median_length={med} (ratio={ratio:.3f}x)"
            )


def test_curated_split_profiles_metadata_and_palette():
    rules = load_rules()
    profiles = rules["profiles"]
    expected_parents = {
        "MamG_1": ("MamG", "accessory", "Alpha_classical", "mam"),
        "MamG_2_Mms5": ("MamG", "accessory", "Alpha_classical", "mam"),
        "MamI_2": ("MamI", "core", "Alpha_classical", "mam"),
        "MamI_3": ("MamI", "core", "Alpha_classical", "mam"),
        "MamI_4_greigite": ("MamI", "core", "Desulfo_greigite", "mam"),
        "MamI_5_greigite": ("MamI", "core", "Desulfo_greigite", "mam"),
        "MamB_greigite": ("MamB", "core", "Desulfo_greigite", "mam"),
        "MamMB_greigite": ("MamB", "core", "Desulfo_greigite", "mam"),
        "MamE_Nter_greigite": ("MamE", "core", "Desulfo_greigite", "mam"),
        "MamE_Cter_greigite": ("MamE", "core", "Desulfo_greigite", "mam"),
        "MamO_Nter": ("MamO", "core", "Alpha_classical", "mam"),
        "MamO_Cter": ("MamO", "core", "Alpha_classical", "mam"),
        "MamT_greigite": ("MamT", "accessory", "Desulfo_greigite", "mam"),
        "FeoA_1": ("FeoA", "iron_context", "Iron_context", "feo"),
        "FeoA_2": ("FeoA", "iron_context", "Iron_context", "feo"),
        "Mad10_1": ("Mad10", "accessory", "Desulfo_Mad", "mad"),
        "Mad10_2": ("Mad10", "accessory", "Desulfo_Mad", "mad"),
    }
    assert "FeoA" not in profiles and "FeoA_long" not in profiles
    for prof, (parent, role, lineage, color_cls) in expected_parents.items():
        meta = profiles[prof]
        assert meta["parent_family"] == parent
        assert meta["role"] == role
        assert meta["lineage"] == lineage
        cls = get_family_class(parent)
        assert cls == color_cls and cls in FAMILY_COLOR_PALETTE
    # Stage B reference expansions verified
    assert int(profiles["FeoA_1"]["n_reference_seqs"]) >= 20
    assert int(profiles["FeoA_2"]["n_reference_seqs"]) >= 20
    assert int(profiles["Mad18"]["n_reference_seqs"]) >= 2
    assert int(profiles["Mad3"]["n_reference_seqs"]) >= 7
    assert int(profiles["Mae1"]["n_reference_seqs"]) >= 2
