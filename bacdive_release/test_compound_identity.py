import pandas as pd

from bacdive_release.aggregates import utilization_calls
from utils.compound_identity import CompoundIndex, build_compound_catalog, resolve_assays


def test_shared_ids_reconcile_spellings_without_overriding_distinct_ids():
    raw = pd.DataFrame({
        "BacID": [1, 1, 1, 1, 1, 1],
        "metabolite": ["Alpha", "alpha alternate", "Beta", "mixed", "mixed", "mixed"],
        "chebi_id": ["CHEBI:123", "123.0", "456", "123", "456", ""],
        "outcome": ["positive", "negative", "positive", "positive", "positive", "positive"],
        "assay": ['{"kind of utilization tested":"growth"}'] * 6,
    })
    index = CompoundIndex(build_compound_catalog(raw))
    assert index.resolve("ALPHA").chebi_id == "CHEBI:123"
    assert index.resolve("Beta", alias="Alpha").chebi_id == "CHEBI:456"
    assert not index.resolve("mixed", "123").graph_eligible
    assert not index.resolve("mixed", alias="Alpha").graph_eligible
    calls = utilization_calls(resolve_assays(raw, index))
    valid = calls[calls.identity_status.eq("ChEBI")].set_index("chemical_id")
    assert valid.loc["CHEBI:123", "call"] == -2
    assert valid.loc["CHEBI:123", "source_metabolite"] == "Alpha | alpha alternate"
    assert valid.loc["CHEBI:456", "call"] == 1
    assert len(calls[calls.identity_status.eq("ambiguous label")]) == 3


def test_label_only_fallback_is_explicit():
    catalog = build_compound_catalog(pd.DataFrame({"metabolite": ["Unassigned"], "chebi_id": [""]}))
    result = CompoundIndex(catalog).resolve("UNASSIGNED")
    assert result.label == "unassigned"
    assert result.chebi_id == ""
    assert result.status == "label only"
