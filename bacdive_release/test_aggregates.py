import pandas as pd

from bacdive_release.aggregates import summarize_calls


def test_calls_are_order_independent_and_keep_conflict_and_ambiguity():
    assays = pd.DataFrame(
        [
            (80157, "A", "positive"), (80157, "A", "negative"),
            (80157, "B", "ambiguous"), (26, "A", "negative"),
            (26, "A", "ambiguous"), (26, "B", "positive"),
        ],
        columns=["BacID", "metabolite", "outcome"],
    )
    calls = summarize_calls(assays)
    assert calls.equals(summarize_calls(assays.iloc[::-1]))
    assert calls.to_dict() == {(26, "A"): -1, (26, "B"): 1, (80157, "A"): -2, (80157, "B"): -3}


def test_species_rate_excludes_untested_and_indeterminate_calls():
    from utils.species_utils import calculate_species_stats

    matrix = pd.DataFrame({
        "BacID": [42, 43], "species": ["Example alpha", "Example beta"],
        "positive_label": [1, 0], "negative_label": [-1, 0],
        "not_tested": [0, 0], "conflict": [-2, 0], "ambiguous": [-3, 0],
    })
    stats = calculate_species_stats(matrix, "production")
    assert stats["metabolites_tested"].tolist() == [4, 0]
    assert stats["metabolites_determinate"].tolist() == [2, 0]
    assert stats.loc[0, "production_rate"] == 50
    assert pd.isna(stats.loc[1, "production_rate"])


def test_genus_rate_uses_matched_metabolite_denominator(monkeypatch):
    from utils import visualization

    monkeypatch.setattr(visualization, "create_heatmap_by_numbers", lambda data, *args, **kwargs: data)
    positive = pd.DataFrame({"genus": ["A", "B"], "species_count": [20, 25], "a": [1, 0], "b": [0, 1]})
    negative = pd.DataFrame({"genus": ["B", "A"], "species_count": [25, 20], "b": [0, 0], "a": [4, 1]})
    shares = visualization.create_heatmap_by_proportions(positive, negative, 2, 2)
    assert shares["a"].tolist() == [0.5, 0.0]
    assert pd.isna(shares.loc[0, "b"])
    assert shares.loc[1, "b"] == 1.0
    assert shares["species_count"].tolist() == [20, 25]


def test_utilization_conflicts_are_checked_within_each_reported_method():
    from bacdive_release.aggregates import utilization_calls

    assays = pd.DataFrame({
        "BacID": [44] * 5,
        "metabolite": ["example"] * 5,
        "outcome": ["positive", "positive", "negative", "negative", "ambiguous"],
        "assay": [
            '{"kind of utilization tested":"growth"}',
            '{"kind of utilization tested":"  GROWTH  "}',
            '{"kind of utilization tested":"hydrolysis"}',
            '{"kind of utilization tested":"growth"}',
            "{}",
        ],
    })
    calls = utilization_calls(assays)
    assert calls.set_index("assay_method")["call"].to_dict() == {
        "Not reported": -3, "growth": -2, "hydrolysis": -1,
    }
    separated = utilization_calls(assays.drop(index=[3]))
    assert separated.set_index("assay_method")["call"].to_dict() == {
        "Not reported": -3, "growth": 1, "hydrolysis": -1,
    }
