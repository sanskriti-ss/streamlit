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
