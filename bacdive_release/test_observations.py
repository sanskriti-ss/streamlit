from bacdive_release.observations import observations


def test_preserves_conflicts_and_activity_fields():
    physiology = {
        "metabolite production": [
            {"@ref": 4, "metabolite": "A", "production": "yes"},
            {"@ref": 5, "metabolite": "A", "production": "no"},
        ],
        "antibiotic resistance": {
            "metabolite": "B", "is resistant": "variable", "is sensitive": "no",
            "resistance conc.": "recorded value",
        },
    }
    record = {"BacID": 18359}
    reference = [{"@id": 4, "doi/url": "example"}]
    rows = list(observations(physiology, reference, record))
    assert {row["BacID"] for row in rows} == {18359}
    assert [(row["activity"], row["outcome"]) for row in rows] == [
        ("production", "positive"), ("production", "negative"),
        ("resistance", "ambiguous"), ("sensitivity", "negative"),
    ]
    assert "example" in rows[0]["reference"]
    assert "recorded value" in rows[2]["assay"]
