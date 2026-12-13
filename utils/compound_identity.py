"""Conservative compound identities derived from BacDive's reported ChEBI fields."""

from __future__ import annotations

import re
from collections import Counter, defaultdict
from dataclasses import dataclass

import pandas as pd

COMPOUND_CATALOG = "data_files/bacdive-compound-identities.csv"
PRODUCTION_CALLS = "species_data/bacdive-production-compound-calls.csv.gz"


def label_key(value: str) -> str:
    return " ".join(str(value).casefold().split())


def chebi_key(value) -> str:
    found = re.fullmatch(r"(?:CHEBI:)?([1-9]\d*)(?:\.0+)?", str(value).strip(), re.IGNORECASE)
    return f"CHEBI:{found[1]}" if found else ""


@dataclass(frozen=True)
class Compound:
    label: str
    chebi_id: str
    status: str

    @property
    def graph_eligible(self) -> bool:
        return self.status != "ambiguous label"


class CompoundIndex:
    def __init__(self, catalog: pd.DataFrame):
        self.candidates = {}
        self.names = {}
        for row in catalog.itertuples(index=False):
            ids = tuple(filter(None, str(row.candidate_ids).split("|")))
            self.candidates[row.source_key] = ids
            if len(ids) == 1:
                self.names[ids[0]] = row.preferred_label

    def resolve(self, label: str, reported_id: str = "", *, alias: str = "") -> Compound:
        source = label_key(label)
        normalized_alias = label_key(alias)
        lookup = source if source in self.candidates else normalized_alias or source
        candidates = self.candidates.get(lookup, ())
        reported = chebi_key(reported_id)
        if len(candidates) > 1 or (reported and candidates and reported not in candidates):
            suffix = f"reported {reported}" if reported else "no ID supplied"
            return Compound(f"{source} [ambiguous; {suffix}]", reported, "ambiguous label")
        chebi = reported or (candidates[0] if candidates else "")
        if chebi:
            preferred = self.names.get(chebi, lookup)
            return Compound(f"{preferred} [{chebi}]", chebi, "ChEBI")
        # A spelling alias cannot promote an unresolved source label to another chemical identity.
        return Compound(source, "", "label only")


def build_compound_catalog(assays: pd.DataFrame) -> pd.DataFrame:
    names = defaultdict(Counter)
    observed = defaultdict(set)
    for (label, raw_id), count in assays.groupby(["metabolite", "chebi_id"]).size().items():
        key = label_key(label)
        chebi = chebi_key(raw_id)
        identities = observed[key]
        if chebi:
            identities.add(chebi)
            names[chebi][key] += count

    preferred = {
        chebi: min(candidates, key=lambda key: (len(observed[key]) != 1, -candidates[key], key))
        for chebi, candidates in names.items()
    }
    return pd.DataFrame(
        {
            "source_key": key,
            "candidate_ids": "|".join(sorted(ids)),
            "preferred_label": preferred[next(iter(ids))] if len(ids) == 1 else "",
            "identity_status": "ambiguous label" if len(ids) > 1 else "ChEBI" if ids else "label only",
        }
        for key, ids in sorted(observed.items())
    )


def resolve_assays(assays: pd.DataFrame, compounds: CompoundIndex) -> pd.DataFrame:
    """Resolve unique source label/ID combinations while keeping original spellings."""
    pairs = assays[["metabolite", "chebi_id"]].drop_duplicates()
    values = [compounds.resolve(label, chebi) for label, chebi in pairs.itertuples(index=False, name=None)]
    pairs = pairs.assign(
        compound_label=[value.label for value in values],
        chemical_id=[value.chebi_id for value in values],
        identity_status=[value.status for value in values],
        source_chemical_id=pairs["chebi_id"].map(chebi_key),
    )
    return assays.merge(pairs, on=["metabolite", "chebi_id"], validate="many_to_one").rename(
        columns={"metabolite": "source_metabolite", "compound_label": "metabolite"}
    )
