import pandas as pd

from genome_investigation.phenotype_confidence import build_confidence_table


def test_confidence_joins_exact_strain_and_assembly_and_keeps_conflicts(tmp_path):
    focal = pd.DataFrame([{
        "BacID": 92, "species": "Example species", "genome_accession": "GCA_123.2",
        "match_confidence": 1.0, "source_database": "bacdive",
    }])
    phenotypes = pd.DataFrame([
        (93, "utilization", "other strain only", "growth", "yes"),
        (92.0, "utilization", "test substrate", "growth", "yes"),
        (92, "utilization", "test substrate", "growth", "no"),
        (92, "utilization", "test substrate", "hydrolysis", "yes"),
        (92, "resistance", "example drug", "", "unknown"),
        (92, "sensitivity", "example drug", "", "sensitive"),
    ], columns=["BacID", "activity", "metabolite", "detail", "result"])
    assemblies = pd.DataFrame([
        (93, "GCA_123.2", "nrps"), (92, "GCA_123.1", "t1pks"), (92, "GCA_123.2", "terpene"),
    ], columns=["BacID", "genome_accession", "bgc_types"])
    arguments = dict(amr_root=tmp_path, genome_root=tmp_path, antismash_summary=assemblies)
    result = build_confidence_table(focal, phenotypes, **arguments)
    assert result.equals(build_confidence_table(focal, phenotypes.iloc[::-1], **arguments))
    assert set(result["BacID"]) == {"92"}
    assert set(result["genome_accession"]) == {"GCA_123.2"}
    assert set(result.loc[~result["observed"], "metabolite"]) == {"Terpene"}
    observed = result[result["observed"]].set_index(["activity", "assay_method"])
    assert observed.loc[("utilization", "growth"), "call_status"] == "conflicting"
    assert pd.isna(observed.loc[("utilization", "growth"), "confidence"])
    assert observed.loc[("utilization", "hydrolysis"), "confidence"] == 1
    assert observed.loc[("resistance", ""), "call_status"] == "ambiguous"
    assert observed.loc[("sensitivity", ""), "confidence"] == 1
    focal["source_database"] = "ncbi_datasets"
    unverified = build_confidence_table(focal, phenotypes, **arguments)
    assert unverified["observed"].all()
    assert unverified["genome_accession"].eq("").all()
