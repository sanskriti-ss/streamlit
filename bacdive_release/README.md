# BacDive dashboard data release

The release uses the local archived BacDive API response and its advanced-search selection dated August 22, 2025. The selection is an assay-enriched cohort. The manifest records the input names, SHA-256 checksums, and known selection details. The exact upstream BacDive release number and search checkbox state were unavailable. The selected ID set and the API response agree on all 31,849 IDs.

BacDive data are attributed to Leibniz Institute DSMZ under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Cite [Schober et al., BacDive in 2025](https://doi.org/10.1093/nar/gkae959) and identify this release as a transformed snapshot.

## Release contents

- `bacdive-records.csv.gz` contains one row per BacDive ID.
- `bacdive-observations.csv.gz` contains one row per source assay outcome field, including repeated calls. The four dashboard activities come from the production, utilization, and antibiotic sections. The separate BacDive metabolite-tests section is outside this release. The source section and assay index identify the source entry within a record. The raw assay object includes the original label, available references, concentrations and methods.
- `species_data/step3_met_*.csv.zip` contains one independent matrix per activity. Each matrix contains the entire strain cohort. Cell codes are `1` positive, `-1` negative, `-2` conflicting positive and negative, `-3` ambiguous only, and `0` no recorded observation. An ambiguous call alongside a determinate call remains in the observation file.
- `data_files/bacdive-compound-identities.csv` catalogs case-folded source labels, reported ChEBI candidates, and identity status. The preferred display label is selected deterministically from the archive. It is a source label, rather than an externally curated ChEBI name.
- `species_data/bacdive-utilization-method-calls.csv.gz` resolves outcomes within each BacDive ID, compound identity, and reported utilization method. `species_data/bacdive-production-compound-calls.csv.gz` uses the same compound identity rules for production. Both preserve the original labels and the ChEBI IDs actually supplied in source rows.
- `data_files/bacdive-utilization-method-summary.csv.gz` counts positive, negative, conflicting, and ambiguous-only strain–compound calls by method, genus, and type-strain status. Its determinate count is positive plus negative. Missing methods are labeled `Not reported`. Separate reported ChEBI candidates for an ambiguous label stay visible for review.
- `data_files/step4_*.csv` counts determinate strain records by genus, metabolite, and type-strain status. The historical filename suffixes `strain` and `isolate` map to type and non-type strain, respectively. The `species_count` column counts distinct supplied species labels within each genus and status. Rate denominators use positive plus negative strain records per genus and metabolite.
- `fungi_data` includes a regenerated experimental test fixture and imported prediction snapshots. The manifest identifies and checksums these inputs. Reproducing the release uses the supplied prediction CSVs as inputs. The original antiSMASH and protein annotation runs are outside this release build.

The wide utilization matrix and its original genus CSVs remain available for compatibility with existing exports and the legacy Species Analysis view. General Overview and the genus comparison views use the method-stratified summary for utilization. Symbiosis uses compound-aware production and positive calls from the selected utilization methods. Ambiguous labels are excluded from automatic matching. Labels with no source ID are marked as label-only, and predicted BGC classes have their own labels. Graph evidence shows compound identity and supporting assay methods.

## Verify and reproduce

Use Python 3.13.7 for the published environment and run these commands from the repository root.

```bash
python -m pip install -r bacdive_release/requirements.txt
python -m bacdive_release verify
python -m bacdive_release reproduce
```

`verify` checks the published artifact sizes and hashes. `reproduce` regenerates the dashboard files from the checked-in normalized archives and the versioned fungal inputs, then compares their hashes and counts to the manifest.

To rebuild from the archived raw CSVs, pass them explicitly to the builder. Use a new or empty output directory.

```bash
python -m bacdive_release build \
  --raw /path/to/step1_unprocessed_output_total_sep.csv \
  --selection /path/to/step0output.csv \
  --fungi fungi_data \
  --output /path/to/new-release-directory \
  --release bacdive-2025-08-22-rebuild.3 \
  --snapshot 2025-08-22 \
  --selection-notes 'Archived BacDive advanced-search selection with metabolite utilization, production or antibiotic data. The archived selected IDs are authoritative; exact checkbox state and upstream release identifier were not recorded.'
```

The raw builder stops on duplicate, missing, or unexpected IDs. It parses the historical CSV schema, without making live API calls. Verify the staged build before promoting its data files and manifest together in one commit. The sidebar displays the release ID and provides the manifest as a download.
