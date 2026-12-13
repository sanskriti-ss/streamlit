# Visualizing BacDive

Explore BacDive strain records for metabolite production, utilization, resistance, and sensitivity. The sidebar shows the current data release and links to its manifest. See the [data release guide](bacdive_release/README.md) for provenance, coverage, and rebuild instructions, and the [BacDive overview](BacDive_Overview.md) for source context.

# Run the app

Install the dependencies from `requirements.txt`, then start the app:

```bash
streamlit run app.py
```

The sidebar contains ten sections. The core BacDive views are General Overview,
Circos, Circle graph, Trends, Cards, By the Numbers, Comparison, and Species
Analysis. The app also includes Genome and BGC Evidence and Symbiosis Network.

## General Overview
Filter by assay outcome, type-strain status, and activity. Heatmaps show determinate strain-record counts or the selected outcome’s fraction among determinate records. For utilization, choose a reported assay method and download per-genus, per-metabolite counts for positive, negative, conflicting, and ambiguous outcomes.

## Circos
Users are able to choose a ‘primary’ category of interest — whether the edges be metabolites or genera. They can also choose a ‘secondary’ categor(ies) of interest in order to overlap multiple graphs on a single one. The output will be in .txt files, that you will need to run on circos yourself. You must install it for this to work! Instructions available in [Circos Instructions](Circos_Instructions.md).

## Trends
Two possible visualizations on this page:
1) A parallel diagram. Another way of looking at the number of determinate strain–metabolite calls in each category (prod/res/sen/util), across selected genera.

2) A sankey diagram: select a genus, and you'll see which metabolites it has been tested for, in which category, and whether it was tested positively or negatively.
    
## Cards
Default load 'playing cards' for each of the genera, where you can see how many metabolites the type and non-type strain records in the genus have been positively tested for production/utilization/resistance/sensitivity.

## By the Numbers
View cohort counts, metabolite counts by genus, and genus–metabolite combinations with at least five determinate strain records sharing the same outcome.

## Circle graph
Explore the circular relationship graph view of the BacDive data.

## Comparison
Compare up to ten genera across production, utilization, resistance, and
sensitivity. The view summarizes shared metabolites and production/utilization
synergies. Large comparisons can take time to calculate.

## Species Analysis
Inspect species-level activity and test coverage, with filters and Sankey
visualizations for genus/metabolite relationships. Some calculations over the
full activity datasets may be slow on first load.


## Genome investigation (optional)

An optional pipeline under `genome_investigation/` enriches strains with genome accessions (BacDive → NCBI), supports **selected-only** genome download, optional antiSMASH, and ranked follow-up candidates. It does **not** modify Step1–Step3 CSV generation or existing tabs unless you run the new tools.

- Streamlit tab: **Genome and BGC Evidence**
- Details: [genome_investigation/README.md](genome_investigation/README.md)

### Optional antiSMASH biosynthetic gene cluster analysis

antiSMASH is **off by default** (`enable_antismash: false` in `genome_investigation/config/genome_config.yaml`). It runs only for species listed in `genome_investigation/selected_species.yaml` after genomes are downloaded to `data/genomes/`.

1. Install antiSMASH via conda (recommended for Apple Silicon):
   ```bash
   conda create -n antismash_env -c bioconda -c conda-forge antismash
   conda activate antismash_env
   pip install nrpys  # builds ARM-native Rust extension
   download-antismash-databases
   ```
   The pipeline auto-discovers the binary at `~/miniconda3/envs/antismash_env/bin/antismash`.
2. Download selected genomes: `python -m genome_investigation.genome_download --download-genomes ...`
3. Run or import results:

```bash
# Run locally (requires antiSMASH on PATH)
python -m genome_investigation.antismash_runner --run-antismash

# Or parse results produced elsewhere
python -m genome_investigation.antismash_runner --parse-antismash-only \
  --antismash-output-dir results/antismash
```

Outputs: `results/antismash/{species_slug}/{accession}/` and `genome_investigation/results/antismash_summary.csv`. Prefer GenBank/GBFF input; FASTA is allowed but logged as lower-quality annotation input. Extra antiSMASH flags are **not** passed unless you supply `--antismash-extra-args`.

### Automated genomic follow-up (one command)

Runs enrichment, NCBI download, antiSMASH (confidence ≥ 1.0), AMRFinder (*B. cereus* / *M. luteus*), BacDive metabolite export, gene search, and figures:

```bash
python -m genome_investigation.genome_followup_pipeline
```

Requires optional CLIs: NCBI `datasets`, `antismash`, `amrfinder`. Results: `genome_investigation/results/genomic_followup/` (see [genome_investigation/README.md](genome_investigation/README.md)).

## Symbiosis network (bacteria + fungi)

Integrated as the **Symbiosis Network** tab in the main app. Kingdom scope presets
let you view both kingdoms, bacteria only, or fungi only.

```bash
streamlit run app.py
# then open "Symbiosis Network" in the sidebar
```

Standalone launcher (same UI):

```bash
streamlit run symbiosis_network_app.py
```

- Configure data paths in [`symbiosis_data_paths.yaml`](symbiosis_data_paths.yaml)
- Fungi pipelines: [`fungi_investigation/README.md`](fungi_investigation/README.md)

Scope presets load recorded calls. Select a predicted layer to include genomic
predictions. Use **Include inferred degradation links** to add hypothetical
polymer-to-monomer release. The bundled FUNG-GROWTH export is a test fixture.

Open **Edge evidence** to inspect a directed link drawn on the graph. Use
**Inspect a pair** to see the producer and utilizer evidence behind a table row.
Each inspector offers a CSV with source labels, compound identity, supporting records or genomes,
assay methods, and any degradation rule. BacDive utilization defaults to carbon-source
and growth assays. Other reported assay types can be selected explicitly. ChEBI IDs reconcile supported aliases, and labels with conflicting source IDs are reserved for manual review. Genus mode pools bacterial strains but retains the
individual BacDive records in the evidence table. Pair scores count shared
labels and represent hypotheses about interaction.

Layers (multi-select; driven by kingdom-scope preset):

| Layer | Source |
|-------|--------|
| Experimental bacteria | BacDive Step3 (`species_data/step3_met_*`) |
| Predicted bacteria | `genome_investigation/results/genomic_followup/phenotype_confidence.csv` |
| Experimental fungi | FUNG-GROWTH → `fungi_data/experimental/fungi_phenotypes_long.csv` |
| Predicted fungi | antiSMASH + CAZyme → `fungi_data/predicted/` |

## Developer notes

- The Comparison view can be slow for large selections.
- `documentation/features.md` records a Species Analysis calculation/performance
  note that should be reviewed against current behavior.
- Genome and BGC and Symbiosis workflows have optional external-data/tool
  prerequisites; see their dedicated guides before running those pipelines.
