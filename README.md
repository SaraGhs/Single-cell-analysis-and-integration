# Single-Cell Analysis and Integration

One portfolio project developed through linked modules: an exploratory PBMC3k baseline, planned annotation and robustness work, and planned multi-sample integration. Published results now include the PBMC3k baseline and a provisional annotation / fixed-PCA clustering sensitivity extension. Multi-sample integration remains planned.

## Module 1 status

The exploratory baseline is ready for an initial portfolio snapshot. QC, cluster sizes, exported labels, resolution comparisons and marker tables have been reviewed. The supplied earlier executed notebook contains nine executed code cells and no stored error outputs. A compatible-environment recovery produced byte-identical exports for the ten files listed in the recovery review. The annotation and fixed-PCA clustering sensitivity extension is documented below; broader preprocessing robustness and integration remain open. The recovered H5AD size and SHA256 match its manifest; its internal matrices have not been independently loaded during this packaging review.

## Data and provenance

The source study is [10x Genomics PBMC3k](https://www.10xgenomics.com/datasets/3-k-pbm-cs-from-a-healthy-donor-1-standard-1-1-0), one sample from a healthy donor. The original 10x download returned HTTP 403 in the execution environment, so this run used the unnormalized PBMC3k H5AD mirror referenced by Scanpy:

- Loader: `scanpy.datasets.pbmc3k()`.
- Actual download: `https://falexwolf.de/data/pbmc3k_raw.h5ad`.
- File hash: recorded as `downloaded_file_sha256` in `results/data_provenance.json`.
- Dataset licence: CC BY 4.0 as stated on the 10x source page.

This is not the preprocessed `pbmc3k_processed()` dataset. The workflow begins with a filtered count matrix, not FASTQ alignment. Raw data and the large processed expression artifact are not included in the lightweight results bundle.

## Recorded baseline

| Item | Value |
| --- | ---: |
| Initial cells | 2,700 |
| Initial genes | 32,738 |
| Retained cells | 2,638 |
| Removed cells | 62 |
| Retained genes | 13,656 |
| Highly variable genes | 2,000 |
| Primary Leiden resolution | 0.5 |
| Primary clusters | 7 |

Cell filters retained records with at least 200 and fewer than 2,500 detected genes and mitochondrial count percentage below 5%. Five cells exceeded the gene threshold and 57 exceeded the mitochondrial threshold. None were below the minimum gene threshold. These thresholds are dataset-specific recorded choices; they do not constitute universal QC rules or formal doublet detection.

The workflow preserves retained counts, normalizes library size, applies log1p, selects HVGs, builds scaled-HVG PCA and a neighbor graph, visualizes with UMAP, clusters with Leiden and ranks cluster-associated genes on the retained full log-normalized gene set. The `counts` layer and `.raw` have different meanings: `.raw` contains log-normalized expression in this workflow.

## Figures

![Raw QC distributions](results/raw_qc_histograms.png)
![PCA variance](results/pca_variance.png)
![Clusters and QC](results/umap_clusters_and_qc.png)
![Marker panel](results/marker_dotplot.png)

## Interpretation

The seven clusters have different marker-expression patterns. Broad provisional interpretations include T-cell-enriched and B-cell-enriched groups, monocyte-like groups, a cytotoxic group, a small dendritic-like group and a very small platelet/megakaryocyte-associated group. These remain hypotheses, not seven independently validated cell types. The cytotoxic group's NK/T distinction and small-cluster composition remain unresolved.

At resolutions 0.3 and 0.8, the workflow produced six and nine clusters. Agreement with the primary partition was ARI 0.9181 and 0.6409, respectively. ARI here compares clusterings, not labels against known truth. This limited comparison is a starting point for the next module, not a completed robustness study.

## Baseline limitations and extensions

One donor and one sample do not support donor-level disease inference or a multi-batch integration claim. No formal doublet detection, confirmed cell-type annotation or supervised accuracy was computed. Marker statistics reuse the clustering data and are interpreted descriptively. UMAP separation is not evidence of diagnostic accuracy.

Module 2 adds marker review and fixed-PCA clustering sensitivity. QC-threshold, normalization and HVG-selection robustness remain untested. Any multi-sample scVI work will use separately documented suitable data and remain in this same repository.

## Reproducibility and contribution

Versions, thresholds, provenance, per-cell QC, cluster labels and ranking tables are saved in `results/`. A processed H5AD is recorded in `results/artifact_manifest.json`; the lightweight ZIP excludes that object. The archived executed notebook records the earlier environment; the recovery execution itself was not supplied as an executed notebook. See the execution records below.

See [Personal contribution](PERSONAL_CONTRIBUTION.md). The analysis uses AI-assisted starter code and documentation. The original coursework template, this public-data execution and future modules are distinguished explicitly.

Method reference: [Scanpy PBMC3k tutorial](https://scanpy.readthedocs.io/en/1.11.x/tutorials/basics/clustering-2017.html). Marker associations from the reference inform review; its cluster numbers are not transferred to this run.

## Repository layout

- `notebooks/PBMC3k_Baseline.ipynb`: rerun notebook with cleared outputs and compatible installation pins.
- `notebooks/PBMC3k_Original_Executed.ipynb`: earlier executed baseline, preserved with its original outputs and environment distinction.
- `singlecell_pbmc3k.py`: same baseline analysis code as a standalone script.
- `results/`: recovered tables, figures, configuration, environment, provenance and artifact manifest.
- `review/RECOVERY_VERIFICATION.txt`: independent file/hash and exported-table comparisons.
- `PROJECT_ROADMAP.txt`: completed baseline scope and planned extensions.

## Running the baseline

Open `notebooks/PBMC3k_Baseline.ipynb` in Google Colab. Run installation in a fresh Python session, restart the session, then run the remaining cells in order. Review the raw QC plots before filtering. A GPU is not required.

Alternatively, install the recorded compatible package set in a suitable Python environment and run the script from a separate working directory:

```bash
python -m pip install -r requirements_versions.txt
python /path/to/singlecell_pbmc3k.py
```

The supplied recovery used Python 3.13.18. The version file records that environment; it is not a guarantee of installation on every platform. The script writes `singlecell_pbmc3k_project/` and generates template documentation there. Keep this reviewed repository README and contribution statement; do not replace them with the generated templates.

## Execution records and artifact handling

The earlier executed notebook used pandas 3.1.1 and AnnData 0.13.4. The recovered exports use pandas 2.2.3 and AnnData 0.12.6 to address a Colab dependency conflict. Compared QC, metadata, gene features, marker tables, cluster sizes, resolution sensitivity and configuration exports were identical. This does not establish binary identity of H5AD files across environments.

The recovered processed H5AD is kept separately: 24,990,729 bytes, SHA256 `10b686faa3c5329a59f50b2114731b150de9ff8c96f3ff1ba0d01031cfaa4309`. It is not included in this lightweight repository snapshot; rerunning creates it under `singlecell_pbmc3k_project/artifacts/`. The source matrix is downloaded through the documented Scanpy loader. Keep a separate local backup of the recovered H5AD.

The rerun notebook and standalone script passed syntax checks during packaging; the complete analysis was not rerun by the packaging reviewer. No newly executed recovery notebook or independent H5AD matrix verification is claimed.

## Module 2: provisional annotation and clustering sensitivity

The [executed extension notebook](notebooks/PBMC3k_Annotation_and_Robustness.ipynb) uses the verified recovered H5AD with the same 2,638 cells. Input checks passed for count validity, stored log-normalization and the original partition. The primary graph/clustering reconstruction reproduced the saved partition exactly (ARI 1.0). This reproduction is a consistency check, not independent biological validation.

The expanded panel contained 27 requested genes; TRAC was absent from the retained gene set, leaving 26 available genes. [Marker evidence](results/module2/marker_evidence.csv) reports expression summaries for each cluster. Broad candidate labels remain provisional: T-cell-enriched, B-cell-enriched, FCGR3A-monocyte-like, CD14-monocyte-like, cytotoxic lymphocytes with NK/T unresolved, dendritic-like with subtype unresolved, and platelet-associated with composition unresolved. No confirmed cell-type accuracy is available.

![Expanded marker evidence](results/module2/expanded_marker_dotplot.png)
![Provisional annotation on the baseline UMAP](results/module2/provisional_umap.png)

Thirteen prespecified clustering settings were evaluated, including the primary reconstruction. The remaining twelve produced 6-9 clusters and ARI 0.6395-0.9740 versus baseline. At resolution 0.5, changing PCs, neighbors or seed produced ARI 0.9093-0.9740. At resolution 0.8, agreement was lower (ARI 0.6395-0.7134). Cluster granularity therefore depends on the settings; high overall agreement does not establish stable identity for every small group.

![Clustering agreement](results/module2/clustering_agreement.png)

The analysis holds retained cells, normalization, HVGs and the fitted PCA fixed while varying the number of saved PCs used, neighbors, resolution and seed. It is not a QC-threshold, normalization or HVG-selection robustness study. [Per-cluster overlap](results/module2/cluster_overlap.csv) supplements global ARI and is descriptive, not accuracy. Candidate labels were specified before this extension and are not automatically revised from the sensitivity plots.

The packaging review independently recomputed all 13 ARIs and 91 best-Jaccard scores from the per-cell assignments, checked barcode/label consistency against Module 1, and compared all seven code cells against the supplied starter. No stored error outputs were present. Expression summaries and matrix checks were produced by the user's notebook run; this review did not independently reload the H5AD or recompute expression. See [review details](review/MODULE2_VERIFICATION.txt).

Next: retain unresolved biological labels, then select and document genuinely multi-sample data for the planned scVI module. Broader preprocessing sensitivity remains an explicit open item.
