# Single-Cell Analysis and Integration

An educational portfolio project linking a PBMC3k exploratory analysis, provisional marker review, clustering sensitivity and a separate multi-batch lung atlas integration comparison. The work uses AI-assisted code and documentation and builds on earlier single-cell coursework. The datasets and current results are distinct from the recovered original coursework template.

## Completed analyses

| Module | Data | Observed scope |
| --- | --- | --- |
| 1: Exploratory baseline | One healthy-donor PBMC3k sample | QC, normalization, PCA/UMAP, Leiden and exploratory markers; 2,638 of 2,700 cells retained |
| 2: Annotation and clustering sensitivity | Same retained PBMC3k cells | Provisional broad labels and 13 fixed-PCA clustering settings |
| 3: Integration comparison | Separate preprocessed human lung atlas | PCA versus unsupervised scVI on 10,000 cells from 16 batches/donors and 2,000 genes |

These are separate datasets within one methods-focused project. PBMC3k was not artificially split into batches or merged with lung cells. Broader QC-threshold/normalization/HVG robustness remains untested.

## PBMC3k findings

The baseline retained 2,638 cells and 13,656 genes, with 2,000 HVGs used for representation learning. The recorded filters retain cells with >=200 and <2,500 detected genes and mitochondrial count percentage <5%; genes require expression in >=3 retained cells. There were 62 excluded cells: 5 above the gene threshold and 57 above the mitochondrial threshold, with no overlap in this run. These choices are dataset-specific and do not constitute formal doublet detection.

Library-size normalization to 10,000 and log1p precede HVG selection. Scaling is confined to a separate HVG PCA representation; the main expression object and `.raw` retain log-normalized expression. Original retained counts are preserved separately in the counts layer. PCA uses 50 components; the neighbor graph uses 30 PCs and 10 neighbors. Primary Leiden resolution 0.5 yields seven clusters.

![PBMC3k clusters and QC](results/umap_clusters_and_qc.png)

The expanded marker panel supports broad provisional interpretations: T-cell-enriched, B-cell-enriched, FCGR3A-monocyte-like, CD14-monocyte-like, cytotoxic lymphocytes (NK/T unresolved), dendritic-like (subtype unresolved) and platelet-associated (composition unresolved). These are hypotheses, not independently confirmed identities. TRAC was absent from the retained gene set; 26 panel genes were available. The two smallest clusters contain 36 and 12 cells and need cautious interpretation.

![Expanded PBMC3k marker panel](results/module2/expanded_marker_dotplot.png)

The primary partition was reproduced exactly. Twelve alternative settings (varying PCs used, neighbors, resolution or seed while fixing cells, normalization, HVGs and fitted PCA) yielded 6-9 clusters and ARI 0.6395-0.9740 against baseline. ARI describes partition agreement, not accuracy. The seven-cluster solution is not claimed to be uniquely biologically correct. Exploratory marker statistics reuse the clustering data and are not independent confirmatory tests.

## Lung atlas: PCA versus scVI

The audited upstream object contains 32,472 cells, 2,000 preselected genes, 16 batches/donors and 17 reference labels. A seeded, batch-proportional sample selects 10,000 cells, with 9,000 training and 1,000 validation cells. Reference labels are not used for sampling, model fitting or checkpoint selection. Both methods use identical selected cells and genes and produce 30-dimensional representations.

PCA uses library-size normalization/log1p, training-cell scaling, clipping to [-10,10] and training-cell PCA fitting. scVI uses the provided nonnegative corrected pseudocounts, a batch covariate, two hidden layers of width 128, negative-binomial gene likelihood and 30 latent dimensions. One prespecified run uses learning rate 0.001, batch size 256, 20-epoch KL warmup and a 100-epoch cap, with validation-based stopping and checkpoint selection.

The run completed 100 epochs in approximately 549 seconds on CPU. The minimum validation negative ELBO was 579.5721 at zero-based epoch 98 (the 99th epoch). The selected state was restored, saved and reloaded; the user's notebook reports matching latent representations after reload. Negative ELBO is not classification accuracy or a calibrated measure of integration quality here.

| Descriptive metric | PCA | scVI |
| --- | ---: | ---: |
| Macro reference-label silhouette | 0.1612 | 0.1775 |
| Macro neighborhood reference-label agreement | 0.8456 | 0.7198 |
| Macro conditional batch-composition agreement | 0.6487 | 0.8320 |

**The observed result is a trade-off.** scVI increases conditional batch-composition agreement and slightly increases silhouette, while decreasing local agreement with reference labels. This run does not establish uniform superiority or preservation of all biological structure.

![PCA and scVI UMAPs](results/module3/PCA_scVI_umap.png)

Silhouette uses the same fixed 3,000-cell sample for both methods, with a minimum of 20 sampled cells per label for the macro summary. Neighborhood agreement uses 30 neighbors and macro-averages across reference labels. The custom batch-composition diagnostic compares local batch proportions with the eligible reference type's overall batch composition using normalized Jensen-Shannon divergence, then reports 1-divergence. It is not kBET, iLISI, accuracy or a standard benchmark aggregate. Mixing eligibility requires >=10 cells per included label/batch and >=60 cells across >=2 included batches. Fourteen reference types qualify; B cell, Ionocytes and Neutrophils_IL1R2 do not.

## Interpretation limits

- Batch and donor identifiers coincide. Mixing can remove donor biology as well as technical variation; the effects cannot be separated with this design.
- The lung object is already preprocessed and gene-selected upstream. This is not a new raw-read or full-QC analysis.
- 87.6% of nonzero entries in the provided counts layer are fractional. The [upstream tutorial documents corrected pseudocounts](https://docs.scvi-tools.org/en/1.2.2/tutorials/notebooks/scrna/harmonization.html); values are preserved without rounding. Count-model use is approximate.
- Evaluation is descriptive/transductive. Cell-level validation monitors optimization and does not test unseen-donor generalization. Reference labels are inherited annotations, not independently verified ground truth.
- One model run, no confidence intervals, no comprehensive integration benchmark, no formal doublet detection, and no clinical or disease-effect claim.
- UMAPs visualize representations; their orientations and absolute distances are not comparable. An explicit exact-neighbor CSR-matrix adapter repaired a Scanpy sparse-array compatibility failure for visualization. Model fitting, embeddings and numerical metrics were unchanged by this repair.

## Reproducibility and files

- [PBMC3k rerun notebook](notebooks/PBMC3k_Baseline.ipynb) and [earlier executed baseline](notebooks/PBMC3k_Original_Executed.ipynb).
- [Executed annotation/sensitivity notebook](notebooks/PBMC3k_Annotation_and_Robustness.ipynb).
- [Executed lung audit](notebooks/Module3A_Lung_Data_Checkpoint.ipynb) and [executed PCA/scVI comparison](notebooks/Module3B_Lung_PCA_scVI_Comparison.ipynb).
- Baseline results are in `results/`; extensions are in `results/module2/`, `results/module3a/` and `results/module3/`.
- `results/module3/` includes the small saved embedding, selection and PCA-parameter NPZ files. Model weights and the selected expression H5AD remain in a separate local artifact archive; their recorded hashes are in the artifact manifest. They are not available as repository downloads.
- Environment, configuration, source hashes, sample/split IDs, histories, per-label metrics and visualization settings are recorded alongside results. Use each notebook's own installation instructions; the root `requirements_versions.txt` records the PBMC3k recovery environment rather than a universal environment for every module.

Use a fresh Colab session for a new module. The lung notebook downloads approximately 659 MB if the source is not cached. The exact source SHA256 is checked before sampling. The original download failure was repaired by restoring the successful audit notebook's HTTP request header. For a rerun, keep the reviewed root documentation; the standalone PBMC3k script generates template documents inside a separate output directory.

The PBMC3k archived execution used pandas 3.1.1 / AnnData 0.13.4; the recovery used 2.2.3 / 0.12.6. Compared exports were identical, but H5AD binary identity across environments is not claimed. Module 3 uses a separately recorded environment.

Review scripts independently recomputed Module 2 partition metrics and Module 3 metrics from saved per-cell arrays. All six supplied Module 3 artifact hashes/sizes match their manifest. Module 3 code matches the supplied notebook including the two documented repairs, with no stored errors. The review did not deserialize model weights or independently recompute expressions from the H5AD. See the verification records in `review/`.

## Data and assistance credits

PBMC3k: [10x source dataset](https://www.10xgenomics.com/datasets/3-k-pbm-cs-from-a-healthy-donor-1-standard-1-1-0), downloaded via the unnormalized `scanpy.datasets.pbmc3k()` mirror after the original endpoint rejected a request. The baseline provenance records the actual source and hash. The dataset page states CC BY 4.0; this does not automatically license unrelated software.

Lung: [official scVI integration tutorial and dataset distribution](https://docs.scvi-tools.org/en/stable/tutorials/notebooks/scrna/harmonization.html), with study references provided upstream. The original H5AD is not redistributed here; consult upstream study/data terms for reuse. Method references: [Scanpy PBMC3k workflow](https://scanpy.readthedocs.io/en/1.11.x/tutorials/basics/clustering-2017.html) and [scVI checkpoint implementation](https://github.com/scverse/scvi-tools/blob/1.4.0/src/scvi/train/_callbacks.py).

See [Personal contribution](PERSONAL_CONTRIBUTION.md) and [Project roadmap](PROJECT_ROADMAP.txt). Code and reporting use AI assistance; execution and interpretation are attributed separately from independent methods design.
