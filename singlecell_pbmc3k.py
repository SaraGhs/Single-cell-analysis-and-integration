"""PBMC3k baseline analysis extracted from the reviewed notebook. Run in a separate working directory."""

from pathlib import Path
import io,json,csv,hashlib,tarfile,platform,zipfile
from urllib.request import urlopen
from importlib.metadata import version
from datetime import datetime,timezone
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import sparse
import scanpy as sc
from sklearn.metrics import adjusted_rand_score

ROOT=Path('singlecell_pbmc3k_project')
DATA=ROOT/'data';RESULTS=ROOT/'results';ARTIFACTS=ROOT/'artifacts'
for p in [DATA,RESULTS,ARTIFACTS]:p.mkdir(parents=True,exist_ok=True)
CONFIG=dict(seed=42,min_genes=200,max_genes=2500,max_mito_percent=5.0,
    min_cells_per_gene=3,normalization_target=10000,n_highly_variable_genes=2000,
    pca_components=50,neighbor_pcs=30,n_neighbors=10,
    primary_leiden_resolution=0.5,sensitivity_resolutions=[0.3,0.8])
np.random.seed(CONFIG['seed'])
sc.settings.verbosity=1
environment=dict(python=platform.python_version(),packages={p:version(p) for p in
    ['scanpy','anndata','numpy','pandas','scipy','scikit-learn','matplotlib','igraph','leidenalg']},
    reproducibility='Record versions and seeds; exact clusters can change across environments.')
(RESULTS/'environment.json').write_text(json.dumps(environment,indent=2))
(RESULTS/'config.json').write_text(json.dumps(CONFIG,indent=2))
print(json.dumps(environment,indent=2))
print('CHECKPOINT 1: environment recorded; no analysis results claimed yet')

SOURCE_PAGE='https://www.10xgenomics.com/datasets/3-k-pbm-cs-from-a-healthy-donor-1-standard-1-1-0'
DOWNLOAD_URL='https://falexwolf.de/data/pbmc3k_raw.h5ad'
sc.settings.datasetdir=DATA
try:
    adata_raw=sc.datasets.pbmc3k()
except Exception as exc:
    raise RuntimeError(f'PBMC3k raw-mirror download/read failed: {type(exc).__name__}: {exc}') from exc
downloaded_file=DATA/'pbmc3k_raw.h5ad'
assert downloaded_file.exists(), 'Expected the documented raw H5AD cache file.'
assert adata_raw.shape==(2700,32738), f'Unexpected PBMC3k raw shape: {adata_raw.shape}'
adata_raw.var_names_make_unique()
assert adata_raw.obs_names.is_unique and adata_raw.var_names.is_unique
assert sparse.issparse(adata_raw.X)
values=adata_raw.X.data
assert np.isfinite(values).all() and (values>=0).all()
assert np.allclose(values,np.round(values)), 'Expected nonnegative count values.'
adata_raw.var['mt']=adata_raw.var_names.str.startswith('MT-')
assert int(adata_raw.var['mt'].sum())>0,'No mitochondrial genes found; review gene naming.'
sc.pp.calculate_qc_metrics(adata_raw,qc_vars=['mt'],percent_top=None,log1p=False,inplace=True)
adata_raw.obs.to_csv(RESULTS/'raw_cell_qc.csv',index_label='barcode')
provenance=dict(dataset='10x PBMC3k unnormalized counts in Scanpy raw H5AD format',source_page=SOURCE_PAGE,
    download_url=DOWNLOAD_URL,loader='scanpy.datasets.pbmc3k',
    distribution='Raw-count H5AD mirror referenced in Scanpy 1.11.5 source; not the processed dataset.',
    license='CC BY 4.0 as stated on the 10x dataset page',
    study='One healthy human donor; a single PBMC sample',
    downloaded_file_sha256=hashlib.sha256(downloaded_file.read_bytes()).hexdigest(),
    raw_cells=int(adata_raw.n_obs),raw_genes=int(adata_raw.n_vars),
    starting_point='Filtered UMI count matrix, not FASTQ processing',
    retrieved_at_utc=datetime.now(timezone.utc).isoformat())
(RESULTS/'data_provenance.json').write_text(json.dumps(provenance,indent=2))
print('Raw cells:',adata_raw.n_obs,'Raw genes:',adata_raw.n_vars)
print('Mitochondrial genes:',int(adata_raw.var['mt'].sum()))
print('CHECKPOINT 2: sparse count matrix and source provenance recorded')

fig,axes=plt.subplots(1,3,figsize=(15,4))
axes[0].hist(adata_raw.obs['n_genes_by_counts'],bins=60)
axes[0].axvline(CONFIG['min_genes'],color='red',linestyle='--')
axes[0].axvline(CONFIG['max_genes'],color='red',linestyle='--')
axes[0].set_xlabel('Genes detected per cell');axes[0].set_ylabel('Cell count')
axes[1].hist(adata_raw.obs['total_counts'],bins=60)
axes[1].set_xlabel('Total UMI counts per cell')
axes[2].hist(adata_raw.obs['pct_counts_mt'],bins=60)
axes[2].axvline(CONFIG['max_mito_percent'],color='red',linestyle='--')
axes[2].set_xlabel('Mitochondrial count percentage')
fig.tight_layout();fig.savefig(RESULTS/'raw_qc_histograms.png',dpi=160);plt.show()
fig,ax=plt.subplots(figsize=(6,5))
plot=ax.scatter(adata_raw.obs['total_counts'],adata_raw.obs['n_genes_by_counts'],
    c=adata_raw.obs['pct_counts_mt'],s=5,cmap='viridis')
ax.set_xlabel('Total UMI counts');ax.set_ylabel('Genes detected')
fig.colorbar(plot,ax=ax,label='Mitochondrial count percentage')
fig.tight_layout();fig.savefig(RESULTS/'raw_qc_scatter.png',dpi=160);plt.show()
print('Reference QC settings:',{k:CONFIG[k] for k in ['min_genes','max_genes','max_mito_percent','min_cells_per_gene']})
print('CHECKPOINT 3: pause and review raw QC before applying thresholds')

qc=adata_raw.obs
flags=pd.DataFrame(index=adata_raw.obs_names)
flags['too_few_genes']=qc['n_genes_by_counts']<CONFIG['min_genes']
flags['too_many_genes']=qc['n_genes_by_counts']>=CONFIG['max_genes']
flags['high_mitochondrial_fraction']=qc['pct_counts_mt']>=CONFIG['max_mito_percent']
flags['retained']=~flags.any(axis=1)
flags.to_csv(RESULTS/'cell_filter_flags.csv',index_label='barcode')
adata=adata_raw[flags['retained'].to_numpy()].copy()
assert adata.n_obs>=100,'Unexpectedly few retained cells; review QC rather than loosening thresholds silently.'
sc.pp.filter_genes(adata,min_cells=CONFIG['min_cells_per_gene'])
assert adata.n_vars>100
adata.layers['counts']=adata.X.copy()
sc.pp.normalize_total(adata,target_sum=CONFIG['normalization_target'])
assert np.allclose(np.asarray(adata.X.sum(axis=1)).ravel(),CONFIG['normalization_target'],rtol=1e-4)
sc.pp.log1p(adata)
adata.raw=adata.copy()
summary=dict(raw_cells=int(adata_raw.n_obs),raw_genes=int(adata_raw.n_vars),
    retained_cells=int(adata.n_obs),retained_genes=int(adata.n_vars),
    removed_cells=int(adata_raw.n_obs-adata.n_obs),
    removed_genes=int(adata_raw.n_vars-adata.n_vars),
    individual_flags={c:int(flags[c].sum()) for c in flags.columns if c!='retained'},
    note='Individual removal flags can overlap; do not sum them as separate excluded cells.',
    doublet_detection_performed=False,batch_integration_performed=False)
(RESULTS/'qc_summary.json').write_text(json.dumps(summary,indent=2))
print(json.dumps(summary,indent=2))
print('CHECKPOINT 4: filtered counts preserved and normalization checks passed')

sc.pp.highly_variable_genes(adata,flavor='seurat',n_top_genes=CONFIG['n_highly_variable_genes'])
adata.var.to_csv(RESULTS/'gene_features.csv',index_label='gene')
representation=adata[:,adata.var['highly_variable']].copy()
sc.pp.scale(representation,max_value=10)
n_components=min(CONFIG['pca_components'],representation.n_obs-1,representation.n_vars-1)
assert n_components>=3
sc.tl.pca(representation,n_comps=n_components,svd_solver='arpack',random_state=CONFIG['seed'])
adata.obsm['X_pca']=representation.obsm['X_pca'].copy()
adata.uns['pca']=representation.uns['pca'].copy()
n_neighbor_pcs=min(CONFIG['neighbor_pcs'],n_components)
sc.pp.neighbors(adata,n_neighbors=CONFIG['n_neighbors'],n_pcs=n_neighbor_pcs,
    use_rep='X_pca',random_state=CONFIG['seed'])
sc.tl.umap(adata,random_state=CONFIG['seed'])
assert np.isfinite(adata.obsm['X_pca']).all() and np.isfinite(adata.obsm['X_umap']).all()
fig,ax=plt.subplots(figsize=(6,4))
ax.plot(np.arange(1,n_components+1),representation.uns['pca']['variance_ratio'],marker='.')
ax.set_xlabel('Principal component');ax.set_ylabel('Explained variance ratio')
fig.tight_layout();fig.savefig(RESULTS/'pca_variance.png',dpi=160);plt.show()
print('Highly variable genes:',representation.n_vars,'PCA components:',n_components,'Neighbor PCs:',n_neighbor_pcs)
print('CHECKPOINT 5: PCA, neighborhood graph and UMAP computed')

sc.tl.leiden(adata,resolution=CONFIG['primary_leiden_resolution'],key_added='leiden',
    flavor='igraph',directed=False,n_iterations=2,random_state=CONFIG['seed'])
assert adata.obs['leiden'].nunique()>1,'Only one cluster found; stop before marker ranking.'
sensitivity=[dict(resolution=CONFIG['primary_leiden_resolution'],
    clusters=int(adata.obs['leiden'].nunique()),agreement_with_primary_ari=1.0)]
for resolution in CONFIG['sensitivity_resolutions']:
    key='leiden_res_'+str(resolution).replace('.','_')
    sc.tl.leiden(adata,resolution=resolution,key_added=key,flavor='igraph',
        directed=False,n_iterations=2,random_state=CONFIG['seed'])
    sensitivity.append(dict(resolution=resolution,clusters=int(adata.obs[key].nunique()),
        agreement_with_primary_ari=float(adjusted_rand_score(adata.obs['leiden'],adata.obs[key]))))
pd.DataFrame(sensitivity).to_csv(RESULTS/'resolution_sensitivity.csv',index=False)
counts=adata.obs['leiden'].value_counts().sort_index()
counts.rename_axis('cluster').rename('cells').to_csv(RESULTS/'cluster_sizes.csv')
fig=sc.pl.umap(adata,color=['leiden','n_genes_by_counts','pct_counts_mt'],
    return_fig=True,show=False,wspace=0.4)
fig.savefig(RESULTS/'umap_clusters_and_qc.png',dpi=160,bbox_inches='tight');plt.show()
print(counts.to_string());print(pd.DataFrame(sensitivity).to_string(index=False))
print('CHECKPOINT 6: primary clusters and descriptive sensitivity recorded')

sc.tl.rank_genes_groups(adata,groupby='leiden',reference='rest',use_raw=True,
    method='wilcoxon',tie_correct=True,pts=True,key_added='cluster_markers')
markers=sc.get.rank_genes_groups_df(adata,group=None,key='cluster_markers')
markers.groupby('group',observed=True,sort=False).head(100).to_csv(RESULTS/'top100_markers_per_cluster.csv',index=False)
markers.groupby('group',observed=True,sort=False).head(10).to_csv(RESULTS/'top10_markers_per_cluster.csv',index=False)
panel={'T-cell-associated':['CD3D','CD3E','TRAC'],
       'B-cell-associated':['MS4A1','CD79A'],
       'Cytotoxic-associated':['NKG7','GNLY'],
       'Myeloid-associated':['LYZ','LST1'],
       'FCGR3A-associated':['FCGR3A','MS4A7'],
       'Platelet-associated':['PPBP','PF4'],
       'DC-associated':['FCER1A','CST3']}
available={k:[g for g in genes if g in adata.raw.var_names] for k,genes in panel.items()}
available={k:v for k,v in available.items() if v}
assert available
(RESULTS/'marker_panel.json').write_text(json.dumps(available,indent=2))
dotplot=sc.pl.dotplot(adata,available,groupby='leiden',use_raw=True,
    return_fig=True,show=False)
dotplot.savefig(str(RESULTS/'marker_dotplot.png'),dpi=160,bbox_inches='tight');dotplot.show()
annotation_review=pd.DataFrame({'cluster':counts.index.astype(str),'cells':counts.to_numpy(),
    'annotation_status':'Unassigned; marker evidence requires review'})
annotation_review.to_csv(RESULTS/'annotation_review.csv',index=False)
print(markers.groupby('group',observed=True,sort=False).head(5)[['group','names','scores']].to_string(index=False))
print('CHECKPOINT 7: exploratory markers saved; no confirmed cell-type labels assigned')

adata.obs.to_csv(RESULTS/'retained_cell_metadata.csv',index_label='barcode')
h5ad=ARTIFACTS/'pbmc3k_processed.h5ad'
adata.write_h5ad(h5ad,compression='gzip')
artifact_record=dict(file_name=h5ad.name,bytes=h5ad.stat().st_size,
    sha256=hashlib.sha256(h5ad.read_bytes()).hexdigest(),
    included_in_lightweight_zip=False,reason='Processed matrix stored separately; notebook regenerates it.')
(RESULTS/'artifact_manifest.json').write_text(json.dumps(artifact_record,indent=2))
checks=dict(counts_layer_preserved='counts' in adata.layers,
    raw_slot_contains_full_log_normalized_genes=adata.raw.n_vars==adata.n_vars,
    finite_pca=bool(np.isfinite(adata.obsm['X_pca']).all()),
    finite_umap=bool(np.isfinite(adata.obsm['X_umap']).all()),
    cluster_cell_counts_sum_to_retained=int(counts.sum())==adata.n_obs,
    final_cells=int(adata.n_obs),final_genes=int(adata.n_vars),
    primary_clusters=int(adata.obs['leiden'].nunique()),
    supervised_accuracy_computed=False,confirmed_cell_type_annotation=False,
    batch_integration_performed=False,doublet_detection_performed=False)
(RESULTS/'checks.json').write_text(json.dumps(checks,indent=2))
readme=f'''# Single-Cell Analysis and Integration

## Current module: PBMC3k exploratory baseline

An educational Scanpy portfolio implementation using a public count matrix from one healthy donor. This is a new public-data workflow, not a claim that the original coursework template was previously executed on these data. Code and reporting use AI assistance.

## One project, incremental milestones
This repository develops one coherent analysis through reviewed milestones. The current notebook implements the PBMC3k baseline; the results below belong only to that module. Annotation/robustness and multi-sample scVI integration are planned extensions, not completed results. See PROJECT_ROADMAP.txt for scope and milestone criteria. Multiple focused notebooks will remain part of this one project.

## Data
10x Genomics PBMC3k, Cell Ranger 1.1.0 filtered gene-barcode matrix.
Source: {SOURCE_PAGE}
Dataset licence: CC BY 4.0 as stated by 10x. Raw count files are not redistributed.
Starting dimensions: {adata_raw.n_obs} cells by {adata_raw.n_vars} genes.
This workflow starts from a filtered count matrix, not raw reads or alignment.

## Methods and output
Recorded cell and gene QC, raw-count retention, library-size normalization to {CONFIG['normalization_target']} counts, log1p transformation, highly variable genes, scaled HVG PCA, neighbor graph, UMAP, Leiden clustering and exploratory marker ranking.
Retained: {adata.n_obs} cells and {adata.n_vars} genes.
Primary resolution: {CONFIG['primary_leiden_resolution']}; primary clusters: {adata.obs['leiden'].nunique()}.
All thresholds and versions are in results/config.json and results/environment.json.
The full gene set remains available for marker ranking. Original retained counts are in the counts layer; .raw contains log-normalized expression, not original counts.

![Raw QC](results/raw_qc_histograms.png)
![Clusters and QC](results/umap_clusters_and_qc.png)
![Marker panel](results/marker_dotplot.png)

## Interpretation and limitations
This is one sample from one donor. No disease/control comparison, donor-level inference, batch integration or formal doublet detection was performed. QC thresholds are documented choices, not universal biology. UMAP geometry and cluster count are not classification accuracy. Resolution ARI measures partition agreement, not truth-label accuracy.
Marker statistics describe associations in the same data used to form clusters and are not independent confirmation of cell identity. The marker panel supports review, not automatic validated annotation. No confirmed cell-type labels are assigned in this version.

## Reproducibility
Use the executed notebook with the recorded package versions, seed and configuration. The companion script can regenerate the analysis. CPU is sufficient; exact results may vary across versions. The processed H5AD is in artifacts/ and excluded from the lightweight review ZIP; its size/hash are in results/artifact_manifest.json.

## Sources and contribution
10x source above; Scanpy preprocessing tutorial: https://scanpy.readthedocs.io/en/stable/tutorials/basics/clustering.html
PBMC reference workflow: https://scanpy.readthedocs.io/en/stable/tutorials/basics/clustering-2017.html
This AI-assisted starter implements a new public-data analysis related to earlier coursework. Personal execution, modifications and interpretation should be documented from the actual run before final publication.
'''
(ROOT/'README.md').write_text(readme,encoding='utf-8')
(ROOT/'.gitignore').write_text('data/\nartifacts/\n__pycache__/\n.ipynb_checkpoints/\n*.zip\n')
(ROOT/'requirements_versions.txt').write_text('\n'.join(f'{k}=={v}' for k,v in environment['packages'].items())+'\n')
contribution=ROOT/'PERSONAL_CONTRIBUTION.md'
if not contribution.exists():contribution.write_text('# Personal Contribution\n\nThis analysis uses an AI-assisted public-data starter. Describe the actual execution, decisions and interpretation after reviewing the results; unrecorded independent design is not claimed.\n',encoding='utf-8')
(ROOT/'PROJECT_ROADMAP.txt').write_text('SINGLE-CELL ANALYSIS AND INTEGRATION\nOne repository, incremental milestones\n\nSuggested repository name: single-cell-analysis-and-integration\nCurrent status: planning and baseline starter preparation. No new single-cell\nanalysis result or integration result has been verified yet.\n\nProject question\nHow do documented preprocessing choices, marker review and multi-sample\nintegration influence interpretable single-cell representations?\n\nMilestone 1 \u2014 PBMC3k exploratory baseline \u2014 target release v0.1\nImplementation: starter available; execution and output review pending.\nRun the current notebook through raw QC, reviewed filtering, count preservation,\nnormalization, HVG/PCA, neighbor graph, UMAP, Leiden and marker exploration.\nFirst checkpoint: code cells 1-4 only; review raw QC before filtering.\nDeliverables: executed notebook, provenance, configuration, QC tables/plots,\ncluster sizes, marker tables, environment and limitations.\nCommit and publish this milestone only after reviewing the actual outputs.\nKeep cell-type assignments unconfirmed at this baseline stage.\n\nMilestone 2 \u2014 Annotation and robustness \u2014 target release v0.2\nStatus: planned; not implemented or executed as an extension yet.\nUse the retained PBMC3k counts, marker evidence and metadata from milestone 1.\nAssess plausible cell identities from multiple markers and an appropriate\nreference. Keep uncertain or mixed groups labelled unresolved.\nAssess sensitivity to a small prespecified set of QC, PCA and clustering choices.\nThe starter already reports a limited resolution comparison; this extension\nwill expand and interpret it, rather than claim a second independent result.\nDeliverables: annotation evidence table with confidence/uncertainty, reference\ncitations, annotated figures and robustness report. No ground-truth accuracy\nclaim unless independently labelled evaluation data genuinely support it.\nPublish in the same repository after review.\n\nMilestone 3 \u2014 Multi-sample integration with scVI \u2014 target release v0.3\nStatus: planned; dataset selection and code preparation pending.\nSelect accessible public raw-count data with genuine multiple samples/batches,\nclear donor/sample/technology metadata, usable provenance and a manageable size.\nDo not create artificial batch labels from PBMC3k merely to claim correction.\nThis module will use a separate multi-sample dataset; it does not turn the\nsingle-donor baseline into a multi-donor experiment.\nCompare an unintegrated baseline against scVI integration, evaluating technical\nmixing together with preservation of supported biological structure.\nSplit/tune/evaluate according to the chosen question and donor design; do not\ntreat individual cells as independent donor replicates or chase prettier UMAPs.\nRecord counts, choices, model settings, actual results, failure modes and cost.\nThe earlier MNIST VAE is conceptual preparation; scVI uses a different model\nsuited to single-cell count data, not MNIST weights applied to expression.\nPublish this module in the same repository after review, with explicit data scope.\n\nMilestone 4 \u2014 Consolidated final report \u2014 target release v1.0\nStatus: planned; depends on completed and reviewed earlier milestones.\nOne concise root README, linked methods/results for each module, a clear\ncontribution statement, reproducibility instructions, data/assistance credits\nand a synthesis of what was actually learned and what remains uncertain.\nConsolidate the completed work into one resume project with one or two selected\nbullets tailored to the job. Do not list every notebook as a separate project.\n\nPublication structure\nUse one repository with a short root README and linked module notebooks.\nKeep baseline and multi-sample data clearly separated, with corresponding\nresults folders, environment records and configurations.\nOne project may contain several focused notebooks; no giant notebook is required.\nKeep raw datasets and large processed objects outside normal Git uploads.\nRecord optional release tags only for milestones that are actually complete.\nAll publication content remains English; the personal learning guide is Persian.\n\nScope control\nRNA velocity, perturbation prediction, spatial analysis and donor-level disease\ncomparisons are not part of this committed roadmap. Add a module only when it\nanswers the shared question with suitable data and a feasible evaluation.\nNeither three finished modules nor any performance improvement is promised.\n',encoding='utf-8')
bundle=Path('singlecell_pbmc3k_results.zip')
with zipfile.ZipFile(bundle,'w',zipfile.ZIP_DEFLATED) as z:
    for p in ROOT.rglob('*'):
        if p.is_file() and DATA not in p.parents and ARTIFACTS not in p.parents:
            z.write(p,p.relative_to(ROOT))
print(json.dumps(checks,indent=2))
print('Review ZIP:',bundle.name)
print('Processed AnnData kept separately:',str(h5ad),'- bytes:',h5ad.stat().st_size)
print('Also download the executed notebook: File > Download > Download .ipynb')
try:
    from google.colab import files
    files.download(str(bundle))
except ImportError:print('Local execution: collect the ZIP from the working directory.')