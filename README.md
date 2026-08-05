# tomato-DMC-model

Reproducible R workflow and model-ready input data for the manuscript **Model-guided design of defined microbial communities reveals interactions underpinning plant growth and stress tolerance**.


## Workflow

![Overview of the predictive models and modeling workflow](figures/workflow.png)

**Figure 1.** Overview of the predictive models and modeling workflow.

## Models

- **DMC-C model:** nine-member DMC composition, tomatine, daidzein, cultivation temperature, and all pairwise interactions.
- **DMC-G model:** DMC-level orthogroup presence/absence features, tomatine, daidzein, and cultivation temperature.
- **MB models:** three separately fitted models using phylum-level, family-level, or PICRUSt2-predicted KEGG pathway profiles, together with tomatine, daidzein, and cultivation temperature.

## Included data

This repository contains the historical input tables needed to reconstruct all model inputs:

- plant phenotype and DMC composition metadata;
- the 16S-specific metadata used to select and order MB-model samples;
- OrthoFinder orthogroup gene counts for the nine DMC strains;
- phylum-level and family-level root microbiome count tables;
- a pre-filtered PICRUSt2 KEGG pathway abundance table.

Compact model-ready tables are also included or can be regenerated with the preprocessing scripts.

## Repository structure

```text
scripts/00_prepare_model_samples.R
scripts/01_prepare_dmc_g_features.R
scripts/02_prepare_mb_features.R
scripts/03_fit_dmc_c_and_dmc_g_models.R
scripts/04_fit_mb_models.R
data/raw/
data/processed/
results/
```

## Key reconstruction details

- The original quality-control and normalization rules produce **301 plants**.
- `T2-2_New` in the raw metadata is renamed `Pse_T2-2` in processed data.
- `Beni17` is renamed `Sph_RC1`.
- R25 is normalized using the R24 control mean, and R29 using the R30 control mean, matching the historical script.
- The DMC-G model uses one representative orthogroup for each unique presence/absence pattern across the nine strains.
- MB samples are reconstructed directly from `metadata_16S_r.txt`; taxonomy and KEGG tables are aligned by exact sequencing `sample-id`, not by KU number alone.
- Taxonomic MB features are retained when detected in more than 15 of the 301 samples, matching the historical code.
- The KEGG pathway table was pre-filtered before export and is not filtered again in this workflow.
- Box-Cox parameters are estimated from the training partition only, and the 70:30 split is repeated 50 times.
- The same split seed gives the same plant training/test partition across model types.

## Requirements

R packages:

```r
install.packages(c("caret", "glmnet"))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("microbiome")
```

Record final R and package versions before archival release, preferably with `renv::snapshot()` or `sessionInfo()`.

## Running the workflow

Each script is self-contained. No separate helper-function file needs to be sourced. Run the following commands from the repository root:

```r
source("scripts/00_prepare_model_samples.R")
source("scripts/01_prepare_dmc_g_features.R")
source("scripts/02_prepare_mb_features.R")
source("scripts/03_fit_dmc_c_and_dmc_g_models.R")
source("scripts/04_fit_mb_models.R")
```

Run script 02 to reconstruct `mb_model_samples.csv`, align all feature tables to the exact 16S sequencing sample order, and generate the CLR-transformed model inputs before fitting the MB models. Users interested only in the DMC-C and DMC-G models may begin with script 03.

## MB model variants

The historical analysis fitted the microbiome-derived profiles separately rather than combining phylum, family, and KEGG features into a single predictor matrix:

- `MB-Phylum` uses `mb_phylum_clr.csv`;
- `MB-Family` uses `mb_family_clr.csv`;
- `MB-KEGG` uses `mb_kegg_pathway_clr.csv`.

## Why processed inputs are included

Publishing both raw inputs and compact model-ready tables makes the workflow auditable while allowing users to reproduce model fitting without repeating historical preprocessing. The preprocessing scripts document how each processed table was generated.

## Citation

If you use this repository, please cite:

Yamazaki, S., Nakayasu, M., Kanai, K., et al. tomato-DMC-model (Version 1.0.0). Zenodo.
https://doi.org/10.5281/zenodo.21799810

## License

MIT License.
