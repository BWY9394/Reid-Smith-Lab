# GWAS analysis

Quick walkthrough of the lentil GWAS workflow in `GWAS.R`.

#### _Disclaimer_
This script is configured for the lentil glasshouse dataset and uses local file paths. Update the paths and input files for your environment and dataset before running it.

## Required input files

Place the input files under the working directory configured near the start of `GWAS.R`:

- `complete_lentil_genos_5_22.vcf` — genotype calls in VCF format.
- `Lentil/lentil_BLUE.csv` — phenotype data with a `Genotype` column and a `Nitrogen` treatment column. The remaining columns are used as traits.

The script imputes genotype calls with HapSelect/Beagle, flags and removes genotypes with unusually high heterozygosity (above the mean plus three standard deviations), and harmonizes genotype names between the VCF and BLUE data. Only genotypes present in both files are retained. The name-matching step removes selected punctuation and spaces, so check the generated key and matching results if your sample names may collide after normalization.

## Requirements

Use R and install the R packages loaded by the script:

```r
install.packages(c("tidyverse", "ggrepel", "cowplot", "Polychrome"))
install.packages("devtools")
devtools::install_github("jiabowang/GAPIT")
devtools::install_github("vllrs/genomicSimulation")
```

Install HapSelect from its [GitHub releases](https://github.com/wrshf7/HapSelect/releases), then install the downloaded package archive as described in the [HapSelect installation guide](https://wrshf7.github.io/HapSelect-Docs/latest/installation/). HapSelect's genotype-reading and imputation steps require its external tools, including Beagle; follow the guide for those dependencies.

## Run

1. Edit the working directory and input paths near the start of `GWAS.R`.
2. Run the script in R. It reads and imputes the VCF, filters and matches genotypes, then runs GAPIT with the FarmCPU model using 3 and 8 principal components.
3. Review the results and plots in the output locations below.

The script changes the working directory during execution. Ensure its configured project directory exists and contains the input files before starting.

**Current script note:** the results-comparison section uses `gapit_results_both`, but does not create it from `gapit_results_3` and `gapit_results_8`. Create the combined table before that section (for example, by row-binding the two tables) or execution will stop there.

## Outputs

- GAPIT results for the 3-PC run: `Lentil/GAPIT_Results/3PCA/`
- GAPIT results for the 8-PC run: `Lentil/GAPIT_Results/8PCA/`
- The script reads `GAPIT.Association.Filter_GWAS_results.csv` from each run and compares associations shared between the two PCA settings.
- Manhattan plots: `Lentil/GWAS_prelim_facets.pdf` and `Lentil/GWAS_prelim_facets.png`
- An additional plot is saved to `Figures/GWAS_Manhattan.png`; create the `Figures` directory first if it does not exist.
- The R workspace is saved as `.RData` in the configured project directory.

The Manhattan plot facets results by PCA setting, colours points by trait, uses point shape for nitrogen treatment, and marks SNPs detected in both runs for the same trait and treatment.
