# SalBrain_2025

Code for the mediolateral and temporal (maturation) scoring of salamander pallial radial glia, and the salamander-mouse comparison, in:

> Deryckere A, Choudhary S, Lynch C, *et al.* **A conserved logic for the development of cortical layering in tetrapods.** bioRxiv (2025). https://doi.org/10.1101/2025.10.01.679862


| Figure | Content | Script | Output |
|---|---|---|---|
| Fig. 4D | Genes varying along the mediolateral score, in ten gene modules | `scripts/medio_lateral_heatmap.R` | `plots/mediolateral_heatmap.pdf` |
| Fig. 4E | Marker genes along the mediolateral score (scRNA-seq plots) | `scripts/medio_lateral_score.R` | `plots/mediolateral_score.pdf` (renamed in step 1 below) |
| Fig. 4F, left | Salamander genes varying along the maturation score | `scripts/salamander_mouse_temporal_comparison.R` | `plots/salamander_varying_genes_heatmap.pdf` |
| Fig. 4F, right | Mouse genes varying along the maturation score | `scripts/salamander_mouse_temporal_comparison.R` | `plots/mouse_varying_genes_heatmap.pdf` |
| Fig. 4G | Venn diagram of salamander and mouse varying genes | `scripts/salamander_mouse_temporal_comparison.R` | `plots/sal_mouse_varying_genes_venn.pdf` |
| Fig. 4H | *NFIA* and *ZBTB20* expression by stage | `scripts/salamander_mouse_temporal_comparison.R` | `plots/sal_mouse_example_genes_by_stage.pdf` |
| Fig. S9A | Maturation score by developmental stage (salamander) | `scripts/salamander_temporal.R` | `plots/salamander_maturation_score.pdf` |
| Fig. S9C | GO enrichment of genes shared by both species | `scripts/salamander_mouse_temporal_comparison.R` | `plots/sal_mouse_conserved_genes_GO.pdf` |



## Data

Download the objects from the [Releases](https://github.com/saketkc/SalBrain_2025/releases) page into `objects/`.

| Object | Role | Content |
|---|---|---|
| `SLCHigh.rds` | input | Salamander pallial radial glia |
| `sal.full.spatial.rds` | input | The same cells with mediolateral score, region and Ward cluster labels |
| `DiBella2021_apicalprogenitors_revlognorm.rds` | input | Mouse apical progenitors, E11-E15, from Di Bella *et al.* 2021 |
| `SLCHigh_stage_regressed_MedioLateralScored.rds` | output | Written by `medio_lateral_score.R` |
| `SalDP_temporal_scored.rds` | output | Written by `salamander_temporal.R` |
| `MouseDP_temporal_scored.rds` | output | Written by `mouse_temporal.R` |


Two small files are included in `data/`:

- `salamander_DP_genes.txt`: the 13,135 genes used in the published salamander DP analysis
- `Telley2019_temporal_genes.csv`: early and late apical progenitor genes from Telley *et al.* 2019

## Running

Run everything from the repository root, in this order:

```bash
mkdir -p objects plots tables

# 1. Mediolateral score and region labels (independent of steps 2-4)
Rscript --no-save --no-restore scripts/medio_lateral_score.R
mv Rplots.pdf plots/mediolateral_score.pdf  

# 2-3. Maturation scores
Rscript --no-save --no-restore scripts/salamander_temporal.R
Rscript --no-save --no-restore scripts/mouse_temporal.R

# 4. Salamander-mouse comparison (needs the outputs of 2 and 3)
Rscript --no-save --no-restore scripts/salamander_mouse_temporal_comparison.R

# 5. Mediolateral heatmap (uses only sal.full.spatial.rds)
Rscript --no-save --no-restore scripts/medio_lateral_heatmap.R
```


## Reproducibility notes

The published analysis ran on R 4.2. R 4.4 changed `density()`, which changes the genes sctransform samples and so every later result. `scripts/utils.R` restores the old behaviour. Source it before loading Seurat.

