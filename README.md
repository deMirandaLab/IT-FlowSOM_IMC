# Immunogenomics imaging mass cytometry analysis workflow
## Overview
The scripts in this repository were developed for the downstream analysis of Imaging Mass Cytometry (IMC) data.
In short, the workflow encompasses the following steps:

1. Combining cell-level data from cell segmentation output csv files with sample metadata
2. Phenotyping using iterative FlowSOM clustering as described in Ijsselsteijn _et al_, biorxiv, 2026
3. Phenotype quality control
4. Downstream abundance plotting:
   - phenotype abundance graphs & heatmaps
   - marker positivity within cell type graphs & heatmaps
5. Spatial analyses
   - direct cell-cell neighbourhoods
   - spatial neighbourhood hubs from [Schurch _et al_](https://www.sciencedirect.com/science/article/pii/S0092867420308709)

See the [documentation](docs/IT_FlowSOM_IMC_documentation.pdf) for detailed step by step explanation and instructions of the different scripts

![workflow overview](docs/IMC_workflow_IT-FlowSOM.png)

<br>

## Software used before this workflow
- File conversion: MCD-viewer or PINT
- Data normalisation: [PENGUIN](https://github.com/deMirandaLab/PENGUIN)
- Cell segmentation: [MESMER/DeeCcell](https://github.com/vanvalenlab/deepcell-tf)
- Analysis: [This repo](https://github.com/deMirandaLab/IT-FlowSOM_IMC)

The tools outlined above are routinely used within the de Miranda Lab and were therefore also used during development of this workflow.. Thus, script [01_File_merging_mesmer.R](scripts/01_File_merging_mesmer.R) assumes that MESMER output files are available as exemplified in [example_data/input](example_data/input). 
Of course, data preprocessing can be performed with your preferred IMC preprocessing tools but when using other cell segmentation approaches, the [01_File_merging_mesmer.R](scripts/01_File_merging_mesmer.R) script should be adapted to utilize these files to create the [input dataframe](output/01_all_cells_no_metadata.RData) for  downstream analyses. 

## Requirements
- R >= 4.3
- FlowSOM
- imcRtools
- SpatialExperiment

Package installation and version management are found in "renv.lock"

## Getting started
1. Clone the repository
2. Install renv:
```r
install.packages("renv")
renv::restore()
```
3. Follow the steps in the [documentation](docs/IT_FlowSOM_IMC_documentation.pdf)


## Example data
### input
- example cell segmentation files used as input for [01_File_merging_mesmer.R](scripts/01_File_merging_mesmer.R)
  
### output
- [01_all_cells_no_metadata.RData](example_data/output/01_all_cells_no_metadata.RData): example output file from [01_File_merging_mesmer.R](scripts/01_File_merging_mesmer.R)
- [01_sample_info.csv](example_data/output/01_sample_info.csv): example output file from [01_File_merging_mesmer.R](scripts/01_File_merging_mesmer.R)
- [05_all_cells_final.R](example_data/output/05_all_cells_final.RData): example final output file containing all phenotyped files from [05_Major_minor_phenotype_assignment.R](scripts/05_Major_minor_phenotype_assignment.R)


## Acknowledgements
The following excellent mass cytometry analysis tools are used in this workflow:

[FlowSOM](https://bioconductor.org/packages/release/bioc/html/FlowSOM.html) developed by Van Gassen _et al_.

[imcRtools](https://bioconductor.org/packages/release/bioc/html/imcRtools.html) developed by Windhager _et al_.


## Citation
If you use this workflow, please cite:

*Citation will be added upon publication.*

In addition, please cite the software packages used by this workflow, including FlowSOM and imcRtools.

## License
Developed at Leiden University Medical Center and released under the GNU General Public License v3.0 (GPL-3.0).
