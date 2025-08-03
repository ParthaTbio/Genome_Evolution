# Genome_Evolution
This repository contains the source code and datasets used in the article: 
“Eukaryotes evade information storage‑replication rate trade‑off with endosymbiont assistance leading to larger genomes” 
by Parthasarathi Sahu, Sashikanta Barik, Koushik Ghosh &amp; Hemachander Subramanian (arXiv:2502.21125).

## Primary Simulation Code (GenomeEvolution.m)

### Description:
The core simulation implements the theoretical model of genome evolution.

It captures:

Information storage vs replication speed trade-off

Role of multiple replication origins

Selection pressures leading to genome size divergence

### Contents:

GenomeEvolution.m – main script for running simulations

functions/ – helper functions for mutation, selection, replication-origin dynamics

results/ – stores simulation outputs (Length of each sequence of each sequence pool of each generation of each run)
Also generates the plots of variation of average genome size and the selection pressure (gamma) over generations. 


### Checklists: 

Make sure you have checked the input parameters of the code (input section of the code)

# Correlation Analyses 

## Genome Size and Organelle Count Correlation

### Description:

Examines the relationship between the number of organelles (e.g., mitochondria, chloroplasts) and nuclear genome size across various species.
Provides empirical support for the model's prediction that additional organelles allow more replication origins, enabling genome expansion.

### Contents:

OrganellePGLSplot.m - main script for correlating DNA content and organelle content

Tree.nwk - phylogenetic tree for the organism used in the analysis

Data_Genome_length_evolution_ploidy.xlsx - Contains the nuclear DNA content and organelle count data with references

## Genome Size and S-Phase Time Correlation

### Description:

Examines the relationship between S-phase time and nuclear genome size across various species.

Provides empirical support for the model's inclusion of replication time as a selection pressure.

### Contents:

PGLScellCycle.m - main script for correlating DNA content and S-Phase time

TreeCellCycle.nwk - phylogenetic tree for the organism used in the analysis

CellCycleTime2.xlsx - Contains the nuclear DNA content and S-Phase duration, and Cell cycle time provided by Avraham Greenberg et al. (2022)



## Cell Doubling Time vs RY-skew – Correlation (DoublingTime_RYskew)

### Description:

Studies the correlation between cell doubling time and RY (purine-pyrimidine) skew in genomes.

Uses maximum local RY-disparity normalized by sequence length as the skew metric.

Demonstrates how RY-skew affects replication speed in support of the Assymetric Cooerativity Model.

### Contents:

SkewCorrOLS.m – correlation and figure generation script

DoubleTimeDisparityMax.xlsx – dataset with doubling times and maximum local RY-disparity

ExtractMaximumDisparity.m - code to compute maximum local RY-disparity in each genome of the data set

### Checklists: 

Make sure that the MyColor.m function is in the same folder, as it uses a customized color for plot generation

If you want to compute the maximum local RY-disparity of each sequence (which is already in the DoubleTimeDisparityMax.xlsx  data file) from sequence data, then make sure you have downloaded the sequence data and stored them in a folder with each sequence named as their accession number, and replace the folder path ('D:\ThinkLab\Data\Genome length Evolution\SeqData') accordingly in the code

## Citation

@article{sahu2025eukaryotes,
  title={Eukaryotes evade information storage-replication rate trade-off with endosymbiont assistance leading to larger genomes},
  author={Sahu, Parthasarathi and Barik, Sashikanta and Ghosh, Koushik and Subramanian, Hemachander},
  journal={arXiv preprint arXiv:2502.21125},
  year={2025}
}


## Contact

For questions or collaborations, contact Parthasarathi Sahu

Email: partha.d4e3@gmail.com

