# Scripts for Analyses

This directory contains modular analysis scripts organized by computational task. Each subdirectory contains scripts and auxiliary files for a specific type of analysis.

## Subdirectories

- [Cluster_analysis](./Cluster_analysis/) - Clustering analysis of energetically important residues and mutational hotspots.
- [Energetically_important_sites_analysis](./Energetically_important_sites_analysis/) - Identification and distribution analysis of energetically important residues.
- [Histone_mutation_analysis](./Histone_mutation_analysis/) - Analysis of histone mutations in core regions, including mutation frequencies and charge changes.
- [Jaccard_similarity_analysis](./Jaccard_similarity_analysis/) - Jaccard similarity analysis of residue sets and sub-clusters.
- [MMGBSA_calculation](./MMGBSA_calculation/) - MM/GBSA binding free-energy calculations for histone-histone and histone-DNA interfaces.
- [RMSD_analysis](./RMSD_analysis/) - Root-mean-square deviation (RMSD) analysis and plotting.
- [RMSF_analysis](./RMSF_analysis/) - Per-residue root-mean-square fluctuation (RMSF) analysis and plotting.
- [SASA_calculation](./SASA_calculation/) - Solvent-accessible surface area (SASA) calculations.
- [hbond_analysis](./hbond_analysis/) - Analysis of interfacial and residue-specific hydrogen bonds.
- [unwrapping_alalysis](./unwrapping_alalysis/) - Analysis of terminal DNA unwrapping and histone-DNA contacts.

## Notes

- Input data are provided in [`../Source_data/`](../Source_data/).
- Simulation setup files are provided in [`../Simulation_set_up/`](../Simulation_set_up/).
