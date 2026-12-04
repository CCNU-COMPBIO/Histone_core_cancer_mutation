# Source Data

This directory contains raw and processed data underlying the mutation, energetics, clustering, and molecular dynamics analyses.

## Subdirectories

- [Energetically_important_sites_data](./Energetically_important_sites_data/) - Raw and processed alanine-scanning data used to identify energetically important sites.
- [Histone_mutation_data](./Histone_mutation_data/) - Curated mutation datasets for the core regions of histones.
- [Jaccard_similarity_analysis](./Jaccard_similarity_analysis/) - Jaccard similarity matrices and sub-cluster overlap data.
- [MMGBSA_calculation](./MMGBSA_calculation/) - MM/GBSA binding free-energy estimates and replicate-level data.
- [RMSD_analysis](./RMSD_analysis/) - RMSD time-series data.
- [RMSF_analysis](./RMSF_analysis/) - Raw and processed per-residue RMSF data.
- [SASA_calculation](./SASA_calculation/) - Per-residue solvent-accessible surface area (SASA) data for individual histone chains.
- [hbond_analysis](./hbond_analysis/) - Interfacial and residue-specific hydrogen-bond data.
- [unwrapping_alalysis](./unwrapping_alalysis/) - Terminal DNA unwrapping and histone-DNA contact data.

## Notes

- The corresponding analysis scripts are provided in [`../Scripts_for_analyses/`](../Scripts_for_analyses/).
- Full molecular dynamics trajectories and topology files are not stored in this directory; they are archived at Bio4D Bank: <https://doi.org/10.12488/xs1wj-a4a27>.
