Choose a protein and replicate under **Browse simulations**. Each analysis uses the data available for that replicate. Use the sequence or the cartoon to select a residue in interactive structure views.

## Quality control

| Analysis | What it shows |
| --- | --- |
| **Main-chain RMSD** | The deviation of the main chain from the reference structure after alignment, in nm. The time series shows how far the aligned structure moves from that reference over the run. |
| **Cα radius of gyration** | How dispersed the Cα atoms are around the center of the structure, in nm. Use the total series to follow changes in overall compactness. The other series report components around the coordinate axes. |
| **Minimum distance** | The minimum distance for each reported series, in nm. The dotted line marks the MDP interaction cutoff used for the pilot (0.9 nm). Values at or below the line warrant checking the simulation setup and the atom groups used for the calculation. |

Time axes and tooltips use **ns**. Long series may be sampled for display. The validator checks the minimum-distance cutoff using the full input series.

## Structures and residue profiles

| Analysis | What it shows |
| --- | --- |
| **Initial structure colored by AlphaFold pLDDT** | AlphaFold's per-residue confidence scores mapped onto the 0 ns starting structure. Select a residue to read its score. pLDDT describes prediction confidence for the starting model. [AlphaFold DB confidence guide](https://www.alphafold.com/faq) |
| **Cluster assignment and cluster size** | The assignment plot shows which cluster each sampled frame belongs to over time. The bar chart shows how many structures fall in each cluster. The panels display the replicate's clustering method and RMSD cutoff when curated. [GROMACS clustering guide](https://manual.gromacs.org/2024.4/onlinehelp/gmx-cluster.html) |
| **Cluster structures** | Representative structures superimposed using matching Cα atoms. Toggle representatives individually. The RMSF and accessibility overlays use the same replicate-wide residue values on every representative. Selecting a residue shows both means and standard deviations when available. |
| **Stability frames** | Playback of the sampled snapshots. The 0 ns initial structure is labeled separately. Pause playback to select a snapshot by time and inspect residues in the sequence. |
| **RMSF by residue** | The mean root-mean-square fluctuation for each residue across the available trajectory windows, in nm. Shading shows ±1 sample standard deviation across windows when at least two are available. |
| **Relative side-chain solvent accessibility** | The average relative side-chain accessibility calculated with NACCESS. The slider shows up to 20 residues at a time on a shared y-axis. Error bars show ±1 standard deviation. |

## Protein structure networks

The pilot uses PyInteraph2 with the acPSN method and default parameters. Each view describes the network or pathway data available for the selected replicate.

| Analysis | What it shows |
| --- | --- |
| **Interaction strengths** | Select a residue to see the ACPSN strength of each interaction involving it, regardless of which endpoint column contains the residue. Hover over a bar for the interaction groups and exact strength. |
| **Hubs by degree** | Residues are colored by their recorded degree, the number of incident network edges. Select a residue to read its degree and mark its Cα. |
| **Closeness and betweenness** | Node centrality scores mapped onto the sequence and structure. Closeness describes a node's network distance to other nodes. Betweenness describes how often shortest paths pass through that node. Select a residue to see its score. |
| **Edge betweenness** | Select a residue to see its incident links and their edge betweenness scores, which describe how often shortest paths pass through each edge. |
| **Mutation response** | Select a mutation to show its site and the response residues reported for it in the PSN output. Both sets are marked in the sequence and on the starting structure. |
| **Metapath** | Select either endpoint of a metapath link to see its direct partners. Pink marks the selected residue and teal marks its partners. The recurrency cutoff filters the links and the list shows each retained link's relative recurrency. |

## Simulation files and citation

The **Simulation files** section links to the Zenodo ZIP for each replicate. Use the structure or topology that matches the trajectory's atom selection and order. The **Overview** lists the study reference and Zenodo DOI when available. Cite the study that generated the simulation and use the dataset DOI to identify the files you downloaded.
