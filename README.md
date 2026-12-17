Protein Whisper — Interactive Proteome Conformation Dynamics Explorer

Protein Whisper is an interactive Streamlit application for visualizing protein conformational changes, solubility, and total abundance using TMT-LiP–MS–based structural proteomics.
It integrates:

  AlphaFold structural models
  
  Peptide-level conformation metrics
  
  Protein-level abundance (soluble / pellet / total)
  
  Interactive 3D visualization with 3Dmol.js and Mol*
  
  Volcano plots for conformation changes
  
  Dynamic peptide highlighting
  
  Peptide coloring by direction of change (purple = less PK-accessible, blue = more PK-accessible, as in the figures of the study), as a fold-change heatmap, or by peptide type

  Result summaries: how many peptides of a protein change in PK accessibility, in which direction, and what that means

  Linear peptide map: peptides drawn along the sequence over the protein domains (InterPro)

  Compare page: one protein in all stress conditions at once (summary table, peptide maps on one residue axis, peptides shared between comparisons, two structures side by side)

  PN Machinery page: the peptide data on the human structures of the proteostasis network (PN) machinery used in the study (HSP90, TRiC, 26S proteasome and collided ribosome; 11 models in `complexes/`), drawn as in Figure 2 of the study (transparent surface with opaque patches for the changed peptides; structures loaded from the RCSB PDB) or as light ribbons, with the C. elegans–human orthologue mapping

  Tutorial page: a step-by-step walk-through of the Search, Compare and PN Machinery pages with HSP90 (DAF-21) as the example (screenshots in `tutorial/`)

This tool was developed to explore large-scale proteome conformation datasets across aging, polyQ proteotoxicity (Q24, Q35, Q40), aging of Q35 animals, and the temperature-sensitive myosin mutant (myosin-ts).

Data

The app reads `Table_S1A.xlsx`, a copy of Table S1 of the manuscript (peptide-level conformation data and protein-level solubility and abundance data).

Direction of change: a positive log2 value means decreased (less) PK accessibility and a negative value means increased (more) PK accessibility.

🚀 Live App (Streamlit Cloud)
https://proteinwhisper.streamlit.app/

