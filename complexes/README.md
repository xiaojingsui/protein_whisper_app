# complexes/

Data of the **PN Machinery** page of Protein Whisper: the human structural models named in the manuscript, in a compact form that the page can load quickly, and the *C. elegans*–human orthologue pairs used to place the peptide data on them.

The page has two views. *Ribbons (fast)* draws the backbone stored in these files. *As in Figure 2* loads the full PDB entry from the RCSB PDB in the visitor's browser (`https://models.rcsb.org/<PDB>.bcif`) and draws it with the Mol* viewer by the recipe of the Figure 2 command files; it takes the chains, the residue maps and the opening view from these files.

## Models

| File | Machine | Model | PDB | Opening view |
|---|---|---|---|---|
| `7KRJ.json.gz` | HSP90 | HSP90–p23–GR client-maturation complex | 7KRJ | figure of the study |
| `7KW7.json.gz` | HSP90 | HSP90–HSP70–HOP–GR client-loading complex | 7KW7 | superposed on 7KRJ |
| `7TTT.json.gz` | TRiC | Tubulin-bound TRiC | 7TTT | figure of the study |
| `7X7Y.json.gz` | TRiC | TRiC, open state | 7X7Y | superposed on 7TTT |
| `7X0V.json.gz` | TRiC | TRiC, closed state | 7X0V | superposed on 7TTT |
| `6MSE.json.gz` | 26S proteasome | Substrate-engaged | 6MSE | figure of the study |
| `5GJR.json.gz` | 26S proteasome | Substrate-free | 5GJR | superposed on 6MSE |
| `6MSK.json.gz` | 26S proteasome | Substrate-engaged, state ED2 | 6MSK | superposed on 6MSE |
| `6MSB.json.gz` | 26S proteasome | Ubiquitin-bound | 6MSB | superposed on 6MSE |
| `7QVP.json.gz` | Ribosome | Collided disome | 7QVP | figure of the study |
| `9RPV.json.gz` | Ribosome | ZAK-bound collided disome | 9RPV | superposed on 7QVP |

## Files

- `index.json`: one record per model (name, PDB entry, resolution, reference, where the model is used in the study, legend, and the opening view `view_chimerax`, a camera matrix in the convention of ChimeraX's `view matrix camera`; `view_from` names the model it was superposed on).
- `<PDB>.json.gz`: the chains of one model. For each chain: chain id, kind (protein or nucleic acid), human gene, part of the machine, color, residue numbers of the PDB entry (`resi`), Cα coordinates (`ca`) and carbonyl O coordinates (`o`) in Å × 10 relative to the center of the model (P atoms for RNA), secondary structure (`ss`: h helix, s strand, c other), the map from the residue numbers of the chain to the human UniProt numbering (`hpos`: segments of chain residue, UniProt position, length), and for every *C. elegans* orthologue the map from the residue numbers of the chain to the *C. elegans* numbering (`worm[].seg`: segments of chain residue, *C. elegans* position, length).
- `orthologs.json`: the *C. elegans*–human pairs (`pairs`) and their pairwise alignments (`alignments`: aligned segments of *C. elegans* position, human position, length, and both sequences).

## How the files were prepared

- Coordinates are from the mmCIF files of the RCSB Protein Data Bank. Side chains, ligands and water are left out.
- Each chain was assigned to its human protein, and its sequence was aligned with the human UniProt sequence, so that the residue numbers of the chain can be converted to UniProt numbering. This matters where the two differ, for example in the proteasome β subunits, which are numbered from the mature N-terminus in the PDB entries.
- Each *C. elegans* protein was aligned with its human orthologue by pairwise global alignment (Biopython `PairwiseAligner`, BLOSUM62, gap open −10, gap extend −0.5, end gaps not penalized).
- The pairs are those of the subunit tables of the study, plus two pairs added for the client-loading complex of HSP90 (HSP-1 with HSPA1A, STI-1 with STIP1). The column `source` of `orthologs.json` says which.
- Models without a figure in the study were superposed on the model of the figure (HSP90 dimer; one TRiC ring; the 20S core particle; the ribosomal proteins of both ribosomes) and open in the same viewing direction.
- Sequences and accessions are from UniProt.
