# Bundled psbA (D1) proteins

`psbA.faa` holds 17 reviewed (Swiss-Prot) sequences of the photosystem II D1
protein, encoded by the plastid gene *psbA*, from green algae to angiosperms:
P83755, P0C434, A9L976, Q70Y17, Q6EW68, P69551, A6H5E4, A6BM28, Q85C23,
A2T309, Q5SCW8, Q2WGI0, P06402, Q85BH5, Q1ACM1, Q9MUW0, P07753.

miniprot aligns them to plastome sequences to find *psbA*, which sets the
strand and start of the RefSeq plastome layout
(`dnadis/detection/organelle.py:find_psbA()`). D1 is conserved enough across
land plants and green algae for one of them to align end to end.

Source: UniProt (https://www.uniprot.org), distributed under the Creative
Commons Attribution 4.0 License (CC BY 4.0). The UniProt Consortium,
UniProt: the Universal Protein Knowledgebase.
