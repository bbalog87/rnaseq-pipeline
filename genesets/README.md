# Bundled gene sets

| File | Content | MD5 |
|---|---|---|
| `MSigDB_Hallmark_v7.5.1_symbols.gmt` | The 50 MSigDB Hallmark gene sets, human gene symbols, MSigDB release 7.5.1 (exported with the msigdbr R package 7.5.1) | `37af4be3315200b5abb7bdf40dfc0477` |

This file is used by `--genesets hallmark` (the default), so enrichment runs without internet access. The run manifest (`logs/run_manifest.json`, `gene_sets`) records the file and its MD5 checksum.

## Source and licence

Liberzon A, Birger C, Thorvaldsdottir H, Ghandi M, Mesirov JP, Tamayo P. The Molecular Signatures Database (MSigDB) hallmark gene set collection. Cell Systems 2015;1:417-425.

MSigDB is © Broad Institute, Inc., Massachusetts Institute of Technology, and Regents of the University of California. MSigDB v7.5.1 is distributed under the Creative Commons Attribution 4.0 International License (CC BY 4.0): <https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp>. The file is redistributed unchanged.

## Other gene sets

- **Your own GMT files**: `--genesets my_sets.gmt,other.gmt` (gene symbols matching the count table or `--annotation`). Several sources can be combined: `--genesets hallmark,my_sets.gmt`.
- **Other MSigDB collections**: `--msigdb C2:CP:REACTOME,C5:GO:BP` fetches them with the msigdbr R package (downloads MSigDB from Zenodo on first use, then works from its cache). `--species "Mus musculus"` maps the human gene sets to mouse orthologues. Each fetched collection is written to `OUTDIR/genesets/` and its MD5 is recorded, so the run can be repeated offline with `--genesets OUTDIR/genesets/<file>.gmt`.
- **KEGG**: KEGG pathway data are licensed by Kanehisa Laboratories and are not part of the MSigDB CC BY 4.0 terms. The pipeline does not bundle or fetch the KEGG legacy collection (`C2:CP:KEGG_LEGACY`). Use Reactome or WikiPathways, or a KEGG GMT file that your organisation is licensed to use.
