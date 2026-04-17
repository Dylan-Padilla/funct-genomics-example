
## library

library(GO.db)
library(clusterProfiler)
library(org.Mm.eg.db)
library(topGO)


## define candidate loci for GO analysis

(adaptive.snps <- colnames(snppca)[which(-log10(pv$pvalue) > 5)])


## candidates =  -log10(pv$pvalue) > 5 (which corresponds to a p-value ) to select SNPs under selection is a strategy to balance the detection of true positive signals with a strict control over false positives. This threshold is often chosen to identify highly significant or "suggestive" associations in genomic scans.

all.loc <- data.frame(ID = colnames(snppca), pvalues = as.numeric(pv$pvalues))
head(all.loc)
tail(all.loc)

## data with all of the adaptive snps with their CHROM, POS, etc.
head(fix.data)

## we have to find the Entrez IDs

EntrezID_genes <- mapIds(org.Mm.eg.db, keys=gene.table.GO$geneName,
                         column="ENTREZID", keytype="SYMBOL")


## using the genome wide annotation for the Mouse published on Bioconductor

ego <- enrichGO(gene = EntrezID_gene_table$geneName,
                OrgDb = org.Mm.eg.db,
                keyType = "SYMBOL", # Or "ENTREZID", "ENSEMBL"
                ont = "BP", # Biological Process, CC (Cellular Component), MF (Molecular Function)
                pAdjustMethod = "BH",
                qvalueCutoff = 0.05)


