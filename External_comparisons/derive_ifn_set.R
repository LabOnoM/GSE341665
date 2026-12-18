dir.create('output',showWarnings=FALSE)
suppressPackageStartupMessages({library(limma); library(edgeR); library(jsonlite)})
set.seed(20261211)
c <- read.csv("GSE184456/counts_symbol.csv", check.names=FALSE); ids <- c$gene; m <- as.matrix(c[,-1]); rownames(m) <- ids
s <- read.csv("GSE184456/samples.csv"); s <- s[match(colnames(m), s$sample_id),]; grp <- factor(s$treatment, levels=c("untreated","IFNb","IFNl"))
y <- DGEList(m); keep <- filterByExpr(y, group=grp); y <- calcNormFactors(y[keep,,keep.lib.sizes=FALSE]); design <- model.matrix(~grp); v <- voom(y, design); fit <- eBayes(lmFit(v, design))
tb <- topTable(fit, coef="grpIFNb", number=Inf); tl <- topTable(fit, coef="grpIFNl", number=Inf)
ifnb_up <- rownames(tb)[tb$adj.P.Val < 0.05 & tb$logFC > 1]; ifnl_up <- rownames(tl)[tl$adj.P.Val < 0.05 & tl$logFC > 1]
cat("IFN-beta induced (FDR<0.05, log2FC>1):", length(ifnb_up), " IFN-lambda:", length(ifnl_up), " overlap:", length(intersect(ifnb_up, ifnl_up)), "\n")
# map human symbol -> mouse symbol by capitalisation, restricted to genes present in GSE341665
deg <- read.csv("reference.csv", skip=0, check.names=FALSE)
mouse <- unique(deg$external_gene_name); cap <- function(x) paste0(substr(x,1,1), tolower(substring(x,2)))
mapped <- cap(ifnb_up); mapped <- mapped[mapped %in% mouse]; cat("mapped to mouse symbols present in GSE341665:", length(mapped), "\n")
sets <- fromJSON("frozen_gene_sets.json"); sets$IFN_GEC_derived <- mapped
stopifnot(identical(sets$IFN_GEC_derived, fromJSON("frozen_gene_sets_plus_ifn.json")$IFN_GEC_derived))
write.csv(data.frame(human=ifnb_up, mouse_candidate=cap(ifnb_up), present_in_GSE341665=cap(ifnb_up) %in% mouse, logFC_IFNb=tb[ifnb_up,"logFC"], adjP=tb[ifnb_up,"adj.P.Val"]), "output/ifnb_induced_set.csv", row.names=FALSE)
cat("overlap with manuscript IFN set (18):", sum(toupper(sets$IFN) %in% toupper(mapped)), "\n")
