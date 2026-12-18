#!/usr/bin/env Rscript
# Exploratory gene-set comparison (see Supplementary Note S1). Usage:
#  Rscript geneset_tests.R --expr <file.csv> --kind counts|logexpr --samples <samples.csv> --group <col> --ref <level> --test <level>
#        [--covariate <col>] [--idcol <gene id column name or 'rownames'>] [--sets frozen_gene_sets.json] [--ref_lfc reference.csv] --out <prefix>
suppressPackageStartupMessages({library(limma); library(edgeR); library(jsonlite)})
args <- commandArgs(trailingOnly=TRUE); opt <- list(idcol="rownames", sets="frozen_gene_sets.json",
  ref_lfc="reference.csv", covariate=NA, min_count=10, species="mouse")
i <- 1; while (i <= length(args)) { k <- sub("^--","",args[i]); opt[[k]] <- args[i+1]; i <- i+2 }
set.seed(20261211)
expr <- read.csv(opt$expr, check.names=FALSE, stringsAsFactors=FALSE)
if (opt$idcol == "rownames") { ids <- expr[[1]]; expr <- expr[,-1,drop=FALSE] } else { ids <- expr[[opt$idcol]]; expr <- expr[, setdiff(colnames(expr), opt$idcol), drop=FALSE] }
expr <- as.matrix(expr); mode(expr) <- "numeric"
samples <- read.csv(opt$samples, stringsAsFactors=FALSE)
samples <- samples[samples[[opt$group]] %in% c(opt$ref, opt$test), ]
keepcols <- intersect(samples$sample_id, colnames(expr)); samples <- samples[match(keepcols, samples$sample_id), ]; expr <- expr[, keepcols, drop=FALSE]
stopifnot(ncol(expr) >= 4)
grp <- factor(samples[[opt$group]], levels=c(opt$ref, opt$test))
design <- if (!is.na(opt$covariate) && opt$covariate %in% colnames(samples)) model.matrix(~ samples[[opt$covariate]] + grp) else model.matrix(~ grp)
# collapse duplicate symbols by max mean
up <- toupper(ids); rows <- split(seq_along(ids), ids); keep <- vapply(rows, function(r) r[which.max(rowMeans(expr[r,,drop=FALSE]))], 1L)
expr <- expr[keep,,drop=FALSE]; rownames(expr) <- names(keep)
if (opt$kind == "counts") {
  y <- DGEList(counts=round(expr)); keepg <- filterByExpr(y, group=grp, min.count=as.numeric(opt$min_count)); y <- y[keepg,,keep.lib.sizes=FALSE]; y <- calcNormFactors(y, method="TMM")
  v <- voom(y, design); fit <- eBayes(lmFit(v, design)); E <- v$E; wts <- v$weights
} else {
  E <- log2(expr + 1); E <- E[rowMeans(E) > log2(1 + as.numeric(opt$min_count)/10), , drop=FALSE]; fit <- eBayes(lmFit(E, design), trend=TRUE); wts <- NULL
}
coef <- ncol(design); tt <- topTable(fit, coef=coef, number=Inf, sort.by="none"); tt$gene <- rownames(tt)
sets <- fromJSON(opt$sets); 
# reference log2FC from GSE341665 (DESeq2 table) for concordance
ref <- read.csv(opt$ref_lfc, skip=0, check.names=FALSE, stringsAsFactors=FALSE, colClasses=c(log2FoldChange="numeric")); ref <- ref[!duplicated(ref$external_gene_name), ]; reflfc <- setNames(ref$log2FoldChange, ref$external_gene_name)
sym <- rownames(E); if (opt$species == "human") { symmap <- toupper(sym) } else { symmap <- sym }
pred <- c(Identity="Down", AI_orthologs="Down", IFN="Down", Sterol="Up", Wound="Up", ISR_manuscript="Up", UPR_core_external="Up", IFN_GEC_derived="Down")
res <- list(); pergene <- list()
for (nm in names(sets)) {
  members <- unique(sets[[nm]]); idx <- which(toupper(symmap) %in% toupper(members))
  if (length(idx) < 3) { res[[nm]] <- data.frame(set=nm, n_set=length(members), n_measured=length(idx), predicted=unname(pred[nm]), mean_logFC=NA, median_logFC=NA, frac_down=NA, roast_p_predicted=NA, roast_p_up=NA, roast_p_down=NA, roast_p_mixed=NA, camera_direction=NA, camera_p=NA, sign_concordance_vs_GSE341665=NA, spearman_vs_GSE341665=NA, n_jointly_measured=NA); next }
  direction <- pred[nm]; if (is.na(direction)) direction <- "Mixed"
  ro <- roast(E, index=idx, design=design, contrast=coef, weights=wts, nrot=9999, set.statistic="mean")
  ca <- camera(E, index=idx, design=design, contrast=coef, weights=wts, inter.gene.cor=0.01)
  lfc <- tt$logFC[idx]; names(lfc) <- rownames(E)[idx]; r <- reflfc[sub("^(.)(.*)$", "\\U\\1\\L\\2", names(lfc), perl=TRUE)]; if (opt$species=="human") r <- reflfc[sub("^(.)(.*)$", "\\U\\1\\L\\2", tolower(names(lfc)), perl=TRUE)]
  both <- !is.na(r); conc <- if (sum(both) >= 3) mean(sign(lfc[both]) == sign(r[both])) else NA; rho <- if (sum(both) >= 5) suppressWarnings(cor(lfc[both], r[both], method="spearman")) else NA
  pdir <- if (direction == "Up") ro$p.value["Up","P.Value"] else if (direction == "Down") ro$p.value["Down","P.Value"] else ro$p.value["Mixed","P.Value"]
  res[[nm]] <- data.frame(set=nm, n_set=length(members), n_measured=length(idx), predicted=unname(direction), mean_logFC=mean(lfc), median_logFC=median(lfc), frac_down=mean(lfc<0),
                          roast_p_predicted=pdir, roast_p_up=ro$p.value["Up","P.Value"], roast_p_down=ro$p.value["Down","P.Value"], roast_p_mixed=ro$p.value["Mixed","P.Value"],
                          camera_direction=ca$Direction, camera_p=ca$PValue, sign_concordance_vs_GSE341665=conc, spearman_vs_GSE341665=rho, n_jointly_measured=sum(both))
  pergene[[nm]] <- data.frame(set=nm, gene=names(lfc), logFC=lfc, adjP=tt$adj.P.Val[idx], GSE341665_log2FC=as.numeric(r))
}
out <- do.call(rbind, res); rownames(out) <- NULL
out$roast_BH_predicted <- p.adjust(out$roast_p_predicted, "BH")
out$verdict <- ifelse(is.na(out$roast_p_predicted), "not_measurable", ifelse(out$roast_BH_predicted < 0.05 & ((out$predicted=="Up" & out$mean_logFC>0) | (out$predicted=="Down" & out$mean_logFC<0)) & (is.na(out$sign_concordance_vs_GSE341665) | out$sign_concordance_vs_GSE341665 > 0.6), "supports",
                 ifelse(((out$predicted=="Up" & out$roast_p_down < 0.05) | (out$predicted=="Down" & out$roast_p_up < 0.05)), "contradicts", "inconclusive")))
write.csv(out, paste0(opt$out, "_sets.csv"), row.names=FALSE); write.csv(do.call(rbind, pergene), paste0(opt$out, "_genes.csv"), row.names=FALSE); write.csv(tt, paste0(opt$out, "_toptable.csv"), row.names=FALSE)
writeLines(toJSON(list(expr=opt$expr, kind=opt$kind, samples=opt$samples, group=opt$group, ref=opt$ref, test=opt$test, covariate=opt$covariate, n_ref=sum(grp==opt$ref), n_test=sum(grp==opt$test), n_genes_tested=nrow(E), design=colnames(design), limma=as.character(packageVersion("limma")), edgeR=as.character(packageVersion("edgeR")), seed=20261211, nrot=9999), auto_unbox=TRUE, pretty=TRUE), paste0(opt$out, "_provenance.json"))
print(out[, c("set","n_measured","predicted","mean_logFC","frac_down","roast_p_predicted","roast_BH_predicted","camera_direction","camera_p","sign_concordance_vs_GSE341665","verdict")], digits=3)
