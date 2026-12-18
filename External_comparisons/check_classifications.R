# Compare both classification rules against the external results in Table S5.
# Run from External_comparisons with the path to Supplementary_Table_S5.csv.
args <- commandArgs(trailingOnly=TRUE)
a <- read.csv(args[1],stringsAsFactors=FALSE)
a <- subset(a, !startsWith(dataset,"GSE341665"))
stopifnot(nrow(a)==35, all(table(a$dataset)==7))
pred <- ave(a$ROAST_P_predicted_direction,a$dataset,FUN=function(v)p.adjust(v,"BH"))
stopifnot(all(abs(pred-a$roast_BH_predicted)<1e-10))
primary <- ifelse(a$mean_log2FC*ifelse(a$predicted=="Up",1,-1)>0 & pred<0.05 &
                  a$sign_concordance_vs_GSE341665>0.6,"supports",
                  ifelse(ifelse(a$predicted=="Up",a$ROAST_P_down,a$ROAST_P_up)<0.05,"contradicts","inconclusive"))
p <- pmin(1,2*pmin(a$ROAST_P_up,a$ROAST_P_down))
adj <- ave(p,a$dataset,FUN=function(v)p.adjust(v,"BH"))
same <- ifelse(a$predicted=="Up",a$mean_log2FC>0,a$mean_log2FC<0)
symmetric <- ifelse(adj<.05,ifelse(same,"supports","contradicts"),"inconclusive")
stopifnot(all(primary==a$verdict), all(symmetric==a$symmetric_verdict))
print(table(primary,symmetric))
# Recompute the AI panel odds ratio from the study table.
t <- matrix(c(18,2060,2,2107),2)
print(c(OR=18*2107/(2*2060),p=fisher.test(t,alternative='greater')$p.value,
        CI=fisher.test(t,alternative='two.sided',conf.level=.95)$conf.int))

