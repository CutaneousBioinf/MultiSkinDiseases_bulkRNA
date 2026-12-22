# Leave-one-out naive Bayes classification of the skin atlas (paper workflow).
# Needs: site.anno and site.DGEList_scale_voom_invnorm (see README, "Preprocessing and batch correction" and "Data Structure") and cytokineinduced
# (list of differential expression tables, one per cytokine).
library(tidyverse)
source("Classifier.R")

### sites.anno stores all different tissue types annotations
s="skin"
tempp <- table(site.anno[[s]]$Disease)
tempdiseases <- names(tempp)[tempp>=5]

### site.DEGList_scale_voom_invnorm stores the normalized expression data for different tissues
temp.data <- site.DGEList_scale_voom_invnorm[[s]][,site.anno[[s]]$Disease %in% tempdiseases]
temp.pheno <- cbind(colnames(temp.data),as.character(site.anno[[s]]$Disease[site.anno[[s]]$Disease %in% tempdiseases]))


### pick the top 15 genes induced by the different cytokines: cytokineinduced 

tempcyt <-  lapply(names(cytokineinduced), function(x) { data.frame(cytokineinduced[[x]]) %>%mutate(cytokine = x, gene=rownames(cytokineinduced[[x]])) }) 
temp.cyt.upgenes <- tibble(as.data.frame(do.call(rbind,tempcyt))) %>% filter(lfcMLE>=1) %>% arrange(pvalue) %>% group_by(cytokine) %>% slice(1:15)

### using top 15 genes for each cytokine
res.naivebayes <- MA.classification.loo(temp.pheno, temp.data, intersect(rownames(temp.data),unique(temp.cyt.upgenes$gene)))

res.naivebayes.rank <- t(apply(res.naivebayes,1,function(x){rank(-x)}))
res.naivebayes.rank.truepheno <- character(dim(temp.pheno)[1])

for (i in 1:dim(temp.pheno)[1]){
res.naivebayes.rank.truepheno[i] <- res.naivebayes.rank[i,temp.pheno[i,2]]
}
