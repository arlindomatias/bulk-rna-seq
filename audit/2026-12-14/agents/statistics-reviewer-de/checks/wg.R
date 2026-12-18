suppressMessages({library(DESeq2)})
R<-"bulk_rna_seq_tximport"
dds<-readRDS(file.path(R,"data/dds.rds")); tt<-read.csv(file.path(R,"results/top_table.csv"))
sym<-setNames(tt$SYMBOL,tt$gene_id); v<-assay(vst(dds,blind=TRUE,fitType="local"))
mk<-c("Tcf7l2","Shox2","Gbx2","Prkcd","Lef1","Slc17a6","Synpo2","Zic1")
ids<-names(sym)[sym %in% mk]; sc<-colMeans(t(scale(t(v[ids,])))); g<-factor(as.character(dds$group))
rsc<-sc-ave(sc,g); rv<-v-t(apply(v,1,function(x) ave(x,g))); r<-suppressWarnings(as.vector(cor(t(rv),rsc))); names(r)<-rownames(v)
deg<-tt[which(tt$padj<0.05 & abs(tt$log2FoldChange)>0.5 & !tt$SYMBOL%in%mk),]
for (n in c("up","down","all")) { s<-switch(n,up=deg$gene_id[deg$log2FoldChange>0],down=deg$gene_id[deg$log2FoldChange<0],all=rownames(v))
 cat(n,length(s),"median within-group r:",round(median(r[s],na.rm=TRUE),2)," frac r>0.5:",round(mean(r[s]>0.5,na.rm=TRUE),2)," frac r< -0.5:",round(mean(r[s]< -0.5,na.rm=TRUE),2),"\n")}
x<-r[deg$gene_id]; names(x)<-deg$SYMBOL
cat("down DEG most thal-correlated:",paste(names(sort(x,decreasing=TRUE))[1:30],collapse=", "),"\n")
