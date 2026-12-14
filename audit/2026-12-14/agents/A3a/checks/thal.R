suppressMessages({library(DESeq2)})
R<-"bulk_rna_seq_tximport"
dds<-readRDS(file.path(R,"data/dds.rds")); tt<-read.csv(file.path(R,"results/top_table.csv"))
sym<-setNames(tt$SYMBOL,tt$gene_id)
v<-assay(vst(dds,blind=TRUE,fitType="local"))
mk<-c("Tcf7l2","Shox2","Gbx2","Prkcd","Lef1","Slc17a6","Synpo2","Zic1")
ids<-names(sym)[sym %in% mk]; z<-t(scale(t(v[ids,]))); sc<-colMeans(z)
g<-dds$group
print(data.frame(row.names=colData(dds)$label,group=g,thal=round(sc,2)))
deg<-tt[which(tt$padj<0.05 & abs(tt$log2FoldChange)>0.5),]; deg<-deg[!deg$gene_id %in% ids,]
# within-group correlation of each gene with the thalamic score (group effect removed from both)
res<-function(m) m - t(apply(m,1,function(x) ave(x,g)))
rsc<-sc-ave(sc,g); rv<-res(v); r<-as.vector(cor(t(rv),rsc)); names(r)<-rownames(v)
for (s in list(up=deg$gene_id[deg$log2FoldChange>0],down=deg$gene_id[deg$log2FoldChange<0],all_genes=rownames(v)))
run<-function(d,lab,...){d<-DESeq(d,fitType="local",quiet=TRUE); r<-results(d,name=tail(resultsNames(d),1),alpha=.05,...)
  s<-which(r$padj<0.05 & abs(r$log2FoldChange)>0.5); cat(sprintf("%-28s padj<.05: %5d  DEG up %d down %d\n",lab,sum(r$padj<.05,na.rm=TRUE),sum(r$log2FoldChange[s]>0),sum(r$log2FoldChange[s]<0))); r}
r0<-run(dds,"original")
d1<-dds; d1$thal<-as.numeric(scale(sc)); design(d1)<-~thal+group; r1<-run(d1,"~thalamic_score + group")
o<-deg$gene_id; cat("of original DEGs (non-marker), still DEG with covariate:",sum(r1[o,"padj"]<.05 & abs(r1[o,"log2FoldChange"])>0.5,na.rm=TRUE),"of",length(o),
   "; median |lfc| orig",round(median(abs(r0[o,"log2FoldChange"])),2),"adj",round(median(abs(r1[o,"log2FoldChange"])),2),"\n")
d2<-dds[,colnames(dds)!="SRR33247678"]; r2<-run(d2,"without SRR33247678")
cat("overlap of original DEG with no-678:",sum(o %in% rownames(r2)[which(r2$padj<.05&abs(r2$log2FoldChange)>.5)]),length(o),"\n")
r3<-run(dds,"lfcThreshold=0.5 test",lfcThreshold=0.5)
cat("lfcThreshold 0.5 padj<.05:",sum(r3$padj<.05,na.rm=TRUE),"\n")
r4<-results(dds,name=tail(resultsNames(dds),1),lfcThreshold=log2(1.2),alpha=.05); cat("lfcThreshold log2(1.2) padj<.05:",sum(r4$padj<.05,na.rm=TRUE),"\n")
