suppressMessages({library(DESeq2);library(limma);library(fgsea);library(org.Mm.eg.db)})
set.seed(1); R<-"bulk_rna_seq_tximport"
dds<-readRDS(file.path(R,"data/dds.rds")); v<-assay(vst(dds,blind=TRUE,fitType="local")); g<-factor(as.character(dds$group),levels=c("Saline","ACT"))
tt<-read.csv(file.path(R,"results/top_table.csv")); sym<-setNames(tt$SYMBOL,tt$gene_id)
mk<-c("Tcf7l2","Shox2","Gbx2","Prkcd","Lef1","Slc17a6","Synpo2","Zic1"); sc<-colMeans(t(scale(t(v[names(sym)[sym%in%mk],]))))
ez<-mapIds(org.Mm.eg.db,keys=rownames(v),keytype="ENSEMBL",column="ENTREZID",multiVals="first"); keep<-!is.na(ez)&!duplicated(ez)
k<-read.delim(list.files(file.path(R,"cache/kegg"),"link",full.names=TRUE),header=FALSE); sets<-split(sub(".*:","",k$V2),sub("path:","",k$V1))
go<-AnnotationDbi::select(org.Mm.eg.db,keys=c("GO:0014069","GO:0007268","GO:0050808","GO:0098798","GO:0003735","GO:0098803"),keytype="GOALL",columns="ENTREZID")
sets<-c(sets,split(go$ENTREZID,go$GOALL))
for (X in list(model.matrix(~g), model.matrix(~sc+g))) {
 t<-eBayes(lmFit(v,X),trend=TRUE,robust=TRUE)$t[,ncol(X)]; st<-setNames(t[keep],ez[keep]); r<-as.data.frame(fgsea(sets,sort(st,decreasing=TRUE),minSize=10,maxSize=800,eps=0,nproc=1))
 cat("\nncol",ncol(X),"KEGG sig",sum(r$padj<.05 & grepl("^mmu",r$pathway),na.rm=TRUE),"\n"); print(r[grep("^GO|mmu00190|mmu03010|mmu04144|mmu04728",r$pathway),c("pathway","NES","padj")],row.names=FALSE)}
