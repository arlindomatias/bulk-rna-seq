suppressMessages({library(limma);library(fgsea);library(org.Rn.eg.db)})
set.seed(1); d<-"analysis_from_geo_data/GSE236404"
m<-read.csv(file.path(d,"results/log2_normalized_counts.csv"),check.names=FALSE); y<-as.matrix(m[,-(1:2)]); rownames(y)<-m$gene_id
e<-read.csv(file.path(d,"data/expression.csv"),check.names=FALSE); s<-colnames(y)
sym<-e[,grep("symbol|gene_name",names(e),ignore.case=TRUE)[1]]
mt<-colSums(e[grepl("^Mt-",sym,ignore.case=TRUE),s])/colSums(e[,s]); cd<-read.csv(file.path(d,"data/colData.csv"),check.names=FALSE); g<-factor(cd$group[match(s,cd$sample_id)],levels=c("VEH","DOX"))
cat("mt genes:",sum(grepl("^Mt-",sym,ignore.case=TRUE))," mt% by group:",round(tapply(mt,g,mean)*100,1)," t-test p",signif(t.test(mt~g)$p.value,2),"\n")
pc<-prcomp(t(y[order(apply(y,1,var),decreasing=TRUE)[1:500],]))$x[,1]; cat("cor PC1 mt",round(cor(pc,mt),2),"\n")
ez<-mapIds(org.Rn.eg.db,keys=rownames(y),keytype="ENSEMBL",column="ENTREZID",multiVals="first"); keep<-!is.na(ez)&!duplicated(ez)
k<-read.delim(list.files(file.path(d,"cache/kegg"),"link",full.names=TRUE),header=FALSE); sets<-split(sub(".*:","",k$V2),sub("path:","",k$V1))
for (nm in c("group","mito+group","PC1+group")) {
 X<-switch(nm,group=model.matrix(~g),"mito+group"=model.matrix(~scale(mt)+g),"PC1+group"=model.matrix(~scale(pc)+g))
 f<-eBayes(lmFit(y,X),trend=TRUE,robust=TRUE); tt<-topTable(f,coef=ncol(X),number=Inf,sort.by="none")
 st<-setNames(tt$t[keep],ez[keep]); r<-as.data.frame(fgsea(sets,sort(st,decreasing=TRUE),minSize=10,maxSize=800,eps=0,nproc=1))
 cat("\n",nm,": padj<.05",sum(tt$adj.P.Val<.05)," p<.01",sum(tt$P.Value<.01)," KEGG sig",sum(r$padj<.05,na.rm=TRUE),"\n")
 print(r[r$pathway%in%c("rno03010","rno00190","rno03040"),c("pathway","NES","padj")])
}
