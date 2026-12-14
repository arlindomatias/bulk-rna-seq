suppressMessages(library(enrichplot))
cat(as.character(packageVersion("enrichplot")),"\n")
ns <- asNamespace("enrichplot")
g <- function(p) grep(p, ls(ns, all.names=TRUE), value=TRUE)
print(g("cnet|ridge|foldChange|extract|fc_|color_palette|geneSets|update_n|set_enrichplot"))
print(body(get("ridgeplot.gseaResult", ns)))
if (exists("cnetplot.enrichResult", ns)) print(get("cnetplot.enrichResult", ns))
for (f in c("extract_geneSets","add_node_attr","set_enrichplot_color","fc_readable","update_n")) if (exists(f, ns)) {cat("----",f,"\n"); print(get(f, ns))}
