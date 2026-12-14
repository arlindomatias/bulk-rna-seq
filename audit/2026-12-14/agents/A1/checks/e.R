suppressMessages(library(dplyr))
r <- tryCatch(bind_rows(tibble(d=character(1), direction="up"), tibble(d="b", direction=ifelse(numeric(0)>0,"up","down"))), error=function(e) conditionMessage(e))
print(r)
