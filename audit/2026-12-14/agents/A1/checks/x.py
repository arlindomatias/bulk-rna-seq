import pandas as pd
r=''
tt=pd.read_csv(r+'analysis_from_geo_data/GSE178812/results/top_table.csv')
m=tt[tt.SYMBOL.astype(str).str.fullmatch(r'4\d{4}')]
import datetime as dt
m=m.assign(date=[str(dt.date(1899,12,30)+dt.timedelta(int(x))) for x in m.SYMBOL])
print(m[['SYMBOL','date','baseMean','log2FoldChange','padj']].sort_values('padj').to_string(index=False))
