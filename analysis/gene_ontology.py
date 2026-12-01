"""Import agriGO SEA returns and verify the submitted core membership lists."""
import re
from inputs import read, write
import pandas as pd

def foregrounds(run):
    assignments=read(run/"clusters/C9_assignments.tsv.gz")
    targets=run/"go_foregrounds";targets.mkdir(exist_ok=True)
    groups={}
    for module, members in assignments.groupby("hard_module",sort=True):
        genes=set(members.loc[members.core,"gene"])
        (targets/(module+".txt")).write_text("".join(k+"\n" for k in sorted(genes)),encoding="utf-8")
        groups[module]=genes
    return groups

def summarize(run, results):
    combined=[]
    for module, genes in foregrounds(run).items():
        code=module.removeprefix("WT_")
        submitted=set((results/(code+".genes.txt")).read_text(encoding="utf-8-sig").split())
        if submitted != genes:
            raise ValueError(f"{code}: the submitted agriGO genes differ from this fit; export all nine foregrounds and supply matching returns")
        table=read(results/(code+".tsv"))
        if table.GO_acc.duplicated().any():raise ValueError(f"Duplicated GO term in {module}")
        for row in table.itertuples():
            hits=set(re.findall(r"Cre\d+\.g\d+",str(row.entries)))
            if not hits<=genes or len(hits)!=row.queryitem:raise ValueError(f"{code}: inconsistent term members {row.GO_acc}")
        table["module"]=module
        table["core_threshold"]=0.4
        table["significant"]=table.FDR<0.05
        table["fold_enrichment"]=(table.queryitem/table.querytotal)/(table.bgitem/table.bgtotal)
        combined.append(table)
    terms=pd.concat(combined,ignore_index=True)
    write(terms,run/"go/all_returned_terms.tsv")
    labels=read(run/"parameters/go_display_terms.tsv")
    main=terms[terms.term_type.eq("P")].merge(labels,on="GO_acc").sort_values(["display_order","module"])
    write(main,run/"go/main_terms.tsv")

