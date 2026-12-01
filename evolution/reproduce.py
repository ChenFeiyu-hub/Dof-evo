from __future__ import annotations
import argparse, csv, hashlib, json, math
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
INPUT = None  # Set explicitly by the CLI.

def read(path):
    with Path(path).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))

def write(path, rows, fields=None):
    rows = list(rows); path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fields or list(rows[0]), delimiter='\t', lineterminator='\n')
        w.writeheader(); w.writerows(rows)

def save(path, value):
    Path(path).write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False), encoding='utf-8')

def fasta(path):
    records = {}; key = None
    for line in Path(path).read_text(encoding='utf-8').splitlines():
        if line.startswith('>'):
            key = line[1:].split()[0]
            if key in records: raise ValueError('Duplicate FASTA ID: ' + key)
            records[key] = ''
        elif line.strip():
            if key is None: raise ValueError('Sequence before FASTA header')
            records[key] += line.strip()
    return records

def pairs():
    rows = read(INPUT/'network/edges.tsv')
    result = {(r['TF_ID'], r['target_gene_id']) for r in rows}
    assert len(result) == len(rows) == 21129
    return result

def phylogeny(out):
    base = INPUT/'phylogeny'
    from tree_models import DATA as tree_data, parse_report
    proteins = fasta(base/'full_length.fa'); full = fasta(base/'full_length.aln.fa')
    domains = fasta(base/'PF02701_core.fa'); aln = fasta(base/'PF02701.aln.fa')
    assert len(proteins) == 632 and len({k.split('_')[0] for k in proteins}) == 36
    assert set(proteins) == set(full) == set(domains) == set(aln)
    assert {len(s) for s in full.values()} == {5231}
    assert {len(s) for s in aln.values()} == {58}
    assert all(full[k].replace('-', '') == s for k, s in proteins.items())
    assert all(aln[k].replace('-', '') == s for k, s in domains.items())
    hits = defaultdict(list)
    for line in (base/'previous.domtblout').read_text().splitlines():
        if not line.strip() or line.startswith('#'): continue
        v = line.split(maxsplit=22)
        if v[0] in proteins and v[4] == 'PF02701.20':
            hits[v[0]].append((int(v[17]), int(v[18])))
    assert set(hits) == set(proteins) and all(len(v)==1 for v in hits.values())
    verified = []
    ipr = defaultdict(set)
    for line in (base/'InterProScan_PF02701.tsv').read_text().splitlines():
        v = line.split('\t')
        if len(v) >= 9 and v[0] in proteins and v[3:5] == ['Pfam','PF02701']:
            assert hashlib.md5(proteins[v[0]].encode()).hexdigest() == v[1]
            assert int(v[2]) == len(proteins[v[0]])
            ipr[v[0]].add((int(v[6]), int(v[7])))
    for key, seq in proteins.items():
        start, end = hits[key][0]
        assert 1 <= start <= end <= len(seq)
        assert seq[start-1:end] == domains[key]
        assert (start,end) in ipr[key]
        verified.append(dict(Protein_ID=key,start_1based=start,end_1based=end,length=end-start+1,sequence_matches=True))
    write(out/'verified_domain_coordinates.tsv', verified)
    import trees as c
    root,nodes=c.read_tree(base/'domain.treefile')
    newroot,newnodes,edge=c.root_on_edge(root,nodes)
    c.write_newick(out/'PF02701_Chlorophyta_rooted.nwk',newroot,newnodes)
    r2,n2=c.read_tree(out/'PF02701_Chlorophyta_rooted.nwk')
    before,after=c.split_records(root,nodes),c.split_records(r2,n2)
    assert before.keys()==after.keys()
    for key in before:
        assert sum(x[0] for x in before[key])==sum(x[0] for x in after[key])
        assert {x[1] for x in before[key] if x[1]}=={x[1] for x in after[key] if x[1]}
    pair_count=0
    for first,second in zip(c.pair_distances(root,nodes),c.pair_distances(r2,n2),strict=True):
        assert first==second;pair_count+=1
    assert pair_count==199396
    fitted={}
    for key,length in (('full',len(next(iter(full.values())))),('domain',len(next(iter(aln.values()))))):
        report=tree_data/f'dof_632_{key}.report.txt'
        evidence=parse_report(report.read_text(encoding='utf-8'))
        input_tree=base/('full_length.treefile' if key=='full' else 'domain.treefile')
        if input_tree.read_text(encoding='utf-8-sig').strip()!=(tree_data/f'dof_632_{key}.nwk').read_text(encoding='utf-8-sig').strip():
            raise ValueError(f'{key}: the input tree does not match the authoritative Newick associated with the report')
        if (evidence['report_sequences'],evidence['report_sites'])!=(len(proteins),length) or evidence['selected_model']!=evidence['used_model']:
            raise ValueError(f'{key}: model report and alignment disagree')
        fitted[key]=evidence
    return dict(proteins=632,species=36,full_alignment_columns=5231,domain_alignment_columns=58,
                one_domain_per_protein=True,InterProScan_HMMER_coordinates_agree=True,
                full_model=fitted['full']['selected_model'],domain_model=fitted['domain']['selected_model'],
                archived_model_reports=fitted,
                domain_rerooting='Chlorophyta edge; all splits/supports and 199396 pair distances preserved',
                scope='Frozen sequence/coordinate validation only; no MAFFT, HMMER or IQ-TREE execution')

def network(out):
    import dap
    assert (dap.UPSTREAM,dap.DOWNSTREAM) == (2000,500)
    gff = dap.parse_gff(INPUT/'network/Araport11.gff.gz','TAIR10')
    assert len(gff.genes) == 33056 and gff.bad_lines == 0
    grouped = defaultdict(set); evidence = []; selected_peaks = 0
    for sample in read(INPUT/'network/included_analyses.tsv'):
        aid, tf = sample['analysis_id'], sample['target']
        bed = INPUT/'network/peaks'/f'{aid}.bed'
        metadata = dict(Peak_file=bed,Species='Arabidopsis thaliana',TF_reference_ID=tf,TF=tf,
                        Reference_gene_symbol=tf,Dataset='completed_DAP_20261108',Replicate=aid,
                        Genome_assembly='TAIR10',Annotation_version='Araport11 20241001')
        ev, stats, unknown = dap.annotate_one(metadata,gff,{f'Chr{i}':f'Chr{i}' for i in range(1,6)},None)
        assert stats['invalid_peak_rows'] == 0 and set(unknown) <= {'ChrC','ChrM'}
        selected_peaks += stats['total_peak_rows']
        for r in ev:
            key = (tf,r['Target_final_ID']); grouped[key].add((aid,r['Peak_ID']))
            evidence.append(dict(source=tf,target=r['Target_final_ID'],analysis_id=aid,
                                 peak=r['Peak_ID'],overlap_bp=r['Overlap_bp']))
    actual = set(grouped); expected = pairs()
    assert actual == expected, 'Peak-to-gene reconstruction differs from the formal network'
    assert selected_peaks == 27226
    write(out/'edges.tsv',[dict(source=tf,target=t,unique_peak_count=len(grouped[tf,t])) for tf,t in sorted(actual)])
    write(out/'peak_gene_evidence.tsv',evidence)
    catalog = {r['gene_id'] for r in read(INPUT/'expression/Pi_catalog.tsv')}
    assert len(catalog)==90
    ev = read(INPUT/'network/Pi_DEG_source_evidence.tsv'); by_gene = defaultdict(set)
    for r in ev:
        assert r['Direction'] in {'Up','Down'}
        assert (float(r['log2FoldChange'])>0) == (r['Direction']=='Up')
        by_gene[r['GeneID']].add(r['Direction'])
    targets = {t for _,t in actual}; tfs = {tf for tf,_ in actual}
    union = [dict(GeneID=g,Direction='Up_and_Down' if len(ds)==2 else next(iter(ds)),
                  curated_Pi=g in catalog,DAP_target=g in targets) for g,ds in sorted(by_gene.items())]
    write(out/'Pi_DEG_union.tsv',union)
    write(out/'Pi_target_intersection.tsv',[r for r in union if r['DAP_target']])
    counts = Counter(r['Direction'] for r in union if r['DAP_target'])
    result = dict(TFs=len(tfs),targets=len(targets),edges=len(actual),nodes=len(tfs|targets),
                  selected_peaks=selected_peaks,Pi_catalog=len(catalog),curated_Pi_targets=len(catalog&targets),
                  Pi_comparisons=len({r['Dataset'] for r in ev}),Pi_DEG_union=len(by_gene),
                  Pi_DEG_targets=len(targets & set(by_gene)),Pi_intersection_directions=dict(counts))
    assert [result[k] for k in ['TFs','targets','edges','nodes','curated_Pi_targets','Pi_comparisons','Pi_DEG_union','Pi_DEG_targets']] == [14,7484,21129,7495,27,12,9929,2312]
    assert counts=={'Up':1066,'Down':983,'Up_and_Down':263}
    # Reuse the original Decimal-based edge-rooting helper without running its
    # project/path-specific main(), or modifying original project files.
    return result

def go(out):
    import numpy as np
    from scipy.stats import hypergeom
    base=INPUT/'go'; universe=set((base/'universe.txt').read_text().splitlines()); N=len(universe)
    assert N==21004
    members=defaultdict(set); inverse=defaultdict(set)
    for r in read(base/'BP_gene_GOALL_annotation.tsv'):
        g,t=r['target_gene_id'],r['GO_ID']
        if g in universe: members[t].add(g); inverse[g].add(t)
    terms=read(base/'BP_term_background_sizes.tsv')
    for r in terms: assert len(members[r['GO_ID']])==int(r['background_Count'])
    eligible={r['GO_ID']:r for r in terms if 10<=int(r['background_Count'])<=500}
    edges=pairs(); by_tf=defaultdict(set); degree=defaultdict(set)
    for tf,t in edges: by_tf[tf].add(t); degree[t].add(tf)
    mapping=read(base/'Dof_Type_mapping.tsv'); sets={'ALL':set(degree)}
    sets.update({f'D{n}':{g for g,fs in degree.items() if len(fs)>=n} for n in range(2,8)})
    for type_id in ['I','II','III']:
        sets['Type'+type_id]=set().union(*(by_tf[r['AGI_ID']] for r in mapping if r['Type']==type_id))
    sets.update({r['Dof_name']:by_tf[r['AGI_ID']] for r in mapping})
    assert [len(sets[k]) for k in ['ALL','D2','D3','D4','D5','D6','D7','TypeI','TypeII','TypeIII']]==[7484,4158,2816,2015,1559,1179,855,6428,3635,1803]
    references={}
    for r in read(base/'reference_10_groups.tsv'): references[r['group'],r['GO_ID']]=r
    for r in read(base/'reference_individual.tsv'): references[r['Dof_name'],r['GO_ID']]=r
    summaries=[]; rows_all=[]; max_p=max_q=0.
    for group, raw in sets.items():
        genes=raw & universe; n=len(genes); hits=Counter(t for g in genes for t in inverse[g])
        tids=sorted(t for t,k in hits.items() if t in eligible)
        k=np.array([hits[t] for t in tids]); M=np.array([len(members[t]) for t in tids])
        p=hypergeom.sf(k-1,N,M,n); q=bh(p)
        group_rows=[]
        assert {t for g,t in references if g==group}==set(tids)
        for i,t in enumerate(tids):
            sig=bool(q[i]<.05 and k[i]>=3)
            row=dict(group=group,GO_ID=t,Description=eligible[t]['Description'],Target_count=len(raw),
                     GO_mapped_count=n,Count=int(k[i]),GeneRatio=f'{k[i]}/{n}',BgRatio=f'{M[i]}/{N}',
                     pvalue=float(p[i]),p_adjust=float(q[i]),BH_family_size=len(tids),significant=sig,
                     geneID='/'.join(sorted(genes & members[t])))
            ref=references[group,t]; assert int(ref['Count'])==int(k[i])
            assert row['GeneRatio']==ref['GeneRatio'] and row['BgRatio']==ref['BgRatio']
            assert set(row['geneID'].split('/'))==set(ref['geneID'].split('/'))
            rp,rq=float(ref['pvalue']),float(ref['p.adjust'])
            assert abs(rp-p[i])<1e-10 and abs(rq-q[i])<1e-10
            if rp>1e-250 and p[i]>1e-250: assert abs(math.log(rp)-math.log(p[i]))<1e-7
            assert (ref['significant'].upper()=='TRUE')==sig
            max_p=max(max_p,abs(rp-p[i]));max_q=max(max_q,abs(rq-q[i]))
            group_rows.append(row)
        write(out/f'{group}_BP_all.tsv',group_rows)
        write(out/f'{group}_BP_significant.tsv',[r for r in group_rows if r['significant']],list(group_rows[0]))
        summaries.append(dict(group=group,targets=len(raw),BP_mapped=n,tested=len(tids),
                              significant=sum(r['significant'] for r in group_rows)))
        rows_all.extend(group_rows)
    write(out/'GO_summary.tsv',summaries);write(out/'GO_all_groups.tsv',rows_all)
    return dict(groups=len(sets),terms_tested=len(rows_all),max_P_error=max_p,max_BH_error=max_q,
                Count_filter='after BH; Count1/2 included in each family',
                engine='SciPy hypergeometric upper-tail calculation checked against the contributed ORA results')

def bh(p):
    import numpy as np
    p=np.asarray(p,dtype=float)
    if not len(p): return p.copy()
    order=np.argsort(p,kind='stable');ranked=p[order]
    adj=np.minimum(1,np.minimum.accumulate((ranked*len(p)/np.arange(1,len(p)+1))[::-1])[::-1])
    out=np.empty(len(p));out[order]=adj;return out

def expression(out):
    import numpy as np
    import pandas as pd
    from scipy import stats
    base=INPUT/'expression'; configs=json.loads((base/'comparisons.json').read_text(encoding='utf-8'))
    catalog=read(base/'Pi_catalog.tsv'); expected=json.loads((base/'reference_descriptive.json').read_text(encoding='utf-8'))
    matrices={}
    specifications={'GSE99413':('GSE99413_gene_counts_mutants.txt.gz','Geneid'),
                    'GSE140977':('GSE140977_FPKM_SE6.txt.gz','geneID'),
                    'GSE59996':('GSE59996.txt.gz','ID_REF'),
                    'GSE179283':('GSE179283_Raw_Count_allsamples.txt.gz','ID')}
    for acc,(name,index) in specifications.items():
        df=pd.read_csv(base/name,sep='\t').set_index(index)
        if acc=='GSE59996':df.index=df.index.str.replace('_at','',regex=False)
        assert df.index.is_unique; matrices[acc]=df
    flat=[]; coverage={}; numerical_error=0.
    for cfg in configs:
        df=matrices[cfg['accession']]; cols=cfg['wt']+cfg['mt']; val=df[cols]
        if cfg['unit']=='CPM':
            libs=val.sum();assert all(int(libs[c])==cfg['libraries'][c] for c in cols)
            val=val.div(libs)*1e6
        ref={r['gene_id']:r for r in expected[cfg['key']]}
        coverage[cfg['key']]=0
        for cat in catalog:
            g=cat['gene_id']; available=g in val.index
            assert available==ref[g]['available']
            row=dict(comparison=cfg['key'],accession=cfg['accession'],gene_id=g,symbol=cat['symbol'],
                     unit=cfg['unit'],available=available,WT_mean='',WT_SD='',Mutant_mean='',Mutant_SD='',
                     descriptive_effect='',WT_replicates='',Mutant_replicates='')
            if available:
                w=val.loc[g,cfg['wt']].to_numpy(float);m=val.loc[g,cfg['mt']].to_numpy(float)
                assert np.isfinite(w).all() and np.isfinite(m).all()
                effect=float(m.mean()-w.mean()) if cfg['key']=='CDF4' else float(np.log2((m.mean()+.1)/(w.mean()+.1)))
                row.update(WT_mean=float(w.mean()),WT_SD=float(w.std(ddof=1)),Mutant_mean=float(m.mean()),
                           Mutant_SD=float(m.std(ddof=1)),descriptive_effect=effect,
                           WT_replicates=json.dumps(w.tolist()),Mutant_replicates=json.dumps(m.tolist()))
                assert np.allclose(w,ref[g]['wt']) and np.allclose(m,ref[g]['mut'])
                error=max(abs(row[x]-ref[g][y]) for x,y in [('WT_mean','wt_mean'),('WT_SD','wt_sd'),('Mutant_mean','mut_mean'),('Mutant_SD','mut_sd'),('descriptive_effect','effect')])
                assert error<1e-10;numerical_error=max(numerical_error,error);coverage[cfg['key']]+=1
            flat.append(row)
    write(out/'descriptive_all_540_records.tsv',flat)
    cfg=next(c for c in configs if c['key']=='PEAR6');df=matrices['GSE140977'];tested=[];all_records=[]
    for cat in catalog:
        g=cat['gene_id'];w=np.log2(df.loc[g,cfg['wt']].to_numpy(float)+1);m=np.log2(df.loc[g,cfg['mt']].to_numpy(float)+1)
        r=dict(AGI=g,symbol=cat['symbol'],WT_log_mean=float(w.mean()),WT_log_SD=float(w.std(ddof=1)),
               Mutant_log_mean=float(m.mean()),Mutant_log_SD=float(m.std(ddof=1)),p='',BH_FDR='',significant=False)
        if not np.any(w) and not np.any(m):r['status']='all_six_zero_not_tested'
        elif w.var(ddof=1)+m.var(ddof=1)==0:r['status']='zero_variance_not_tested'
        else:
            test=stats.ttest_ind(m,w,equal_var=False,alternative='two-sided')
            r.update(p=float(test.pvalue),status='tested');tested.append(r)
        all_records.append(r)
    adj=bh([r['p'] for r in tested])
    for r,a in zip(tested,adj):r.update(BH_FDR=float(a),significant=bool(a<.05))
    reference={r['AGI']:r for r in read(base/'reference_PEAR_statistics.tsv')}
    max_bh_error=0.
    for r in tested:
        old=reference[r['AGI']];assert abs(float(old['p'])-r['p'])<1e-12
        max_bh_error=max(max_bh_error,abs(float(old['BH_FDR'])-r['BH_FDR']))
    assert max_bh_error<1e-12 and len(tested)==69 and sum(r['significant'] for r in tested)==31
    write(out/'PEAR_Welch_BH_all90.tsv',all_records)
    return dict(comparisons=len(configs),records=len(flat),coverage=coverage,
                descriptive_max_error=numerical_error,PEAR_testable=69,PEAR_all_zero=21,
                PEAR_FDR05=31,PEAR_max_BH_error=max_bh_error)

def main():
    global INPUT
    parser=argparse.ArgumentParser(description="Reproduce the author-supplied phylogeny and Arabidopsis numerical analyses")
    steps={"phylogeny":phylogeny,"dap":network,"go":go,"expression":expression}
    parser.add_argument("stage",choices=[*steps,"all"])
    parser.add_argument("--inputs",required=True,type=Path)
    parser.add_argument("--out",required=True,type=Path)
    args=parser.parse_args()
    INPUT=args.inputs.expanduser().resolve(strict=True)
    dest=args.out.expanduser().resolve()
    if dest==INPUT or dest.is_relative_to(INPUT) or INPUT.is_relative_to(dest):
        parser.error("Choose a new output directory outside the source data")
    dest.mkdir(parents=True,exist_ok=False)
    for name,fn in steps.items():
        if args.stage in (name,"all"):
            folder=dest/name;folder.mkdir()
            report=fn(folder);save(folder/"summary.json",report)
            print(name,json.dumps(report,ensure_ascii=False),flush=True)
if __name__=="__main__":main()
