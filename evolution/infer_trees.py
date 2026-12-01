#!/usr/bin/env python3
"""Fresh native HMMER/MAFFT/IQ-TREE analysis; --run explicitly enables inference.

Never resumes or overwrites a previous output directory, stops processes,
installs tools, edits the frozen input, or fixes the model to an old result.
"""
from pathlib import Path
from collections import defaultdict
import argparse, json, re, shutil, subprocess, sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(Path(__file__).parent))
from reproduce import fasta
from tree_models import parse_report

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--inputs',required=True,type=Path,help='Prepared author input directory')
    ap.add_argument('--run',action='store_true',help='Explicitly enable native programs')
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--realign',action='store_true',help='Run MAFFT --auto instead of reusing formal alignments')
    ap.add_argument('--full-threads',type=int,default=8)
    ap.add_argument('--domain-threads',type=int,default=8)
    ap.add_argument('--iqtree',default='iqtree3')
    ap.add_argument('--mafft',default='mafft')
    ap.add_argument('--hmmsearch',default='hmmsearch')
    args=ap.parse_args()
    if not args.run:ap.error('Add --run to enable native analysis; use reproduce.py phylogeny for offline checks')
    if min(args.full_threads,args.domain_threads)<1:ap.error('Thread counts must be positive')
    args.out=args.out.resolve()
    if args.out==args.inputs.resolve() or args.inputs.resolve() in args.out.parents:
        ap.error('Output must be outside the frozen inputs directory')
    if args.out.exists():ap.error('Output directory already exists; choose a new directory')
    base=args.inputs.resolve(strict=True)/'phylogeny'; tools={};versions={}
    required=[('iqtree',args.iqtree,['--version'],r'\b3\.0\.1\b'),('hmmsearch',args.hmmsearch,['-h'],r'HMMER\s+3\.4\b')]
    if args.realign:required.append(('mafft',args.mafft,['--version'],r'\b7\.525\b'))
    for key,value,flags,pattern in required:
        exe=shutil.which(value)
        if exe is None:raise FileNotFoundError('Required executable not available: '+value)
        q=subprocess.run([exe,*flags],capture_output=True,text=True,check=True)
        version=q.stdout+q.stderr
        if not re.search(pattern,version):raise ValueError('Unexpected '+key+' version: '+version)
        tools[key]=exe;versions[key]=version
    args.out=args.out.resolve();args.out.mkdir(parents=True,exist_ok=False)
    events=[]
    metadata=dict(versions=versions,full_seed=20261030,domain_seed=20261101,
                  full_threads=args.full_threads,domain_threads=args.domain_threads,
                  commands=events)
    def record():
        (args.out/'run_metadata.json').write_text(json.dumps(metadata,indent=2),encoding='utf-8')
    def run(label,cmd,stdout=None):
        event=dict(label=label,command=[str(x) for x in cmd],status='RUNNING');events.append(event);record()
        with (args.out/(label+'.log')).open('w',encoding='utf-8') as log:
            if stdout is None:
                q=subprocess.run(event['command'],stdout=log,stderr=subprocess.STDOUT)
            else:
                with stdout.open('w',encoding='utf-8') as dest:q=subprocess.run(event['command'],stdout=dest,stderr=log)
        event.update(status='PASS' if q.returncode==0 else 'FAIL',exit_code=q.returncode);record()
        if q.returncode:raise RuntimeError(label+' failed; preserve logs and use a new output directory')
    protein=base/'full_length.fa';model=base/'PF02701.hmm';domtbl=args.out/'domains.domtblout'
    run('hmmsearch',[tools['hmmsearch'],'--cut_ga','--cpu',str(args.domain_threads),'--domtblout',domtbl,model,protein])
    proteins=fasta(protein);hits=defaultdict(list)
    for line in domtbl.read_text().splitlines():
        if line.startswith('#') or not line.strip():continue
        v=line.split(maxsplit=22)
        if v[4]=='PF02701.20':hits[v[0]].append((int(v[17]),int(v[18])))
    if set(hits)!=set(proteins) or any(len(v)!=1 for v in hits.values()):
        raise ValueError('Zero/multiple PF02701 hits require review; no automatic representative selection')
    domains={g:proteins[g][s[0][0]-1:s[0][1]] for g,s in hits.items()}
    if domains!=fasta(base/'PF02701_core.fa'):raise ValueError('Fresh HMMER domains differ from the approved core; inspect coordinates')
    domain_fasta=args.out/'PF02701_core.fa'
    domain_fasta.write_text(''.join('>'+g+'\n'+domains[g]+'\n' for g in proteins),encoding='utf-8')
    if args.realign:
        full_aln=args.out/'full_length.aln.fa';domain_aln=args.out/'PF02701.aln.fa'
        run('mafft_full',[tools['mafft'],'--auto','--thread',str(args.full_threads),protein],stdout=full_aln)
        run('mafft_domain',[tools['mafft'],'--auto','--thread',str(args.domain_threads),domain_fasta],stdout=domain_aln)
        for p,seqs in [(full_aln,proteins),(domain_aln,domains)]:
            aligned=fasta(p)
            assert set(aligned)==set(seqs) and len(set(map(len,aligned.values())))==1
            assert all(aligned[g].replace('-','')==s for g,s in seqs.items())
    else:
        full_aln=base/'full_length.aln.fa';domain_aln=base/'PF02701.aln.fa'
    for label,aln,threads,seed in [('full',full_aln,args.full_threads,20261030),('domain',domain_aln,args.domain_threads,20261101)]:
        prefix=args.out/label
        run('iqtree_'+label,[tools['iqtree'],'-s',aln,'--seqtype','AA','-m','MFP','--merit','BIC',
                             '-T',str(threads),'--alrt','1000','-B','1000','--seed',str(seed),'--prefix',prefix])
        report=Path(str(prefix)+'.iqtree').read_text()
        selection=parse_report(report)
        if selection['criterion'].upper()!='BIC' or selection['selected_model']!=selection['used_model']:
            raise ValueError('The selected BIC model and fitted tree model disagree; inspect the native report')
        metadata[label+'_selected_model']=selection['selected_model']
        metadata[label+'_native_report']=selection
        record()
    metadata['status']='COMPLETE';record()
    print('Completed fresh native inference:',args.out)

if __name__=='__main__':main()
