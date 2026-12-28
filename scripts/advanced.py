#!/usr/bin/env python3
"""Synthetic repeat discovery and optional public integration controls. Python >=3.8."""
import argparse, collections, csv, gzip, hashlib, json, os, random, re, shutil, signal, subprocess, tarfile, tempfile, time, urllib.request
from pathlib import Path

SEED=482601
NCBI='https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/146/045/GCF_000146045.2_R64/GCF_000146045.2_R64_'
BRAKER='https://raw.githubusercontent.com/Gaius-Augustus/BRAKER/v3.0.8/example/'
BAM=['https://bioinf.uni-greifswald.de/augustus/datasets/RNAseq.bam','https://topaz.gatech.edu/GeneMark/Braker/RNAseq.bam']

def table(path, head, rows):
    with path.open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n'); w.writerow(head); w.writerows(rows)
def fasta(path, records):
    with path.open('w') as f:
        for name,seq in records:
            f.write('>'+name+'\n'); f.writelines(seq[i:i+80]+'\n' for i in range(0,len(seq),80))
def records(path):
    name=None; parts=[]
    with path.open() as f:
        for line in f:
            if line.startswith('>'):
                if name is not None: yield name,''.join(parts)
                name=line[1:].strip().split()[0]; parts=[]
            elif name is not None: parts.append(line.strip())
    if name is not None: yield name,''.join(parts)
def generate(d):
    r=random.Random(SEED); dna=lambda n: ''.join(r.choices('ACGT',k=n))
    g=list(dna(300000)); family=dna(600); truth=[]
    for i in range(30):
        start=5000+i*9500; seq=list(family)
        for j in r.sample(range(600),6): seq[j]=r.choice('ACGT'.replace(seq[j],''))
        g[start:start+600]=seq; truth.append((start+1,start+600))
    fasta(d/'synthetic.fasta',[('chr01',''.join(g))]); fasta(d/'truth_family.fasta',[('REPEAT_01',family)])
    table(d/'truth.tsv',['start','end'],truth)
    return truth

def score(mask,truth,ev):
    # Union of all RepeatMasker hits, independent of the inferred family name.
    observed=set()
    for l in mask.read_text(errors='replace').splitlines():
        x=l.split()
        if len(x)>10 and x[0].isdigit() and x[4]=='chr01':
            a,b=int(x[5]),int(x[6]); observed.update(range(a,b+1))
    expected=set().union(*(set(range(a,b+1)) for a,b in truth)); tp=len(expected&observed); fp=len(observed-expected); fn=len(expected-observed)
    recall=tp/len(expected); precision=tp/len(observed) if observed else 0
    table(ev/'repeat_discovery.tsv',['truth_bp','masked_bp','TP','FP','FN','recall','precision'],[(len(expected),len(observed),tp,fp,fn,recall,precision)])
    return recall>=.90 and precision>=.90

class Run:
    def __init__(self,a,w,ev): self.a=a; self.w=w; self.ev=ev; self.rows=[]; self.downloads=[]
    def status(self,n,s,note): self.rows.append((n,s,note)); print(n,s,note,flush=True); return s=='PASS'
    def call(self,n,env,tool,args,check=None,cwd=None):
        prefix=self.a.env_root/env
        if not (prefix/'bin'/tool).exists(): return self.status(n,'SKIP','Executable absent from selected environment')
        cmd=[self.a.conda,'run','--no-capture-output','-p',str(prefix),tool]+list(map(str,args))
        try:
            with (self.ev/(n+'.log')).open('w') as log:
                log.write(repr(cmd)+'\n'); log.flush(); p=subprocess.Popen(cmd,cwd=cwd or self.w,stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
                try: code=p.wait(timeout=self.a.timeout)
                except subprocess.TimeoutExpired:
                    os.killpg(p.pid,signal.SIGTERM)
                    try: p.wait(timeout=10)
                    except subprocess.TimeoutExpired: os.killpg(p.pid,signal.SIGKILL); p.wait()
                    return self.status(n,'FAIL','Timeout')
            if code: return self.status(n,'FAIL',f'Exit {code}')
            if check is not None and not check(): return self.status(n,'FAIL','Output/benchmark check failed')
            return self.status(n,'PASS','Command and output checks completed')
        except Exception as e: return self.status(n,'FAIL',str(e))
    def fetch(self,n,urls,dest,maxbytes):
        for url in urls:
            part=dest.with_suffix(dest.suffix+'.part')
            try:
                with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'reproducible-genomics-benchmark/1.0'}),timeout=60) as src,part.open('wb') as out:
                    total=0
                    while True:
                        chunk=src.read(1024*1024)
                        if not chunk: break
                        total+=len(chunk)
                        if total>maxbytes: raise ValueError('Download limit exceeded')
                        out.write(chunk)
                if total<100: raise ValueError('Unexpectedly short download')
                part.replace(dest); self.downloads.append((n,url,total,hashlib.sha256(dest.read_bytes()).hexdigest())); return self.status(n,'PASS','Public input downloaded')
            except Exception as e:
                part.unlink(missing_ok=True); print(n,str(e),flush=True)
        return self.status(n,'FAIL','Public download failed')
    def finish(self):
        table(self.ev/'stage_status.tsv',['stage','status','note'],self.rows)
        table(self.ev/'public_sources.tsv',['dataset','url','bytes','sha256'],self.downloads)
        (self.ev/'README.txt').write_text('Synthetic repeat benchmark; optional explicitly sourced public controls. No private research inputs. Logs are private; no FASTA, BAM or database files archived. PASS on public controls means execution/output, not biological accuracy.\n')
        arc=self.w.with_suffix('.tar.gz')
        with tarfile.open(arc,'w:gz') as t: t.add(self.ev,arcname='evidence')
        Path(str(arc)+'.sha256').write_text(hashlib.sha256(arc.read_bytes()).hexdigest()+'  '+arc.name+'\n'); print('RESULTS:',arc,sep='\n')

def repeat(r):
    d=r.w/'repeats'; d.mkdir(); truth=generate(d); freq=d/'frequency.txt'; lib=d/'discovered.fasta'
    if r.call('RepeatScout_lmers','repeatscout','build_lmer_table',['-sequence',d/'synthetic.fasta','-freq',freq,'-l',12],lambda:freq.is_file() and freq.stat().st_size>0):
        if r.call('RepeatScout_discovery','repeatscout','RepeatScout',['-sequence',d/'synthetic.fasta','-freq',freq,'-output',lib,'-l',12],lambda:lib.is_file() and any(records(lib))):
            table(r.ev/'discovered_families.tsv',['family','length_bp'],[(f'Family_{i:03d}',len(s)) for i,(_,s) in enumerate(records(lib),1)])
            m=d/'masked'; m.mkdir(); r.call('RepeatScout_remasking','repeticiones','RepeatMasker',['-engine','rmblast','-lib',lib,'-pa',1,'-dir',m,d/'synthetic.fasta'],lambda:score(m/'synthetic.fasta.out',truth,r.ev))

def unzip(src,dest):
    with gzip.open(src,'rb') as a,dest.open('wb') as b: shutil.copyfileobj(a,b)
    if not any(records(dest)): raise ValueError('Invalid FASTA download')

def public(r):
    d=r.w/'public_controls'; d.mkdir()
    # Small curated functional annotation control: known public yeast proteins from the fixed NCBI assembly.
    if r.fetch('NCBI_yeast_proteins',[NCBI+'protein.faa.gz'],d/'yeast.faa.gz',20_000_000):
        try:
            unzip(d/'yeast.faa.gz',d/'yeast.faa'); seqs=[(name,s.rstrip('*')) for name,s in records(d/'yeast.faa') if 200<=len(s.rstrip('*'))<=600 and '*' not in s.rstrip('*')][:12]
            if len(seqs)!=12: raise ValueError('Too few public control proteins')
            fasta(d/'public_subset.faa',seqs)
            def ipr_check():
                path=d/'interpro.tsv'; counts=collections.Counter(); ids=set()
                for l in path.read_text().splitlines():
                    v=l.split('\t')
                    if len(v)>=13: counts[v[3]]+=1; ids.add(v[0])
                table(r.ev/'interpro_summary.tsv',['input_proteins','proteins_with_hits','matches'],[(12,len(ids),sum(counts.values()))]); return bool(ids)
            r.call('InterProScan_public_proteins','annot_env','interproscan.sh',['-i',d/'public_subset.faa','-o',d/'interpro.tsv','-f','TSV','-appl','Pfam','-dp','-iprlookup','-goterms','-cpu',r.a.threads],ipr_check,cwd=d)
        except Exception as e: r.status('InterProScan_public_proteins','FAIL',str(e))
    # Official small BRAKER integration fixture; not a prediction accuracy benchmark.
    b=d/'braker_input'; b.mkdir()
    good=[r.fetch('BRAKER_'+x,[BRAKER+x],b/x,100_000_000) for x in ['genome.fa','proteins.fa']]
    if all(good) and r.fetch('BRAKER_RNAseq',BAM,b/'RNAseq.bam',220_000_000):
        prefix=r.a.env_root/'braker3'; candidates=[prefix/'config',prefix/'share'/'augustus'/'config',*prefix.glob('share/augustus-*/config')]
        src=next((x for x in candidates if (x/'species').is_dir()),None)
        if src is None: r.status('BRAKER3_public_fixture','SKIP','Cannot locate isolated AUGUSTUS configuration; no shared config modified')
        else:
            config=b/'augustus_config'; shutil.copytree(src,config,symlinks=False)
            out=b/'run'; args=['--genome='+str(b/'genome.fa'),'--prot_seq='+str(b/'proteins.fa'),'--bam='+str(b/'RNAseq.bam'),'--workingdir='+str(out),'--AUGUSTUS_CONFIG_PATH='+str(config),'--species=portfolio_control','--threads='+str(r.a.threads),'--skipOptimize','--gff3']
            def braker_check():
                gff=out/'braker.gff3'; counts=collections.Counter()
                for l in gff.read_text().splitlines():
                    v=l.split('\t')
                    if len(v)==9 and not l.startswith('#'): counts[v[2]]+=1
                table(r.ev/'braker_features.tsv',['feature','records'],sorted(counts.items())); return counts['gene']>0 and counts['CDS']>0
            r.call('BRAKER3_public_fixture','braker3','braker.pl',args,braker_check,cwd=b)
    r.status('eggNOG_mapper','PENDING','Requires configured compatible local annotation database; no automatic large database download')

def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--env-root',type=Path); p.add_argument('--out',type=Path); p.add_argument('--conda',default='conda'); p.add_argument('--threads',type=int,default=4); p.add_argument('--timeout',type=int,default=3600); p.add_argument('--public-controls',action='store_true'); p.add_argument('--busco-lineage',help='Optional absolute local lineage directory for offline BUSCO'); p.add_argument('--self-test',action='store_true'); a=p.parse_args()
    if a.self_test:
        with tempfile.TemporaryDirectory() as t:
            d=Path(t); truth=generate(d); assert len(truth)==30 and len(next(records(d/'synthetic.fasta'))[1])==300000
            fake=d/'fake.out'; fake.write_text(''.join(f'100 0 0 0 chr01 {x} {y} (0) + repeat DNA 1 600 (0) 1\n' for x,y in truth)); assert score(fake,truth,d)
            fake.write_text('100 0 0 0 chr01 1 300000 (0) + repeat DNA 1 600 (0) 1\n'); assert not score(fake,truth,d)
        print('PASS: synthetic generation, perfect recovery, false-positive rejection'); return
    if not a.env_root or not a.out or not 1<=a.threads<=8 or a.timeout<1: p.error('Required --env-root, --out; threads 1–8; positive timeout')
    a.env_root=a.env_root.resolve(); a.out.mkdir(parents=True,exist_ok=True); w=Path(tempfile.mkdtemp(prefix='P07_P08_advanced_'+time.strftime('%Y%m%d_%H%M%S')+'_',dir=a.out.resolve())); ev=w/'evidence'; ev.mkdir(); r=Run(a,w,ev)
    try:
        repeat(r)
        if a.public_controls: public(r)
        else: r.status('public_controls','SKIP','Not requested; no network downloads')
        r.status('HiC_PoreC','PENDING','No dedicated scaffolder/contact-read integration benchmark in this run')
    finally: r.finish()
if __name__=='__main__': main()
