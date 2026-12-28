#!/usr/bin/env python3
"""Independent synthetic assembly/annotation integration benchmark. Python >=3.8."""
import argparse, csv, gzip, hashlib, json, os, random, signal, subprocess, tarfile, tempfile, time
from pathlib import Path

SEED=731921
BASES='ACGT'
AA='ACDEFGHIKLMNPQRSTVWY'
CODONS=dict(zip(AA,'GCT TGT GAT GAA TTT GGT CAT ATT AAA CTG ATG AAT CCT CAA CGT TCT ACT GTT TGG TAT'.split()))
CODONS_REV={v:k for k,v in CODONS.items()}; CODONS_REV['TAA']='*'
def rc(s): return s.translate(str.maketrans('ACGT','TGCA'))[::-1]
def dna(r,n): return ''.join(r.choices(BASES,k=n))
def fasta(p, records):
    with open(p,'w') as f:
        for name,s in records:
            f.write('>'+name+'\n'); f.writelines(s[i:i+80]+'\n' for i in range(0,len(s),80))
def read_fasta(p):
    d={}; key=None
    with open(p) as f:
        for line in f:
            line=line.strip()
            if line.startswith('>'):
                key=line[1:].split()[0]
                if key in d: raise ValueError('duplicate FASTA ID: '+key)
                d[key]=''
            elif line:
                if key is None: raise ValueError('invalid FASTA')
                d[key]+=line.upper()
    if not d or any(not s for s in d.values()): raise ValueError('empty FASTA')
    return d
def tsv(p, header, rows):
    with open(p,'w',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n'); w.writerow(header); w.writerows(rows)
def mutate(r,s,rate):
    a=list(s)
    for i in r.sample(range(len(a)),int(len(a)*rate)): a[i]=r.choice(BASES.replace(a[i],''))
    return ''.join(a)
def fq(f,name,s): f.write('@'+name+'\n'+s+'\n+\n'+'I'*len(s)+'\n')
def generate_assembly(d,n=1200000,coverage=35):
    d.mkdir(parents=True); r=random.Random(SEED); g=list(dna(r,n)); rep=dna(r,1500)
    for i in range(1,7):
        at=n*i//8; g[at:at+len(rep)]=rep
    g=''.join(g); fasta(d/'reference.fasta',[('chr01',g)])
    pairs=(n*coverage+299)//300
    with gzip.open(d/'R1.fastq.gz','wt',compresslevel=3) as a,gzip.open(d/'R2.fastq.gz','wt',compresslevel=3) as b:
        for i in range(pairs):
            ins=r.randint(320,440); x=r.randrange(n-ins+1); s=g[x:x+ins]
            fq(a,f'pair_{i:07d}/1',mutate(r,s[:150],.001)); fq(b,f'pair_{i:07d}/2',mutate(r,rc(s[-150:]),.001))
    counts={}
    for label,rate,lo,hi in [('ont',.025,8000,20000),('hifi',.001,10000,18000)]:
        total=i=0
        with gzip.open(d/(label+'.fastq.gz'),'wt',compresslevel=3) as f:
            while total<n*coverage:
                size=r.randint(lo,hi); x=r.randrange(n-size+1); s=g[x:x+size]
                if r.randrange(2): s=rc(s)
                fq(f,f'{label}_{i:06d}',mutate(r,s,rate)); total+=size; i+=1
        counts[label]={'reads':i,'bases':total,'substitution_rate':rate}
    return {'seed':SEED,'reference_bp':n,'paired_reads':pairs,'short_read_bases':pairs*300,'long_reads':counts,'error_model':'substitutions only; not a platform-calibrated simulator'}
def generate_annotation(d):
    d.mkdir(parents=True); r=random.Random(SEED+1); g=list(dna(r,60000)); rep=dna(r,480); repeats=[]
    for i,x in enumerate(range(30000,54000,2000),1):
        g[x:x+len(rep)]=rep; repeats.append(('chr01',x+1,x+len(rep),'REPEAT_01'))
    proteins={}; truth=[]; features=[]
    for i,x in enumerate([2000,8000,14000,20000],1):
        name=f'GENE_{i:05d}'; tx=name+'.t1'; strand='+' if i%2 else '-'; prot='M'+''.join(r.choices(AA,k=149)); proteins[tx]=prot
        cds=''.join(CODONS[a] for a in prot)+'TAA'; pieces=[cds[:225],cds[225:]]; intervals=[(x,x+225),(x+325,x+553)]
        if strand=='-': intervals=[(x,x+228),(x+328,x+553)]; pieces=[rc(pieces[1]),rc(pieces[0])]
        for (a,b),s in zip(intervals,pieces): assert b-a==len(s); g[a:b]=s
        features.extend([('gene',x+1,x+553,strand,'.','ID='+name),('mRNA',x+1,x+553,strand,'.','ID='+tx+';Parent='+name)])
        for a,b in intervals: features.append(('CDS',a+1,b,strand,'0','Parent='+tx))
        truth.append((tx,strand,len(prot)))
    fasta(d/'genome.fasta',[('chr01',''.join(g))]); fasta(d/'repeat_library.fasta',[('REPEAT_01#DNA/Unknown',rep)])
    fasta(d/'reference_proteins.fasta',[(f'REF_{i:05d}',s) for i,s in enumerate(proteins.values(),1)])
    with open(d/'truth.gff3','w') as f:
        f.write('##gff-version 3\n')
        for kind,a,b,strand,phase,attr in features: f.write(f'chr01\tsynthetic\t{kind}\t{a}\t{b}\t.\t{strand}\t{phase}\t{attr}\n')
    tsv(d/'repeat_truth.tsv',['seqid','start','end','repeat'],repeats); tsv(d/'protein_truth.tsv',['transcript','strand','aa'],truth)
    return proteins,repeats

def extract(d):
    g=read_fasta(d/'genome.fasta'); groups={}
    for line in (d/'truth.gff3').read_text().splitlines():
        if line.startswith('#'): continue
        c,_,kind,a,b,_,strand,phase,attrs=line.split('\t')
        if kind!='CDS': continue
        a,b=int(a),int(b); assert 1<=a<=b<=len(g[c]) and phase=='0'
        parent=dict(s.split('=',1) for s in attrs.split(';'))['Parent']; groups.setdefault(parent,[]).append((c,a,b,strand))
    result={}
    for tx,parts in groups.items():
        strand=parts[0][3]; assert len({(p[0],p[3]) for p in parts})==1
        parts.sort(key=lambda p:p[1],reverse=strand=='-'); seq=''.join(g[c][a-1:b] if strand=='+' else rc(g[c][a-1:b]) for c,a,b,_ in parts)
        assert len(seq)%3==0
        protein=''.join(CODONS_REV[seq[i:i+3]] for i in range(0,len(seq),3)); assert protein.endswith('*') and '*' not in protein[:-1]
        result[tx]=protein[:-1]
    fasta(d/'predicted_from_truth.fasta',result.items()); return result

def metric(p):
    d=read_fasta(p); lengths=sorted(map(len,d.values()),reverse=True); total=sum(lengths); cum=0
    for i,l in enumerate(lengths,1):
        cum+=l
        if cum*2>=total: break
    return (len(lengths),total,l,i,round(100*sum(s.count('G')+s.count('C') for s in d.values())/total,3))
def repeat_check(path,truth,out):
    hits=[]
    for line in path.read_text(errors='replace').splitlines():
        v=line.split()
        if len(v)>10 and v[0].isdigit():
            try:
                if v[9]=='REPEAT_01': hits.append((v[4],int(v[5]),int(v[6])))
            except ValueError: continue
    rows=[]
    for c,a,b,rep in truth:
        covered=set()
        for cc,x,y in hits:
            if c==cc: covered.update(range(max(a,x),min(b,y)+1))
        rows.append((c,a,b,len(covered),round(len(covered)/(b-a+1),4)))
    tsv(out,['seqid','start','end','covered_bp','fraction'],rows)
    return all(x[-1]>=.90 for x in rows)

def diamond_check(path,proteins,out):
    seen={}
    for line in path.read_text().splitlines():
        q,s,pident,length,qlen,slen,*_=line.split('\t'); seen.setdefault(q,[]).append((s,float(pident),int(length),int(qlen),int(slen)))
    rows=[]
    for i,(q,p) in enumerate(proteins.items(),1):
        expected=f'REF_{i:05d}'; ok=any(s==expected and ident>=99 and length==qlen==slen==len(p) for s,ident,length,qlen,slen in seen.get(q,[])); rows.append((q,expected,len(p),ok))
    tsv(out,['query','expected_subject','length_aa','exact_match'],rows); return all(row[-1] for row in rows)

class Runner:
    def __init__(self,root,ev,threads,timeout): self.root=root; self.ev=ev; self.threads=threads; self.timeout=timeout; self.rows=[]
    def add(self,name,status,note): self.rows.append((name,status,note)); print(name,status,note,flush=True)
    def run(self,name,env,tool,args,cwd,check=None):
        prefix=self.root/env; exe=prefix/'bin'/tool
        if not exe.is_file(): self.add(name,'SKIP','Executable not found in requested environment'); return False
        cmd=['conda','run','--no-capture-output','-p',str(prefix),tool]+[str(a) for a in args]
        try:
            with open(self.ev/(name+'.log'),'w') as log:
                log.write('Command: '+repr(cmd)+'\n'); log.flush()
                p=subprocess.Popen(cmd,cwd=cwd,stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
                try: code=p.wait(timeout=self.timeout)
                except subprocess.TimeoutExpired:
                    os.killpg(p.pid,signal.SIGTERM)
                    try: p.wait(timeout=15)
                    except subprocess.TimeoutExpired: os.killpg(p.pid,signal.SIGKILL); p.wait()
                    self.add(name,'FAIL','Timeout'); return False
            if code!=0: self.add(name,'FAIL',f'Exit code {code}'); return False
            if check and not check(): self.add(name,'FAIL','Output check failed'); return False
            self.add(name,'PASS','Command and specified output check completed'); return True
        except Exception as e: self.add(name,'FAIL',str(e)); return False

def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--env-root',type=Path); p.add_argument('--out',type=Path); p.add_argument('--threads',type=int,default=4); p.add_argument('--memory-gb',type=int,default=12); p.add_argument('--timeout',type=int,default=1800); p.add_argument('--self-test',action='store_true'); a=p.parse_args()
    if a.self_test:
        with tempfile.TemporaryDirectory() as td:
            d=Path(td); truth,reps=generate_annotation(d/'annotation'); assert extract(d/'annotation')==truth
            stats=generate_assembly(d/'assembly',n=30000,coverage=1); assert metric(d/'assembly'/'reference.fasta')[1]==30000
            for label in ['R1','R2','ont','hifi']:
                with gzip.open(d/'assembly'/(label+'.fastq.gz'),'rt') as f: assert f.readline().startswith('@')
            print('PASS: fixture generation, reference metrics, four transcript translations (both strands), FASTQ output')
        return
    if not a.env_root or not a.out or a.threads<1 or a.memory_gb<1 or a.timeout<1: p.error('--env-root and --out required; positive resources')
    a.out.mkdir(parents=True,exist_ok=True); work=Path(tempfile.mkdtemp(prefix='P07_P08_synthetic_'+time.strftime('%Y%m%d_%H%M%S')+'_',dir=a.out.resolve())); ev=work/'evidence'; ev.mkdir(); r=Runner(a.env_root.resolve(),ev,a.threads,a.timeout)
    ann=work/'annotation'; truth,repeats=generate_annotation(ann)
    proteins=extract(ann); r.add('P08_CDS_extraction','PASS' if proteins==truth else 'FAIL','Known two-exon GFF3 fixture, both strands; not gene prediction'); tsv(ev/'cds_validation.tsv',['transcript','expected_aa','observed_aa','exact_match'],[(q,len(s),len(proteins.get(q,'')),proteins.get(q)==s) for q,s in truth.items()])
    (ann/'masked').mkdir()
    r.run('P08_RepeatMasker','repeticiones','RepeatMasker',['-engine','rmblast','-lib',ann/'repeat_library.fasta','-pa',1,'-dir',ann/'masked',ann/'genome.fasta'],ann,lambda:repeat_check(ann/'masked'/'genome.fasta.out',repeats,ev/'repeat_recovery.tsv'))
    db=r.run('P08_DIAMOND_db','annot_env','diamond',['makedb','--in',ann/'reference_proteins.fasta','--db',ann/'toy_db','--threads',a.threads],ann,lambda:(ann/'toy_db.dmnd').is_file())
    if db: r.run('P08_DIAMOND_search','annot_env','diamond',['blastp','--query',ann/'predicted_from_truth.fasta','--db',ann/'toy_db','--out',ev/'protein_hits.tsv','--outfmt','6','qseqid','sseqid','pident','length','qlen','slen','evalue','bitscore','--threads',a.threads],ann,lambda:diamond_check(ev/'protein_hits.tsv',proteins,ev/'protein_validation.tsv'))
    else: r.add('P08_DIAMOND_search','SKIP','Database creation failed')
    tsv(ev/'stage_status.tsv',['stage','status','note'],r.rows)
    (ev/'README.txt').write_text('All inputs generated independently from seed 731921 and 731922. Synthetic benchmark only. No thesis inputs. Logs are for private review and may contain local paths. PASS for assembler means nonempty parsed FASTA, not biological accuracy; inspect QUAST. Only evidence is archived, not sequence files.\n')
    arc=work.with_suffix('.tar.gz')
    with tarfile.open(arc,'w:gz') as tar: tar.add(ev,arcname='evidence')
    digest=hashlib.sha256(arc.read_bytes()).hexdigest(); Path(str(arc)+'.sha256').write_text(digest+'  '+arc.name+'\n')
    print('RESULTS:',arc,Path(str(arc)+'.sha256'),sep='\n',flush=True)
    return 1 if any(row[1]=='FAIL' for row in r.rows) else 0
if __name__=='__main__': raise SystemExit(main())
