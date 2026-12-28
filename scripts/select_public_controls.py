#!/usr/bin/env python3
"""Select exactly the observed public RefSeq accessions; no inferred family labels."""
import argparse,gzip,csv
from pathlib import Path
ACCESSIONS=['NP_009396.2','NP_009563.1','NP_010255.1','NP_010452.1','NP_011708.3','NP_013582.1']
def select(lines):
    records={}; key=None
    for line in lines:
        if line.startswith('>'):
            key=line[1:].split()[0]
            if key in ACCESSIONS: records[key]=[]
        elif key in ACCESSIONS: records[key].append(line.strip())
    if set(records)!=set(ACCESSIONS): raise ValueError('Missing expected RefSeq accessions')
    return [(f'Control_{i:03d}',a,''.join(records[a]).rstrip('*')) for i,a in enumerate(ACCESSIONS,1)]
if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('proteome',type=Path); p.add_argument('output',type=Path); a=p.parse_args()
    op=gzip.open if a.proteome.suffix=='.gz' else open
    with op(a.proteome,'rt') as f: rows=select(f)
    with a.output.open('w') as f:
        for ident,acc,seq in rows: f.write(f'>{ident}\n{seq}\n')
