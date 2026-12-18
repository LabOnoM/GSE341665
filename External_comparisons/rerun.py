"""Run from this directory. Requires R, limma, edgeR and jsonlite."""
from pathlib import Path
import csv, json, os, math, subprocess
def load(p):
    with open(p) as f:return list(csv.DictReader(f))
def same(a,b):
    if a==b:return True
    try:return math.isclose(float(a),float(b),rel_tol=1e-6,abs_tol=1e-10)
    except ValueError:return False
os.chdir(Path(__file__).parent)
Path('output').mkdir(exist_ok=True)
summary=[]
for key,args in json.load(open('comparisons.json')):
    out='output/'+key.replace('/','_')
    subprocess.run(['Rscript','--vanilla','geneset_tests.R',*args,'--out',out],check=True)
    a,b=load(key+'_reference.csv'),load(out+'_sets.csv')
    if len(a)!=len(b):raise ValueError(key)
    diffs=[(x['set'],c,x[c],y[c]) for x,y in zip(a,b) for c in x if not same(x[c],y[c])]
    summary.append(dict(contrast=key,sets=len(a),differences=diffs))
    Path('output/check.json').write_text(json.dumps(summary,indent=2))
if any(i['differences'] for i in summary):raise ValueError('See output/check.json for discrepancies')
print('Matched',sum(i['sets'] for i in summary),'rows')

