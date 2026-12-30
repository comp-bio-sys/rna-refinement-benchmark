#!/usr/bin/env python3
"""Compare independently scored, original RNA-Puzzles models with published Figure 6 values."""
from pathlib import Path
import csv, json, statistics, subprocess, sys
from scipy.stats import spearmanr
from validation import ROOT, WORK, RESULTS

def read(path):
    with path.open() as f: return list(csv.DictReader(f))

def main():
    demo=WORK/'control_inputs'
    demo.mkdir(parents=True,exist_ok=True)
    puz=ROOT/'data/puzzles'
    scores={'_'.join((r['PZ'],r['Groups'],r['model'])):float(r['clash']) for r in read(puz/'roundV.csv') if r['clash']}
    by_tgt={}
    for candidate in sorted(read(puz/'manifest.csv'),key=lambda x:x['model_id']):
        if candidate['rank']!='1' or candidate['model_id'] not in scores: continue
        mid=candidate['model_id']
        path=ROOT/candidate['model_path']
        recs=[x for x in path.read_text().splitlines() if x.startswith(('ATOM','HETATM'))]
        if not recs or any(x.startswith('HETATM') or x[17:20].strip() not in ('A','C','G','U') or x[12:16].strip().startswith(('H','D')) or x[26]!=' ' or float(x[54:60])<.02 for x in recs): continue
        by_tgt.setdefault(candidate['target'],(mid,path))
    ids=[]
    for mid,path in by_tgt.values():
        out=demo/(mid+'.pdb')
        if not out.exists(): out.symlink_to(path)
        ids.append(mid)
    index=WORK/'control_ids.txt'
    index.write_text('\n'.join(ids)+'\n')
    subprocess.run([sys.executable,str(ROOT/'src/validation.py'),'controls','--inputs',str(demo),'--ids',str(index),'--verify','--workers','2'],check=True)
    points=[]
    for r in read(RESULTS/'controls.csv'):
        mid=r['id']
        a=scores[mid]
        b=float(r['clashscore'])
        points.append(dict(id=mid,archive_clashscore=a,local_clashscore=b,absolute_error=abs(b-a),matches_two_decimals=round(b,2)==a))
    with (RESULTS/'roundV_concordance.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=points[0]);writer.writeheader();writer.writerows(points)
    stats=dict(controls=len(points),agree_after_rounding=sum(p['matches_two_decimals'] for p in points),
               median_absolute_error=statistics.median(p['absolute_error'] for p in points),
               max_absolute_error=max(p['absolute_error'] for p in points),
               spearman=float(spearmanr([p['archive_clashscore'] for p in points],[p['local_clashscore'] for p in points]).statistic))
    print(stats)
    (RESULTS/'roundV_concordance.json').write_text(json.dumps(stats,indent=2)+'\n')
if __name__=='__main__': main()
