"""Public R-SIM search menu only. No form submission, compound data or sequence transfer."""
from html.parser import HTMLParser
from pathlib import Path
import argparse, csv, hashlib, io, json, re, subprocess
root=Path(__file__).resolve().parents[1]
output=root/'results/rsim4'
BASE='https://web.iitm.ac.in/bioinfo2/R_SIM/'
class Menu(HTMLParser):
    def __init__(self):
        super().__init__();self.active=False;self.values=[];self.menus=0;self.rows=[];self.row=[];self.buf=[];self.intd=False
    def handle_starttag(self,tag,attrs):
        values=dict(attrs)
        if tag=='select':
            self.active=values.get('name')=='pdb_id'
            self.menus+=self.active
        elif tag=='option' and self.active:
            value=values.get('value','').strip().upper()
            if value:self.values.append(value)
        elif tag=='tr':self.row=[]
        elif tag in ('td','th'):self.buf=[];self.intd=True
    def handle_endtag(self,tag):
        if tag=='select':self.active=False
        if tag in ('td','th'):
            self.intd=False;self.row.append(' '.join(' '.join(self.buf).split()))
        if tag=='tr' and self.row:self.rows.append(self.row)
    def handle_data(self,data):
        if self.intd:self.buf.append(data)
def get(filename):
    data=subprocess.check_output(['curl','-fsSL','--max-time','40',BASE+filename])
    p=Menu();p.feed(data.decode('utf-8',errors='replace'))
    return p,hashlib.sha256(data).hexdigest()
def download():
    menu,h=get('search.html')
    assert menu.menus==1 and len(menu.values)>0
    assert all(re.fullmatch(r'[0-9][A-Z0-9]{3}',v) for v in menu.values),menu.values
    stats,h2=get('Statistics.html')
    keep=[r for r in stats.rows if len(r)==3 and r[0] in ('Number of entries','Number of experimental RNA-small molecule complexes','Year of publication')]
    assert len(keep)==3,stats.rows[:9]
    return dict(form=BASE+'search.html',form_sha256=h,field='pdb_id',
                option_values=menu.values,statistics=BASE+'Statistics.html',statistics_sha256=h2,
                version_summary={k:{'v1':x,'v2':y} for k,x,y in keep})
def calc(d):
    options=d['option_values'];unique=set(options)
    assert d['field']=='pdb_id' and d['form']==BASE+'search.html' and d['statistics']==BASE+'Statistics.html'
    assert all(re.fullmatch(r'[0-9][A-Z0-9]{3}',v) for v in options) and len(options)>0
    with (root/'results/exposure4/target_dates.csv').open() as f:targets=list(csv.DictReader(f))
    assert len(targets)==len({t['code'] for t in targets})==10
    history=set((root/'data/expansion/history/boltz_accessions.txt').read_text().split())
    # Link only to already frozen historical comparisons. No R-SIM record
    # search or new sequence alignment is involved.
    def prior(name):
        with (root/'results/exposure4'/(name+'.csv')).open() as f:return list(csv.DictReader(f))
    alignments=prior('pdb_matches');families=prior('family_pdb')
    flags={t['code']:t for t in prior('target_flags') if t['model']=='boltz'}
    dates={t['code']:t['release'] for t in prior('dated_exemplars')}
    rows=[]
    for t in targets:
        q=t['code']
        near={r['chain'].split('_')[0].upper() for r in alignments if r['window']=='boltz' and r['query']==q and r['local80']=='True'}&unique
        family_ids=set(flags[q]['rfam_cm'].split('|'))
        related={r['pdb_id'].upper() for r in families if r['rfam_acc'] in family_ids}&unique&history
        assert all(dates[i]<'2023-06-01' for i in near|related)
        def dated(ids):return '|'.join(i+'@'+dates[i] for i in sorted(ids))

        rows.append(dict(code=t['code'],release=t['release'],released_before_boltz_pdb_cutoff=t['release']<'2023-06-01',
           in_public_rsim_pdb_menu=t['code'] in unique,menu_neighbours_pdb_80_80=dated(near),
           menu_related_family_pdb=dated(related),already_excluded_by_family_panel=flags[q]['v3_flag']=='True' or
           int(flags[q]['pdb_80_80_unique_sequences'])>0 or int(flags[q]['historical_family_entries'])>0 or
           int(flags[q]['rfam_seed_80_90_unique'])>0,rsim_v1_record_membership='unknown',
           boltz2_distillation_membership='unknown'))
    print('Menu options, unique PDB codes, historical RNA entry intersection, study intersection:',
         len(options),len(unique),len(history&unique),sum(r['in_public_rsim_pdb_menu'] for r in rows))
    print(d['version_summary'])
    assert all(r['already_excluded_by_family_panel'] for r in rows if r['menu_neighbours_pdb_80_80'] or r['menu_related_family_pdb'])
    out=io.StringIO();w=csv.DictWriter(out,fieldnames=rows[0],lineterminator='\n');w.writeheader();w.writerows(rows)
    return out.getvalue()
def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--fetch',action='store_true')
    args=parser.parse_args()
    evidence=output/'menu_metadata.json';table=output/'pdb_check.csv'
    if args.fetch:
        if evidence.exists() or table.exists():raise SystemExit('Use a clean working copy for a fresh public snapshot.')
        from datetime import date
        d=download();d['retrieved']=date.today().isoformat()
        csv_text=calc(d);output.mkdir(exist_ok=True,parents=True)
        evidence.write_text(json.dumps(d,indent=2)+'\n');table.write_text(csv_text)
    else:
        d=json.loads(evidence.read_text());assert calc(d)==table.read_text()
        print('Verified the ten PDB identifiers against the saved public search options.')
if __name__=='__main__':main()
