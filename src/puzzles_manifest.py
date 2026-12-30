"""Reconcile Round V Figures 3 and 6 with pinned PDB files and RCSB coordinates."""
from puzzles_fetch import targets,download,cache,site,output,root,score_url
from puzzles_refs import codes
import hashlib,re,collections,concurrent.futures,html,json,csv,math,statistics
PAPER='https://doi.org/10.1038/s41592-024-02543-9'
refmap=dict(s.split(':') for s in ('PZ16a:6Y0YA PZ16b:6Y0TA PZ18:5TPYA PZ22:6JQ5A PZ23:6E8UB PZ24:6OL3C PZ25:6P2HA PZ29:6TB7A PZ30:7BG9B PZ31:7MLXR PZ32:7EOJA PZ33:7ELPA PZ34:7V9EA PZ35:7QR4B PZ36:7QR3C PZ37:8GXCA PZ38:8HB8A PZ39:8DP3R').split())
def classification(g,lab):
    # Primary 3D generation family where explicitly supported by Round V Methods.
    # Manual/hybrid and insufficiently specified workflows are separated.
    if lab in ('Kollmann','Yang','YangServer'):return 'deep learning'
    if lab in ('3dRNA','RNAComposer','Szachniuk','Xiao','YagoubAli','Xiong','RW3D'):return 'fragment assembly'
    if lab in ('SimRNA','iFoldRNA','Ding','Perez','Boniecki','SoutheRNA'):return 'physics'
    if lab=='Das':
        if 'SWM' in g:return 'physics'
        if any(s in g for s in ['FARFAR','TFN','ARES']):return 'fragment assembly'
    if lab in ('Das','Bujnicki','LCBio','Chen','Dokholyan'):return 'human-guided'
    return 'unclassified'
def prior(g,lab):
    if lab=='LCBio':return 'QRNAS reported'
    if lab=='Bujnicki':return 'QRNAS possible'
    if lab=='Boniecki':return 'none reported'
    if lab=='Ding':return 'DMD reported'
    if lab=='Xiong':return 'BRiQ reported'
    return 'unknown'
def records(path):return list(csv.DictReader(path.open()))
def key(r):return '_'.join([r['PZ'],r['Groups'],r['model']])
def write_csv(name,data):
    with (output/name).open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(data[0]));writer.writeheader();writer.writerows(data)
def scan(f):
    r={}
    for l in f.read_text().splitlines():
        if l.startswith('ATOM') and l[17:20].strip() in ('A','C','G','U'):
            k=(l[21:27],l[17:20].strip())
            r.setdefault(k,{})[l[12:16].strip()]=tuple(map(float,[l[30:38],l[38:46],l[46:54]]))
    d=collections.defaultdict(list)
    for (num,b),a in r.items():
        for x,y in [('P',"O5'"),("C1'",'N9' if b in ('A','G') else 'N1'),("C1'","O4'"),("C4'","C5'"),('N1','C2'),('C4','C5'),('C2','N3'),('N3','C4'),('C5','C6'),('C6','N1')]:
            if x in a and y in a:d[(x,y)].append(math.dist(a[x],a[y]))
    bad=[x+'-'+y for (x,y),dist in d.items() if len(dist)>len(r)/5 and statistics.median(dist)>2.]
    return len(r),len(set(k[0][0] for k in r)),'|'.join(bad)
def main():
    sources={r['id']:r for r in records(output/'coordinate_sources.csv')}
    human_server={}
    for mode in ('server','human'):
        f='df_'+mode+'RMSD.csv'
        download(score_url.split('/Figure6/')[0]+'/Figure3/'+f,output/f)
        for r in records(output/f):
            assert key(r) not in human_server
            human_server[key(r)]=(mode,r['Groups_new'])
    refs={}
    for t,pair in sorted(refmap.items()):
        ident,chain=pair[:4],pair[4]
        url=f'https://files.rcsb.org/download/{ident}.pdb'
        fp=cache/(ident+'.pdb');download(url,fp)
        lines=fp.read_text().splitlines()
        res=next(l.split()[3] for l in lines if l.startswith('REMARK   2 RESOLUTION.'))
        points={l[30:54] for l in lines if l.startswith(('ATOM','HETATM')) and l[21]==chain}
        f=output/t/(t+'_solution_0.pdb')
        coords=[l[30:54] for l in f.read_text().splitlines() if l.startswith('ATOM') and l[21]==chain and l[17:20].strip() in ('A','U','C','G')]
        shared=sum(p in points for p in coords)
        assert len(coords)>0 and shared/len(coords)>.95,(t,shared,len(coords))
        refs[t]=dict(target=t,reference_id=ident,reference_chain=chain,resolution=res,matching_xyz=shared,reference_xyz=len(coords),RCSB_url=url,reference_url=sources[t+'_solution_0']['url'])
    write_csv('reference_qc.csv',list(refs.values()))
    out=[]
    for r in records(output/'roundV.csv'):
        t,g,rank=r['PZ'],r['Groups'],r['model']
        if t not in targets:continue
        model=key(r); mode,lab=human_server[model]; meta=refs.get(t,{})
        n,nchain,bad=scan(root/sources[model]['file'])
        reason=''
        if t=='PZ11':reason='unverified reference deposition'
        elif nchain!=1:reason='multiple RNA chains'
        elif 'POSTDEADLINE' in g.upper():reason='postdeadline label'
        elif bad:reason='systematic atom-label anomaly'
        out.append(dict(model_id=model,pool='RNA-Puzzles',target=t,group=g,rank=rank,method_family=classification(g,lab),length=n,resolution=meta.get('resolution',''),reference_id=meta.get('reference_id',''),model_path=sources[model]['file'],reference_path=sources[t+'_solution_0']['file'],source_url=sources[model]['url'],submission_mode=mode,lab=lab,reference_chain=meta.get('reference_chain',''),prior_refinement=prior(g,lab),target_length_published=r['length'],rna_chains=nchain,suspect_bonds=bad,exclusion=reason))
    out.sort(key=lambda r:r['model_id'])
    write_csv('manifest_all.csv',out)
    write_csv('manifest.csv',[r for r in out if not r['exclusion']])
    canonical={}
    dup=[]
    for r in out:
        if r['exclusion']:continue
        # The order of atom records, residue numbering, chain labels and B factors
        # are not part of this duplicate identifier. Keep atom names and bases.
        lines=(root/r['model_path']).read_bytes().splitlines()
        key_xyz=hashlib.sha256(b''.join(sorted(l[12:16]+l[17:20]+l[30:54] for l in lines if l.startswith(b'ATOM')))).hexdigest()
        first=canonical.setdefault((r['target'],key_xyz),r['model_id'])
        dup.append(dict(model_id=r['model_id'],target=r['target'],coordinates_sha256=key_xyz,representative=first,duplicate=int(first!=r['model_id'])))
    write_csv('duplicates.csv',dup)
    print('Unique coordinate sets',len(canonical))
    print('Reviewed',len(out),collections.Counter(r['exclusion'] or 'included' for r in out))
    print('Targets',collections.Counter(r['target'] for r in out if not r['exclusion']))
    print('Families',collections.Counter(r['method_family'] for r in out if not r['exclusion']))
if __name__=='__main__':main()
