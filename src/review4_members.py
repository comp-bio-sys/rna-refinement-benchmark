"""Recheck both organizer source files locally from the complete target members."""
from pathlib import Path
import gzip,sys
import refs4 as ref
D=ref.ROOT/'results/review4'
def execute(build=False):
    for r in ref.get_csv('artifacts.csv'):
        mid=r['target']
        target=D/(r['complex_id']+'.pdb.gz')
        if build:
            data,_=ref.read_archive(ref.CACHE/'hybrid',r['hybrid_member'])
            assert ref.sha(data)==r['hybrid_sha256']
            target.write_bytes(gzip.compress(data,mtime=0))
        hybrid=gzip.decompress(target.read_bytes())
        raw=(ref.ROOT/'data/casp/ref'/(mid+'.pdb')).read_bytes()
        assert ref.sha(raw)==r['rna_sha256'] and ref.sha(hybrid)==r['hybrid_sha256']
        digest,n,chains=ref.match(mid,raw,hybrid)
        assert (digest,str(n),str(chains))==(r['shared_postserial_sha256'],r['identical_lines_after_splitlines'],r['hybrid_atom_chains'])
        print(mid,r['raw_atom_records'],'RNA atom records agree with',r['complex_id'])
if __name__=='__main__':execute('--build' in sys.argv)

