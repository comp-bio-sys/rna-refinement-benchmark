"""Scalar diagnostic around the unedited QRNAS 0.3.2 line-search function.

Standalone numerical unit test only. Run locally from the pinned GPLv3+ source archive.
The scalar harness never reads, alters or optimizes a study structure.
"""
from qrstd3_run import ROOT,WORK,OUT,q
import os,subprocess,tarfile,hashlib,io,csv,json,math
from pathlib import Path
archive=ROOT/'tools/qrnas-0.3.2.tar.gz'
archive_sha='b6b76d00d7f95eecbcebced482ae9d7e03ec8732a5b0152bb9e999038bfa08fd'
prefix=r"""
#include <cmath>
#include <iomanip>
#include <iostream>
using std::sqrt;
using std::fabs;
namespace TConsts {double MAXSTEP, MINSTEP; const unsigned int TALKATIVE=0;}
double x=0, optimum=0, best=0, x_best=0;
int evaluations=0;
// E'(0)=-1. During one line search the gradient at zero remains fixed.
// Blowguard normalization therefore leaves the gradient unchanged.
double energy(double z) { return (z-optimum)*(z-optimum)/(2*optimum); }
bool bShiftAllMolecules(double factor) {x += factor*(-1.0);return true;}
double dTotalEnergy(double& molecular) {
    ++evaluations;
    molecular=energy(x);
    if(molecular<best){best=molecular;x_best=x;}
    return molecular;
}
"""
suffix=r"""
int main() {
    std::cout << std::setprecision(17);
    std::cout<<"settings,maxstep,minstep,optimum_fraction,returned_fraction,best_visited_fraction,evaluations,energy_initial,energy_at_return,energy_best_visited,reported_approximation\n";
    for (int j=0;j<=1;++j) {
        TConsts::MAXSTEP=j ? .02 : .0001;
        TConsts::MINSTEP=j ? .00001 : .00000001;
        double scale=TConsts::MAXSTEP;
        for (int k : {10,25,55,60,65,70,80,90,100}) {
            x=0;optimum=scale*(k/100.0);best=energy(0);x_best=0;evaluations=0;
            double emol=0;
            double reported=dGoldenMinimStep(emol);
            std::cout << (j?"accelerated":"standard")<<","<<scale<<","<<TConsts::MINSTEP<<","
                <<optimum/scale<<","<<x/scale<<","<<x_best/scale<<","<<evaluations<<","
                <<energy(0)<<","<<energy(x)<<","<<best<<","<<reported<<"\n";
        }
    }
}
"""
def run():
    assert q.digest(archive)==archive_sha
    with tarfile.open(archive,mode='r:gz') as f:raw=f.extractfile('QRNAS-0.3.2/main.cpp').read()
    assert raw==(ROOT/'tools/qrnas/main.cpp').read_bytes()
    start=raw.index(b'double dGoldenMinimStep(double& _dMolEnergy_)\n{')
    end=raw.index(b'\n}',start)+2
    routine=raw[start:end]
    base=WORK/'scalar_test';base.mkdir(parents=True,exist_ok=True)
    source=base/'unit.cpp';exe=base/'scalar'
    source.write_bytes(prefix.encode()+routine+suffix.encode())
    cxx=os.environ.get('CXX','clang++')
    subprocess.run([cxx,'-std=c++11','-O0',str(source),'-o',str(exe)],cwd=base,check=True)
    result=subprocess.check_output([exe],cwd=base,text=True,timeout=10)
    rows=list(csv.DictReader(io.StringIO(result)))
    assert len(rows)==18
    cases=[r for r in rows if abs(float(r['optimum_fraction'])-.7)<1e-10]
    assert len(cases)==2
    for r in cases:
        assert abs(float(r['returned_fraction'])-1)<1e-9 and float(r['energy_at_return'])>float(r['energy_best_visited'])
        print(r)
    q.atomic(OUT/'50/search_unit.csv',result)
    q.atomic(OUT/'50/search_source.json',json.dumps(dict(archive_sha256=archive_sha,
           url='https://codeload.github.com/sunandanmukherjee/QRNAS/tar.gz/refs/tags/v0.3.2',
           main_sha256=hashlib.sha256(raw).hexdigest(),routine_sha256=hashlib.sha256(routine).hexdigest(),
           first_line=1+raw[:start].count(b'\n'),last_line=1+raw[:end].count(b'\n'),
           compiler=subprocess.check_output([cxx,'--version'],text=True).splitlines()[0],
           flags='-std=c++11 -O0',harness_sha256=q.digest(source)),indent=2)+'\n')
if __name__=='__main__':run()
