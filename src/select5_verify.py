"""One offline check for v5 selection, post-lock scaffold and optional alternative-copy results."""
from pathlib import Path
import subprocess,sys
def invoke(script,*args):
 subprocess.run([sys.executable,'-B',f'src/select5_{script}.py',*args],check=True)
if __name__=='__main__':
 if not __debug__:raise SystemExit('Enable assertions.')
 for script in ('freeze','audit','ledger','ties','copies','scaffold','broader'):invoke(script,'--verify')
 if '--outcomes' in sys.argv:invoke('rescore','--verify')
 if '--recompile' in sys.argv:invoke('scaffold','--rebuild-check')
 print('All requested extension reference checks passed.')
