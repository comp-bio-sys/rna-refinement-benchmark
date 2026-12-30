"""Obtain reference deposition headers; cross-check chain membership by coordinates."""
from puzzles_fetch import targets,download,cache,site,output,root
import re,collections,concurrent.futures,html,json,csv
codes='5lys 5lyu 5lyv 5iem 6y0y 6y0t 5tpy 6jq5 6jq6 6e8u 6p2h 6tb7 6ol3 7bg9 7mlx 7eoj 7elp 7elq 7elr 7els 7v9e 8dp3 7qr4 7qr3 8gxc 8hb8'.upper().split()
def fetch(p):
    url='https://files.rcsb.org/download/'+p+'.pdb'
    f=cache/(p+'.pdb')
    download(url,f)
    lines=f.read_text().splitlines()
    info=next((l[25:].strip() for l in lines if l.startswith('REMARK   2 RESOLUTION.')),'')
    print(p,info,flush=True)
if __name__=='__main__':
    with concurrent.futures.ThreadPoolExecutor(5) as pool:
        for fut in concurrent.futures.as_completed([pool.submit(fetch,p) for p in codes]):
            if fut.exception():print(fut.exception())
