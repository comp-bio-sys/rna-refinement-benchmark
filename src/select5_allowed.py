"""Conservative manual whitelist based only on title, source organism and citation metadata."""
from select5_fetch import D,M,R,read,save,fetch,json,Path
GROUPS={
'Synthetic SAMURI model':'9FN2 9FN3',
'Salivarius-1 motif':'9G4Q',
'Xanthine-II switch':'9IWF 9IWG',
'Xanthine-I switch':'8Q6N',
'Human TYK2 quadruplex':'8Q4O',
'Poly(UG) quadruplex':'8TNS',
'Mango fluorescent aptamer':'8U5J 8U5K 8U5P 8U5R 8U5T 8U5Z 8VXZ',
'MALAT1 mascRNA':'8V1H 8K0Y 8K30 8K2Z 8V1I',
'NEAT1 menRNA':'8VT5 8K1E',
'Class V GTP aptamer':'9HRF 9HRD 9HRG',
'Synthetic dG-III switch':'9LKU 9LKV 9LKW 9UW0',
'Synthetic xanthine aptamer':'9M6C 9M6D 9M6E 9M69 9M6A 9M6B',
'Clivia fluorescent aptamer':'8HZE 8HZF 8HZJ 8HZM 8HZK 8HZL',
'Dopamine DGR aptamer':'12CI 12CJ',
'YjdF switch':'9EBP 9EBV',
'Class I preQ1 switch':'8YAM 8YAN',
}
MOTIF={code:fam for fam,ids in GROUPS.items() for code in ids.split()}
def location(c):
 p=Path('data/expansion/depositions')/(c+'.cif.gz')
 return p if p.exists() else D/'depositions'/(c+'.cif.gz')
if __name__=='__main__':
 (D/'depositions').mkdir(exist_ok=True,parents=True)
 ids={x['identifier'] for x in json.loads((M/'rcsb.json').read_text())['result_set']}
 assert set(MOTIF)<=ids
 for c in sorted(MOTIF):
  x=location(c)
  if not x.exists():fetch('https://files.rcsb.org/download/'+x.name,x)
  print(c,x.stat().st_size,flush=True)
