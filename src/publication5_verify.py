"""Check the regenerated editable reports against the underlying analysis."""
from study5 import ROOT,read,sha
from xml.etree import ElementTree as ET
import zipfile,re,sys
A=ROOT/'article';O=ROOT/'results/review5'
def document(name,nt,nf):
    with zipfile.ZipFile(A/(name+'.docx')) as z:
        assert not z.testzip()
        root=ET.fromstring(z.read('word/document.xml'))
        t=lambda x:''.join(n.text or '' for n in x.iter() if n.tag.endswith('}t'))
        paragraphs=[t(x) for x in root.iter() if x.tag.endswith('}p')]
        text='\n'.join(paragraphs)
        assert paragraphs[1:3]==["Yernur Kenzhegazin and Alan Berdigaliyev", "M2-GENIOMHE-AI, Structural Bioinformatics and RNA world"]
        assert not re.search(r'(?i)student[ _-]*(number|id)\b',text)
        assert not re.search(r'(?i)PLACEHOLDER|\bTODO\b|XXX|\bNaN\b|#REF!|undefined|TBD|preview only',text)
        ns='{http://schemas.openxmlformats.org/wordprocessingml/2006/main}'
        for part in z.namelist():
            if re.fullmatch(r'word/header[0-9]+\.xml',part):
                assert not t(ET.fromstring(z.read(part))).strip()
        footer = ET.fromstring(z.read('word/footer1.xml'))
        fields = list(footer.iter(ns+'fldSimple'))
        assert len(fields)==1 and fields[0].get(ns+'instr').strip()=='PAGE'
        assert t(footer)==t(fields[0]) and t(footer).isdigit()
        for part in ('word/document.xml','word/footer1.xml'):
            colors={node.get(ns+'val') for node in ET.fromstring(z.read(part)).iter(ns+'color')}
            assert colors=={'000000'},(part,colors)
        assert len([n for n in root.iter() if n.tag.endswith('}tbl')])==nt
        assert len([n for n in root.iter() if n.tag.endswith('}drawing')])==nf
        assert all(c in text for c in ('8HZE','9M6B','9HRF','9EBV','12CI','R1271','R1293','RNAQUA','Boltz-2','Chai-1','OpenMM'))
        assert not any(n.tag.endswith('}ins') or n.tag.endswith('}del') for n in root.iter())
        if nf:
            assert re.findall('^Figure ([0-9]+)\\.',text,re.M)==list(map(str,range(1,nf+1)))
            assert re.findall('^Table ([0-9]+)\\.',text,re.M)==list(map(str,range(1,nt+1)))
            abstract=paragraphs[paragraphs.index('Abstract')+1]
            assert 100<=len(abstract.split())<=200 and not re.search(r'https?://|\[\d',abstract)
            assert all(x in text for x in ('61','59','120','123','0.125','65/581','Acknowledgements','CASP, RNA-Puzzles and structural biology communities.'))
            s=read(O/'stereocheck_targets.csv')
            assert len(s)==30 and sum(int(r['reversal']) for r in s)==21
            assert '21 of 30' in abstract and '21/30' in text and 'Table S10' in text
            data=read(O/'cohorts.csv')
            for g in ('full','portable'):
                r,=[d for d in data if d['group']==g and d['protocol']=='qrnas' and d['cohort']=='new4']
                assert f"{r['clash_down']}/4 lower clashscores and {r['lddt_up']}/4 lDDT gains" in text
            docs={z.read(n) for n in z.namelist() if n.startswith('word/media/')}
            for title in ['challenge','decision','targets','precision']:
                assert (ROOT/'figures'/('Study5_'+title+'.png')).read_bytes() in docs
            links=ET.fromstring(z.read('word/_rels/document.xml.rels'))
            online={n.get('Target') for n in links if n.get('TargetMode')=='External'}
            assert len(online)>=35 and all(r.startswith('https://') for r in online)
            assert [int(i) for i in re.findall(r'(?m)^(\d+)\.',text.split('\nReferences\n',1)[1])]==list(range(1,36))
            print('Abstract words',len(abstract.split()),'external links',len(online))
        else:
            assert re.findall('^Table S([0-9]+)\\.',text,re.M)==list(map(str,range(1,nt+1)))
    print('Verified',name,nt,'tables and',nf,'figures')
if __name__=='__main__':
    document('Report',4,4)
    document('Supplement',10,0)
