"""Build the editable report from fixed analysis tables."""
from docx import Document
from docx.shared import Inches,Pt,RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH as Align
from docx.enum.table import WD_TABLE_ALIGNMENT,WD_CELL_VERTICAL_ALIGNMENT as VA
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.opc.constants import RELATIONSHIP_TYPE as RT
from pathlib import Path
import csv,sys,re,math,json
BYLINE='Yernur Kenzhegazin and Alan Berdigaliyev'
PROGRAM='M2-GENIOMHE-AI'
COURSE='Structural Bioinformatics and RNA world'
D=Document();s=D.sections[0];s.page_width=Inches(8.5);s.page_height=Inches(11)
s.left_margin=s.right_margin=Inches(1);s.top_margin=Inches(.92);s.bottom_margin=Inches(.88)
s.header_distance=Inches(.46);s.footer_distance=Inches(.43)
font='Times New Roman';black='000000'
def style(r,sz=12,c=black,bold=False,it=False):
 r.font.name=font;r.font.size=Pt(sz);r.font.color.rgb=RGBColor.from_string(c);r.bold=bold;r.italic=it
 return r
for sty,sz in [('Normal',11.5),('Heading 1',15),('Heading 2',13),('Title',18),('Caption',10.5)]:
 x=D.styles[sty];x.font.name=font;x.font.size=Pt(sz);x.font.color.rgb=RGBColor.from_string(black);x.font.italic=False
 x.paragraph_format.line_spacing=1.09;x.paragraph_format.space_before=Pt(0 if sty in ['Normal','Title'] else 6);x.paragraph_format.space_after=Pt(6)
 for z in x.element.xpath('.//w:pBdr'):z.getparent().remove(z)
 for rf in x.element.xpath('.//w:rFonts'):
  for a in list(rf.attrib):
   if 'theme' in a.lower(): del rf.attrib[a]
def el(tag,**kwargs):
 n=OxmlElement('w:'+tag)
 for k,v in kwargs.items():n.set(qn('w:'+k),str(v))
 return n
def runs(p,t,sz=12,c=black):
 for j,part in enumerate(t.split('**')):
  if part:style(p.add_run(part),sz,c,j%2==1)
 return p
def para(t,sz=11.5,sp=6,lh=1.115,c=black):
 p=runs(D.add_paragraph(),t,sz,c);p.paragraph_format.space_after=Pt(sp);p.paragraph_format.line_spacing=lh;return p
def h(t,level=1,new=False):
 p=D.add_paragraph(style='Heading '+str(level));style(p.add_run(t),15 if level==1 else 12.5,black,True)
 pf=p.paragraph_format;pf.keep_with_next=True;pf.page_break_before=new;pf.space_before=Pt(0 if new else 6);pf.space_after=Pt(6 if level==1 else 4)
 return p
def cap(t):
 p=para(t,10.5,8,1.06,black);p.paragraph_format.keep_together=True;return p
def fig(name,caption,width=6.45):
 p=D.add_paragraph();p.alignment=Align.CENTER;p.paragraph_format.keep_with_next=True;p.paragraph_format.space_after=Pt(4)
 im=p.add_run().add_picture('figures/'+name+'.png',width=Inches(width))
 im._inline.docPr.set('descr',caption.replace('**',''))
 cap(caption)
def table(headers,rows,widths,sz=10.4,textcols=(0,)):
 t=D.add_table(rows=0,cols=len(widths));t.alignment=WD_TABLE_ALIGNMENT.CENTER;t.autofit=False
 for col,w in zip(t.columns,widths):col.width=Inches(w)
 mar=el('tblCellMar')
 for k,n in [('top',47),('bottom',47),('left',67),('right',67)]:mar.append(el(k,w=n,type='dxa'))
 t._tbl.tblPr.append(mar)
 for i,rec in enumerate([headers]+list(rows)):
  row=t.add_row();pr=row._tr.get_or_add_trPr();pr.append(el('cantSplit'))
  if i==0:pr.append(el('tblHeader'))
  for j,(cell,txt,w) in enumerate(zip(row.cells,rec,widths)):
   cell.width=Inches(w);cell.vertical_alignment=VA.CENTER
   p=cell.paragraphs[0];p.paragraph_format.space_before=Pt(0);p.paragraph_format.space_after=Pt(0);p.paragraph_format.line_spacing=1.01
   p.alignment=Align.LEFT if j in textcols else Align.RIGHT
   style(p.add_run(str(txt)),sz,black,i==0)
   cell._tc.get_or_add_tcPr().append(el('shd',fill='DEDEDE' if i==0 else ('F2F2F2' if i%2==0 else 'FFFFFF')))
 return t
def link(p,t,url,sz=10.5):
 a=el('hyperlink');a.set(qn('r:id'),p.part.relate_to(url,RT.HYPERLINK,is_external=True));r=el('r');pr=el('rPr')
 pr.append(el('rFonts',ascii=font,hAnsi=font));pr.append(el('color',val=black));pr.append(el('sz',val=int(sz*2)));r.append(pr);tx=el('t');tx.text=t;r.append(tx);a.append(r);p._p.append(a)
def tab(n):
 with open('results/tables/'+n+'.csv') as f:return list(csv.DictReader(f))
def ref(k,t,doi):
 p=para('',10.5,3.8,1.02);p.paragraph_format.left_indent=Inches(.27);p.paragraph_format.first_line_indent=Inches(-.27)
 p.paragraph_format.tab_stops.add_tab_stop(Inches(.27));p.paragraph_format.keep_together=True
 style(p.add_run(str(k)+'.\t'+t+' '),10.5);link(p,doi,'https://doi.org/'+doi)

def setup(title):
 ft=s.footer.paragraphs[0]
 ft.style='Normal'
 ft.alignment=Align.RIGHT
 field=el('fldSimple',instr='PAGE')
 field.append(style(ft.add_run('1'),9,black)._r)
 ft._p.append(field)
 D.core_properties.author=BYLINE;D.core_properties.last_modified_by=''
 D.core_properties.title=title
 D.core_properties.subject='Paired RNA refinement, structure validation and sequence-only prediction'
 p=D.add_paragraph(style='Title');p.paragraph_format.space_after=Pt(11);p.paragraph_format.line_spacing=1.02
 style(p.add_run(title),20,black,True)
 p=para(BYLINE,12.5,2,1.05)
 p.paragraph_format.keep_with_next=True
 p=para(f'{PROGRAM}, {COURSE}',11,8,1.05)
 p.paragraph_format.keep_with_next=True
def data(name):
 with open('results/'+name+'.csv') as f:return list(csv.DictReader(f))
def select(g,**kw):return [r for r in g if all(r[k]==str(v) for k,v in kw.items())]
def one(g,**kw):
 rows=select(g,**kw)
 assert len(rows)==1,(len(rows),kw)
 return rows[0]
def f(v,n=2):
 if v in ('',None,'nan'):return '—'
 return f'{float(v):.{n}f}'.replace('-','−')
def fmt(v,n=3):
 if v in ('',None,'nan'):return '—'
 return f'{float(v):+.{n}f}'.replace('-','−')
def rng(a,b,n=1,m=1):return f(float(a)*m,n)+'–'+f(float(b)*m,n)
def tcap(text):
 p=cap(text);p.paragraph_format.keep_with_next=True;p.paragraph_format.space_before=Pt(5);p.paragraph_format.space_after=Pt(5)
def note(text):
 p=para(text,10,7,1.045,black);p.paragraph_format.space_before=Pt(5)
def save(file):
 Path('article').mkdir(exist_ok=True)
 D.save('article/'+file+'.docx')
def chart(name,caption,width=6.45):fig('Study5_'+name,caption,width)
def page(text):return h(text,1,True)
ch=data('review5/challenge_measures')
policy=data('policy5/paper_table')
def get(n):return data('review5/'+n)
def stat(p,k):
 return one(ch,protocol=p,measure=k,predictor='all')
def act(k,p='qrnas',g='archived'):return one(policy,scope=k,protocol=p,predictor=g)
methods=[('qrnas','Fast QRNAS'),('qrnas_std','Standard QRNAS'),('openmm','Vacuum'),('obc2','OBC2')]
pred=[('full','Boltz-2'),('portable','Chai-1')]
sums=get('cohorts');by=get('by_target');tests=get('primary_tests');pcontrols=get('precision')
def co(k,g,p='qrnas'):return one(sums,cohort=k,group=g,protocol=p)
def target(c,g,p='qrnas'):return one(by,code=c,group=g,protocol=p)
