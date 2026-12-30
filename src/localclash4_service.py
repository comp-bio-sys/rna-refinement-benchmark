"""Network-isolated RNAQUA client with a loopback-only, independently implemented CLASH service.
Run only through localclash4.py. This program never connects to the public provider.
"""
from pathlib import Path
import base64,hashlib,json,math,sys,threading,traceback,re
import socket
# The pinned slim client image omits http and socketserver. Only accept loopback
# HTTP/1.x from the isolated Java client. Close the connection after each response.
class HTTPServer:
    def __init__(self,address,handler):
        self.socket=socket.socket()
        self.socket.bind(address);self.socket.listen(3);self.socket.settimeout(.3)
        self.server_address=self.socket.getsockname()
        self.handler=handler;self.stop=False
    def serve_forever(self):
        while not self.stop:
            try:conn,peer=self.socket.accept()
            except socket.timeout:continue
            with conn:
                assert peer[0]=='127.0.0.1'
                conn.settimeout(45)
                try:self.handler(self,conn)
                except Exception:traceback.print_exc()
    def shutdown(self):self.stop=True
    def server_close(self):self.socket.close()
class BaseHTTPRequestHandler:
    def __init__(self,server,conn):
        self.server=server
        with conn.makefile('rb') as self.rfile,conn.makefile('wb') as self.wfile:
            req=self.rfile.readline(2048).decode('ascii').strip()
            if not req:return
            verb,self.path,version=req.split()
            assert version in ('HTTP/1.1','HTTP/1.0') and verb in ('GET','PUT','POST','DELETE')
            self.headers={}
            for _ in range(60):
                line=self.rfile.readline(4096)
                if line==b'\r\n':break
                key,value=line.decode('latin-1').split(':',1)
                self.headers[key.title()]=value.strip()
            else:raise ValueError('invalid headers')
            if self.headers.get('Expect','').lower()=='100-continue':
                self.wfile.write(b'HTTP/1.1 100 Continue\r\n\r\n');self.wfile.flush()
            if verb=='POST':
                assert int(self.headers.get('Content-Length',0))<1000000
                self.rfile.read(int(self.headers.get('Content-Length',0)))
            getattr(self,'do_'+verb)()
    def send_response(self,status):
        reason={200:'OK',201:'Created',204:'No Content'}[status]
        self.wfile.write(f'HTTP/1.1 {status} {reason}\r\nConnection: close\r\n'.encode('ascii'))
    def send_header(self,k,v):self.wfile.write(f'{k}: {v}\r\n'.encode('ascii'))
    def end_headers(self):self.wfile.write(b'\r\n')
import xml.etree.ElementTree as ET
sys.path.insert(0,'/host')
from rnadvisor.scoring_function.clash.clash_helper import ClashHelper
sha=lambda v:hashlib.sha256(v).hexdigest()
def emit(x):print(json.dumps(x,separators=(',',':'),allow_nan=False),flush=True)
def take():return json.loads(sys.stdin.readline())
class LocalService(BaseHTTPRequestHandler):
    def log_message(self,*a):pass
    def answer(self,status=200,body=b'',kind='text/plain',location=None):
        self.send_response(status)
        self.send_header('Content-Type',kind)
        self.send_header('Content-Length',str(len(body)))
        if location:self.send_header('Location',location)
        self.end_headers();self.wfile.write(body)
    def do_GET(self):
        assert self.path=='/PUTWSs/services/rnalyzer/templates',self.path
        # The single-file command transmits ATOM records without using a residue dictionary.
        # Independently check all retained records, including whitespace, before scoring.
        self.server.calls.append('templates')
        self.answer(body=b'# no residue aliases for unfiltered single-model analysis\n')
    def do_POST(self):
        assert self.path=='/PUTWSs/services/rnalyzer',self.path
        self.server.calls.append('create')
        self.answer(201,location=self.server.url+self.path+'/local')
    def do_PUT(self):
        assert self.path=='/PUTWSs/services/rnalyzer/local/clashscore',self.path
        self.server.calls.append('clashscore')
        n=int(self.headers.get('Content-Length',0))
        if n>0:
            assert n<4000000
            raw=self.rfile.read(n)
        else:
            assert self.headers.get('Transfer-Encoding')=='chunked'
            buf=bytearray()
            while True:
                k=int(self.rfile.readline().strip(),16)
                if not k:
                    self.rfile.readline();break
                assert len(buf)+k<4000000
                buf.extend(self.rfile.read(k));assert self.rfile.read(2)==b'\r\n'
            raw=bytes(buf)
        assert b'<!DOCTYPE' not in raw
        xml=ET.fromstring(raw)
        assert xml.tag=='structures' and xml.findtext('atomsFiltering')=='false'
        assert len(xml.findall('structure'))==1
        name=xml.findtext('structure/filename')
        assert name==self.server.filename,(name,self.server.filename)
        fragments='|'.join(f.findtext('residue').removesuffix('_ ')+','+f.findtext('distance') for f in xml.findall('structure/alignment/fragment')) or None
        assert fragments==self.server.fragments,(fragments,self.server.fragments)
        atoms=[x.text for x in xml.findall('structure/atoms/atom')]
        assert atoms and atoms==[l for l in Path('/inputs',name).read_text().splitlines() if l.startswith(('ATOM','HETATM'))]
        p=('\n'.join(atoms)+'\n').encode('ascii')
        emit(dict(event='score',name=name,fragments=fragments,xml_sha256=sha(raw),atoms_sha256=sha(p),natoms=len(atoms),payload=base64.b64encode(p).decode()))
        result=take()
        assert result['atoms_sha256']==sha(p) and math.isfinite(result['score'])
        root=ET.Element('measureScores')
        st=ET.SubElement(root,'structure')
        desc=ET.SubElement(st,'description')
        ET.SubElement(desc,'filename').text=name
        ET.SubElement(desc,'errors')
        ET.SubElement(st,'score').text=str(result['score'])
        body=ET.tostring(root,encoding='utf-8',xml_declaration=True)
        self.server.response_hash=sha(body)
        self.answer(200,body,'application/xml')
    def do_DELETE(self):
        assert self.path=='/PUTWSs/services/rnalyzer/local'
        self.server.calls.append('delete')
        self.answer(204)
def main():
    jar=Path('lib/rnaqua/rnaqua-binary/lib/rnaqua.jar')
    helper=Path('/host/rnadvisor/scoring_function/clash/clash_helper.py')
    srv=HTTPServer(('127.0.0.1',0),LocalService)
    srv.url='http://127.0.0.1:'+str(srv.server_address[1])
    cfg=Path('/tmp/cfg/edu/put/ma/app.properties')
    cfg.parent.mkdir(exist_ok=True,parents=True)
    cfg.write_text('artifactId=rnaqua\nservicesProvider='+srv.url+'\n')
    threading.Thread(target=srv.serve_forever,daemon=True).start()
    # Java's resource search reads the local service URI first. The pinned jar is read-only.
    command='java -XX:ActiveProcessorCount=1 -XX:TieredStopAtLevel=1 -Xmx220m -cp /tmp/cfg:'+str(jar)+' edu.put.ma.Assessment'
    emit(dict(event='ready',jar=sha(jar.read_bytes()),helper=sha(helper.read_bytes())))
    while True:
        task=take()
        if 'done' in task:break
        name=task['name'];assert re.fullmatch(r'[A-Za-z0-9._-]+\.pdb',name) and '..' not in name
        srv.calls=[];srv.filename=name;srv.response_hash=None
        target='/tmp/local.xml';assert not Path(target).exists()
        srv.fragments=task['fragments']
        assert srv.fragments in (None,'U_1,31|U_33,29')
        opt=" -a '"+name+":"+srv.fragments+"'" if srv.fragments else ''
        score=ClashHelper.compute_clash('/inputs/'+name,target,command+opt)
        assert srv.calls==['templates','create','clashscore','delete'],srv.calls
        assert srv.response_hash and math.isfinite(score)
        emit(dict(event='reported',calls=srv.calls,response_sha256=srv.response_hash,reported=score,name=name))
    srv.shutdown();srv.server_close()
if __name__=='__main__':main()
