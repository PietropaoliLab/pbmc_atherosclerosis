# Toglie dai file Excel i collegamenti a disegni che openxlsx dichiara ma non scrive. I fogli non cambiano
import zipfile,re,hashlib,os
import sys
for f in sys.argv[1:]:
    z=zipfile.ZipFile(f); names=set(z.namelist()); t=f+".tmp"
    print(f,hashlib.sha256(open(f,'rb').read()).hexdigest()[:12])
    with zipfile.ZipFile(t,"w",zipfile.ZIP_DEFLATED) as o:
        for i in z.infolist():
            b=z.read(i.filename)
            if i.filename.startswith("xl/worksheets/_rels/"):
                s=b.decode(); s=re.sub(r'<Relationship [^>]*Target="\.\./(drawings/[^"]+)"[^>]*/>',lambda m: m.group(0) if "xl/"+m.group(1) in names else "",s); b=s.encode()
            if i.filename=="[Content_Types].xml":
                s=b.decode(); s=re.sub(r'<Override PartName="/([^"]+)"[^>]*/>',lambda m: m.group(0) if m.group(1) in names else (print(" tolto",m.group(1)) or ""),s); b=s.encode()
            o.writestr(i.filename,b)
    a,b=zipfile.ZipFile(f),zipfile.ZipFile(t); assert all(a.read(n)==b.read(n) for n in names if "sheet" in n and "_rels" not in n and not n.startswith("[")); os.replace(t,f)
