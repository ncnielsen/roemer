import re,sys
def load(fn):
    s=open(fn).read(); out=[]
    s=re.sub(r'<defs>.*?</defs>','',s,flags=re.S)
    for m in re.finditer(r'<path ([^>]*)/>',s,flags=re.S):
        a=dict(re.findall(r'([\w-]+)="([^"]*)"',m.group(1)))
        if a.get('stroke','none')=='none': continue
        M=[1,0,0,1,0,0]
        t=re.search(r'matrix\(([^)]*)\)',a.get('transform',''))
        if t: M=[float(x) for x in re.split('[ ,]+',t.group(1).strip())]
        pts=[]
        for c,xs in re.findall(r'([MLC])([^MLCZ]*)',a['d']):
            v=[float(x) for x in xs.split()]
            x,y=v[-2:]; pts.append((M[0]*x+M[2]*y+M[4],M[1]*x+M[3]*y+M[5]))
        out.append((a.get('stroke'),a.get('stroke-width'),pts))
    return out
if __name__=='__main__':
    for i,(c,w,p) in enumerate(load(sys.argv[1])):
        xs=[q[0] for q in p]; ys=[q[1] for q in p]
        print(i,c,w,len(p),'x %.2f..%.2f y %.2f..%.2f'%(min(xs),max(xs),min(ys),max(ys)))
