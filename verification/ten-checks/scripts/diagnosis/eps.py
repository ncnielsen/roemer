import re,sys,json
D=__import__('os').environ['ROOT']+'/papers/src_1111.2177/figs/'
def curves(f):
    """gnuplot EPS: list of (linetype, points in EPS units), and text labels with position"""
    out=[];lab=[];cur=[];lt='?';x=y=0
    for line in open(D+f,errors='replace'):
        t=line.split()
        if not t: continue
        if re.match(r'^(1\.000 )?LT',line) or t[-1] in('LTb','LTa') or (t[-1].startswith('LT') and len(t)<=2):
            if len(cur)>1: out.append((lt,cur))
            cur=[]; lt=t[-1]
        m=re.search(r'\((.*)\) ([LRC])show',line)
        if m: lab.append((x,y,m.group(1))); 
        i=0
        nums=[]
        for w in t:
            try: nums.append(float(w)); continue
            except ValueError: pass
            if w=='M' and len(nums)>=2:
                if len(cur)>1: out.append((lt,cur))
                x,y=nums[-2:]; cur=[(x,y)]
            elif w=='L' and len(nums)>=2: x,y=nums[-2:]; cur.append((x,y))
            elif w=='V' and len(nums)>=2: x+=nums[-2]; y+=nums[-1]; cur.append((x,y))
            elif w=='R' and len(nums)>=2: x+=nums[-2]; y+=nums[-1]; 
            nums=[]
    if len(cur)>1: out.append((lt,cur))
    return out,lab
if __name__=='__main__':
    for f in sys.argv[1:]:
        o,l=curves(f); print(f)
        for lt,c in o:
            if len(c)>5: print(' ',lt,len(c),c[0],c[-1])
        print([q for q in l])
