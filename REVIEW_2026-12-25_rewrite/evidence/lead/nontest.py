import re
PAT=re.compile(r'\n[ \t]*#\[cfg\((?:all\()?test[^\]]*\]\s*\n(?:[ \t]*#\[[^\]]*\]\s*\n)*[ \t]*(?:pub(?:\([a-z]+\))? )?(?:mod \w+|fn \w+[^{;]*|impl[^{;]*) \{')
def strip(s):
    """Blank out #[cfg(test)] modules, functions and impls (by brace matching, strings and comments respected); keeps line numbers."""
    out=s; pos=0
    while True:
        m=PAT.search(out,pos)
        if not m: return out
        i=m.end(); d=1; n=len(out)
        while i<n and d:
            c=out[i]
            if c=='/' and out[i:i+2]=='//':
                i=out.find('\n',i); i=n if i<0 else i; continue
            if c=='/' and out[i:i+2]=='/*':
                i=out.find('*/',i)+2; continue
            if c=='r' and re.match(r'r#*"',out[i:i+4]) and not (out[i-1].isalnum() or out[i-1]=='_'):
                h=re.match(r'r(#*)"',out[i:]).group(1); j=out.find('"'+h,i+2+len(h)); i=j+1+len(h); continue
            if c=='"':
                i+=1
                while out[i]!='"': i+=2 if out[i]=='\\' else 1
                i+=1; continue
            if c=="'":
                mm=re.match(r"'(\\.[^']*|[^\\'])'",out[i:i+12])
                if mm: i+=mm.end(); continue
            if c=='{': d+=1
            if c=='}': d-=1
            i+=1
        seg=out[m.start()+1:i]
        out=out[:m.start()+1]+re.sub(r'[^\n]','',seg)+out[i:]
        pos=m.start()+1
