import sys; sys.argv=[sys.argv[0]]
exec(open("merger_marks.py").read().split("for path in sys.argv")[0])
for R in (400,200):
    R_EX=R
    for n,p in (("s96","out_s96/s96.h5"),("s96_fourth","../final_fourth/send3/out_s96_fourth/s96_fourth.h5")):
        print(R,n,[tuple(round(float(x),4) for x in measure(p,e)) for e in (2600,2700,2800)])
