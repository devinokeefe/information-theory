"""Regenerate the four vector illustrations with reportlab, Python 3.

The compiled figures are included. Only text and elementary drawing primitives
are used. No external graphics are referenced.
"""
import math
from pathlib import Path
from reportlab.pdfgen import canvas
from reportlab.lib import colors
from reportlab.pdfbase import pdfmetrics

ROOT = Path(__file__).resolve().parent
for short, core in (("Roman", "Helvetica"), ("Bold", "Helvetica-Bold"),
                    ("Math", "Times-Italic")):
    src = pdfmetrics.getFont(core)
    pdfmetrics.registerFont(pdfmetrics.Font(short, src.face.name, src.encoding.name))

ink = colors.HexColor("#172F45")
grey = colors.HexColor("#495C70")
line = colors.HexColor("#AEBBCA")
faint = colors.HexColor("#F3F6F9")
accent = colors.HexColor("#0E6562")
second = colors.HexColor("#E5F3EF")
paper = colors.white


def start(title, name, x, y):
    global c
    c = canvas.Canvas(str(ROOT / (name+".pdf")), pagesize=(x,y), invariant=True)
    c.setTitle(title)
    c.setAuthor("")


def label(x, y, text, font="Roman", size=11, col=ink, align="left"):
    c.setFont(font, size)
    c.setFillColor(col)
    fn = {"center":c.drawCentredString,"left":c.drawString,"right":c.drawRightString}[align]
    fn(x,y,text)


def rule(x,y,xx,yy,col=line,thick=0.6):
    c.setStrokeColor(col)
    c.setLineWidth(thick)
    c.line(x,y,xx,yy)



def curve(func, left, right, lo, hi, xmax, color, width=1.7, dash=False):
    if dash:
        c.setDash(3,2)
    c.setLineWidth(width)
    c.setStrokeColor(color)
    p=c.beginPath()
    for j in range(601):
        v=j/600
        x = left+(right-left)*v
        y = lo + (hi-lo)*func(v)/xmax
        if j:
            p.lineTo(x,y)
        else:
            p.moveTo(x,y)
    c.drawPath(p,fill=0,stroke=1)
    c.setDash()


def plot(title, foot, xmax, tick, off=0):
    left, right, lo, hi = off+34,off+200,26,109
    label(left,122,title,"Bold",11)
    label((left+right)/2,1,foot,"Roman",10,grey,"center")
    for j in range(5):
        u=j/4
        px=left+u*(right-left)
        rule(px,lo-2,px,lo,col=grey)
        label(px,lo-12,["0","0.25","0.5","0.75","1"][j],
              size=9,col=grey,align="center")
    for j in range(int(xmax/tick+0.001)+1):
        y=lo+(hi-lo)*j*tick/xmax
        rule(left,y,right,y,col=faint,thick=1.1)
        label(left-6,y-3,("%0.3f" if tick<.01 else "%0.2f")%(j*tick)
              if j else "0",size=9,col=grey,align="right")
    rule(left,lo,left,hi,col=grey)
    rule(left,lo,right,lo,col=grey)
    return left,right,lo,hi,xmax


def binary(z):
    return -z*math.log2(z) if z else 0


def w(r):
    if r<1e-7:
        return 0
    def h(x):
        return (x*x/2*math.log(x)-x*x/4) if x else 0
    return (h(1+r)-h(1-r))/(2*r*math.log(2))


def d(r):
    return 1-binary((1+r)/2)-binary((1-r)/2)


def diff(r):
    return w(r)-(1-1/(2*math.log(2)))*d(r)


start("The two moment comparisons","polarization",424,136)
rule(214,8,214,129,line,0.5)
l=plot("Entropy gap  (bits)","Bloch radius",0.024,.006)
curve(diff,*l,accent)
curve(lambda r:(1/3-w(1))/(2*math.log(2))*r**2*(1-r**2),*l,grey,1.4,True)
l2=plot("Radial moment gap","Normalized squared correlation",.3,.1,219)
curve(lambda q:q*(1-q),*l2,accent)
curve(lambda q:.6*q*(1-q),*l2,grey,1.4,True)
for l in [l,l2]:
    c.setFillColor(accent)
    for x in l[:2]:
        c.circle(x,l[2],2.4,fill=1,stroke=0)
c.save()
print("Max left gap",max(map(diff,[j/10000 for j in range(10001)])))


def node(x,y,fill=paper,stroke=ink,r=5):
    c.setFillColor(fill)
    c.setStrokeColor(stroke)
    c.setLineWidth(.95)
    c.circle(x,y,r,fill=1,stroke=1)


def slot(x,y,choice):
    c.setFillColor(faint)
    c.setStrokeColor(line)
    c.setLineWidth(.6)
    c.roundRect(x-25,y-11,50,22,6,fill=1,stroke=1)
    for k,u in enumerate((x-12,x+12)):
        if k==choice:
            node(u,y,accent,accent,5.5)
        else:
            node(u,y,paper,grey,5.5)


start("The grouping constraint for matched logical qubits","groups",424,151)
rule(214,13,214,143,line,.5)
for left, title, mode in [(0,"One physical slot",0),(218,"Two physical slots",1)]:
    label(left+105,137,title,"Bold",11.5,ink,"center")
    ax,ay = left+105,109
    px,py = left+105,47
    b1,b2= ((px-12,px+12) if not mode else (px-33,px+33))
    c.setStrokeColor(accent if mode==0 else ink)
    c.setLineWidth(1.15)
    for x,b in [(ax-12,b1),(ax+12,b2)]:
        c.bezier(x,ay-11,x,ay-28,b,py+28,b,py+11)
    slot(ax,ay,None)
    label(left+70,ay-3,"Logical",size=10,col=grey,align="right")
    if not mode:
        slot(px,py,0)
        label(left+70,py-3,"Physical",size=10,col=grey,align="right")
        label(left+105,17,"Either choice retains a mate.","Bold",10.5,accent,"center")
        label(left+105,4,"Probability of missing both is zero.","Roman",9.8,grey,"center")
    else:
        slot(px-45,py,0)
        slot(px+45,py,1)
        label(left+105,17,"The outer choices miss both mates.","Bold",10.5,ink,"center")
        label(left+105,4,"This happens with probability 1/4.","Roman",9.8,grey,"center")
    label(left+105,75,"Bell links","Roman",9,grey,"center") if mode else None
c.save()


start("One sign pattern and four ways it meets a clique","balanced",424,145)
label(5,128,"Clique", "Bold",11)
label(144,128,"Central letters","Bold",11,ink,"center")
label(251,128,"Private letters","Bold",11,ink,"center")
label(307,128,"Rows of the output","Bold",11)
rule(3,121,421,121,ink,0.8)
for n,(left,letters,patterns,note) in enumerate([
        ("Target", ("u","v","0","1"),(0,1,None,None),"0 and 1"),
        ("Shares u", ("u","w","0","1"),(0,None,0,None),"0 only"),
        ("Shares v", ("v","w","0","1"),(1,None,0,None),"1 and 0"),
        ("Disjoint", ("w","z","0","1"),(None,None,0,0),"0 only")]):
    y=106-26*n
    if n in (0,2):
        c.setFillColor(faint)
        c.rect(3,y-13,418,26,stroke=0,fill=1)
    label(5,y-3.5,left,"Roman",10.5,ink)
    for j,(x,state,letter) in enumerate(zip([122,166,229,273],patterns,letters)):
        fill=paper if state is None else accent if state==0 else ink
        node(x,y,fill,line if state is None else fill,8.6)
        label(x,y-3.2,letter,"Math" if j<2 else "Bold",10.5,
              grey if state is None else paper,"center")
    label(309,y-3.5,note,"Roman",10.5,ink)
rule(3,15,421,15,line,.6)
for x,j,col in [(9,"Weight 1/2 in row 0",accent),(168,"Weight 1/2 in row 1",ink),(325,"Weight 0",paper)]:
    node(x,6,col,line if col==paper else col,4.2)
    label(x+10,3,j,"Roman",9.5,grey)
c.save()


start("A common prefix in the three key experiments","prefix",424,151)
label(3,137,"One random order", "Bold",11)
label(408,137,"Earlier sites supply L","Bold",11,accent,"right")
record=[("O",1),("P",1),("P",0),("O",1),("O",1),("i",2),("P",1),("O",1),("P",0),("O",1)]
x0=27
for j,(t,r) in enumerate(record):
    x=x0+j*41
    if j<9:
        rule(x+10,113,x+31,113,line,.9)
    if r==2:
        node(x,113,ink,ink,10)
        label(x,109,"i","Math",12,paper,"center")
    elif r==0:
        node(x,113,paper,line,10)
        label(x,109.5,"P","Bold",10,grey,"center")
        rule(x-8,105,x+8,121,grey,1)
    else:
        isearly=j<5
        node(x,113,second if isearly else faint,accent if isearly else line,10)
        label(x,109.5,t,"Bold",10,accent if isearly else grey,"center")
for j,(t,r) in enumerate(record[:5]):
    if r:
        label(x0+j*41,91,"Q" if t=="O" else "JQ","Bold",9,accent,"center")
rule(14,86,203,86,accent,.8)
rule(14,86,14,91,accent,.8)
rule(203,86,203,91,accent,.8)
rule(232,101,232,77,ink,1)
rule(71,77,352,77,ink,.8)
for j,(name,t1,t2) in enumerate([
        ("Ordinary","Computational key","Q to Eve"),
        ("Probe","Controlled Pauli on J","JQ to Eve"),
        ("Paid","Controlled flip on Q","Q to Bob")]):
    x=[71,212,352][j]
    rule(x,77,x,68,ink,.8)
    c.setFillColor(second if j==1 else faint)
    c.roundRect(x-65,18,130,50,4,fill=1,stroke=0)
    label(x,54,name,"Bold",10.5,accent if j==1 else ink,"center")
    label(x,40,t1,"Roman",9.4,grey,"center")
    label(x,27,t2,"Roman",9.4,grey,"center")
label(212,3,"Each comparison keeps the same earlier systems and the records of the other uses.",
      "Roman",9.6,grey,"center")
c.save()
