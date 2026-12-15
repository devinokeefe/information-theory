"""Regenerate the two vector illustrations with reportlab, Python 3.

The compiled figures are included. Only text and elementary drawing primitives
are used. No external graphics are referenced.
"""
import math
from pathlib import Path
from reportlab.pdfgen import canvas
from reportlab.lib import colors

ROOT = Path(__file__).resolve().parent
FONTS = {"Roman": "Helvetica", "Bold": "Helvetica-Bold", "Math": "Times-Italic"}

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
    c.setFont(FONTS[font], size)
    c.setFillColor(col)
    fn = {"center":c.drawCentredString,"left":c.drawString,"right":c.drawRightString}[align]
    fn(x,y,text)


def rule(x,y,xx,yy,col=line,thick=0.6):
    c.setStrokeColor(col)
    c.setLineWidth(thick)
    c.line(x,y,xx,yy)


def box(x,y,s,flag=False):
    c.setStrokeColor(accent if flag else line)
    c.setFillColor(accent if flag else faint)
    c.setLineWidth(0.7)
    c.roundRect(x-11,y-10,22,20,2,stroke=1,fill=1)
    label(x, y-3.5, s, "Math", 13, paper if flag else ink, "center")


start("An eight-slot example of the subword identity","subwords",422,120)
before, after = "abcdefgh", "bghacefd"
picked="beg"
pos=lambda j:51+27*j
label(51,107,"Bit positions in one block","Bold",11,grey)
label(300,107,"Selected subwords","Bold",11,grey)
rule(9,101,412,101)
for j,s in enumerate(picked):
    x,y=pos(before.index(s)),pos(after.index(s))
    c.setLineWidth(1.25)
    c.setStrokeColor(accent)
    c.bezier(x,70,x,54,y,52,y,33)
    c.setFillColor(accent)
    path=c.beginPath()
    path.moveTo(y-3,38)
    path.lineTo(y+3,38)
    path.lineTo(y,32)
    path.close()
    c.drawPath(path,fill=1,stroke=0)
for row, name, y in ((before,"V",80),(after,"U",22)):
    label(21,y-4,name,"Math",13,ink,"center")
    for j,s in enumerate(row):
        box(pos(j),y,s,s in picked)
    label(271,y-4,name,"Math",13,ink)
    label(279,y-7,"C" if name=="V" else "Z","Math",9,ink)
    for j,s in enumerate([s for s in row if s in picked]):
        box(308+27*j,y,s,True)
rule(255,5,255,98)
label(335,48,"Same bits, different order","Roman",10,accent,"center")
c.save()

start("Boundary in translated rate coordinates","arc",420,174)
X=lambda p:42+818*(p-.62)
Y=lambda y:24+133*(y-.2)/.8
h=lambda p:-p*math.log2(p)-(1-p)*math.log2(1-p)
for value in (.4,.6,.8,1):
    rule(42,Y(value),X(.99),Y(value),col=faint,thick=1.1)
    label(32,Y(value)-3,f"{value:.1f}",size=10,col=grey,align="right")
for value in (.65,.70,.75,.80,.85,.90,.95):
    rule(X(value),Y(.2),X(value),Y(.2)-3,col=grey)
    label(X(value),Y(.2)-14,f"{value:.2f}",size=9.5,col=grey,align="center")
rule(42,Y(.2),X(.99),Y(.2),grey,.7)
rule(42,Y(.2),42,Y(1),grey,.7)
label(42,161,"Second rate above B","Bold",10)
label(353,21,"First-rate","Bold",10)
label(353,10,"offset p","Bold",10)
a,b=2/3,16/17
for p,left,right in [(a,.627,.783),(b,.873,.971)]:
    slope=math.log2((1-p)/p)
    c.setDash(3,2)
    rule(X(left),Y(h(p)+slope*(left-p)),X(right),Y(h(p)+slope*(right-p)),grey,.9)
    c.setDash()
path=c.beginPath()
for i in range(201):
    p=a+(b-a)*i/200
    if i==0:path.moveTo(X(p),Y(h(p)))
    else:path.lineTo(X(p),Y(h(p)))
c.setStrokeColor(accent)
c.setLineWidth(2.6)
c.drawPath(path,stroke=1,fill=0)
for p in (a,b):
    c.setFillColor(accent)
    c.circle(X(p),Y(h(p)),3.1,fill=1,stroke=0)
label(87,121,"p = 2/3","Math",11,accent)
label(262,32,"p = 16/17","Math",11,accent,"right")
rule(267,35,X(b)-5,Y(h(b))-1,accent,.6)
label(166,145,"Slope  −1","Roman",10,grey)
rule(177,140,151,131,grey,.5)
label(327,101,"Slope  −4","Roman",10,grey)
rule(320,104,250,91,grey,.5)
label(145,69,"h(p)","Math",13,accent)
rule(166,74,214,95,accent,.6)
c.save()
