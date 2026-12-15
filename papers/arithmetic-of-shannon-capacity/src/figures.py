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
    c = canvas.Canvas(str(ROOT / (name + ".pdf")), pagesize=(x, y), invariant=True)
    c.setTitle(title)
    c.setAuthor("")


def label(x, y, text, font="Roman", size=11, col=ink, align="left"):
    c.setFont(FONTS[font], size)
    c.setFillColor(col)
    fn = {"center": c.drawCentredString, "left": c.drawString, "right": c.drawRightString}[
        align
    ]
    fn(x, y, text)


def rule(x, y, xx, yy, col=line, thick=0.6):
    c.setStrokeColor(col)
    c.setLineWidth(thick)
    c.line(x, y, xx, yy)


def points(a, b, r, n):
    return [
        (a + r * math.sin(2 * math.pi * k / n), b + r * math.cos(2 * math.pi * k / n))
        for k in range(n)
    ]


def pet():
    from itertools import combinations

    start("A ten-letter pair", "petersen", 472, 207)
    left = ["12", "34", "15", "23", "45", "35", "25", "24", "14", "13"]
    right = ["12", "13", "24", "35", "14", "15", "23", "45", "25", "34"]
    assert set(left) == set(right) == {a + b for a, b in combinations("12345", 2)}
    for center, title, labels, xy, comp in [
        (115, "Petersen graph", left, points(115, 92, 78, 5) + points(115, 92, 39, 5), False),
        (357, "Complement", right, points(357, 92, 78, 10), True),
    ]:
        label(center, 195, title, "Bold", 12, ink, "center")
        e = 0
        for highlight in (False, True):
            for u, v in combinations(range(10), 2):
                t = set(labels[u]) & set(labels[v])
                if bool(t) == comp and ("1" in t) == highlight:
                    rule(
                        *xy[u],
                        *xy[v],
                        accent if highlight else grey if not comp else line,
                        1.6 if highlight else 1.1 if not comp else 0.85,
                    )
                    e += 1
        assert e == (30 if comp else 15)
        for word, (x, y) in zip(labels, xy):
            c.setStrokeColor(accent if "1" in word else ink)
            c.setFillColor(accent if "1" in word else paper)
            c.setLineWidth(0.9)
            c.circle(x, y, 10, stroke=1, fill=1)
            label(x, y - 3.2, word, "Bold", 10, paper if "1" in word else ink, "center")
    c.showPage()
    c.save()


def envelope():
    start("One common minimizer, two behaviors", "envelopes", 472, 159)
    z = 320 ** (1 / 3)
    for j, (title, low, high, yticks) in enumerate(
        [("Join", 34, 66, [36, 44, 52, 60]), ("Disjoint union", 139, 145, [140, 142, 144])]
    ):
        a, b = 30 + 242 * j, 214 + 242 * j
        X = lambda x: a + (b - a) * (x - 6) / 2
        Y = lambda y: 26 + 105 * (y - low) / (high - low)
        label(a, 147, title, "Bold", 12, ink)
        for y in yticks:
            rule(a, Y(y), b, Y(y), line, 0.45)
            label(a - 6, Y(y) - 3, str(y), "Roman", 9, grey, "right")
        rule(a, 26, b, 26, grey, 0.7)
        rule(a, 26, a, 131, grey, 0.7)
        for x in [6, 7.5, 8]:
            rule(X(x), 26, X(x), 23, grey)
            label(X(x), 11, str(x), "Roman", 9, grey, "center")
        label(b + 8, 23, "x", "Math", 11, ink)
        c.setDash(2, 2)
        y0 = (3 if j else 1) * z * z
        rule(X(z), 26, X(z), Y(y0), accent, 0.85)
        c.setDash()
        label(X(z), 11, "6.840", "Bold", 9, accent, "center")

        def series(f, lo, hi, col, sw):
            c.setLineWidth(sw)
            c.setStrokeColor(col)
            p = c.beginPath()
            for k in range(201):
                x = lo + (hi - lo) * k / 200
                if k:
                    p.lineTo(X(x), Y(f(x)))
                else:
                    p.moveTo(X(x), Y(f(x)))
            c.drawPath(p)

        if j == 0:
            for f in [lambda x: x * x, lambda x: 320 / x]:
                series(f, 6, 8, line, 0.95)
            series(lambda x: 320 / x, 6, z, accent, 1.95)
            series(lambda x: x * x, z, 8, accent, 1.95)
            label(X(6.06), Y(55), "320 / x", "Math", 10, ink)
            label(X(7.68), Y(60), "x²", "Math", 11, ink, "right")
        else:
            series(lambda x: x * x + 640 / x, 6, 8, accent, 1.95)
            label(X(6.83), Y(142.55), "x² + 640 / x", "Math", 11, ink, "center")
        c.setFillColor(ink)
        c.circle(X(z), Y(y0), 2.85, fill=1, stroke=0)
    c.showPage()
    c.save()


if __name__ == "__main__":
    pet()
    envelope()
