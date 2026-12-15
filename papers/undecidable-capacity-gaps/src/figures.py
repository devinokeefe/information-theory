"""Rebuild list.pdf with Python 3 and the Vera fonts bundled with ReportLab."""
import math
from pathlib import Path

import reportlab
from reportlab.lib import colors
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas

INK = colors.HexColor("#172F45")
GREY = colors.HexColor("#40556C")
EDGE = colors.HexColor("#9CAEC1")
PALE = colors.HexColor("#F3F6F9")
TEAL = colors.HexColor("#0E6562")
WASH = colors.HexColor("#E5F3EF")


def draw():
    folder = Path(reportlab.__file__).resolve().parent / "fonts"
    for name, file in (("Regular", "Vera.ttf"), ("Bold", "VeraBd.ttf")):
        pdfmetrics.registerFont(TTFont(name, str(folder / file)))

    pdf = canvas.Canvas(str(Path(__file__).with_name("list.pdf")),
                        pagesize=(450, 123), invariant=True,
                        initialFontName="Regular", initialFontSize=10)
    pdf.setTitle("Concealing the selected index in a public list")
    pdf.setAuthor("")

    def text(x, y, value, bold=False, size=10, color=INK, room=450):
        font = "Bold" if bold else "Regular"
        width = pdfmetrics.stringWidth(value, font, size)
        if width > room or x - width / 2 < 0 or x + width / 2 > 450:
            raise ValueError("Label does not fit", value, width, room)
        pdf.setFillColor(color)
        pdf.setFont(font, size)
        pdf.drawCentredString(x, y, value)

    def line(x, y, xx, yy, color=GREY, thickness=1):
        pdf.setStrokeColor(color)
        pdf.setLineWidth(thickness)
        pdf.line(x, y, xx, yy)

    def arrow(x, y, xx, yy, color=GREY):
        line(x, y, xx, yy, color)
        angle = math.atan2(yy - y, xx - x)
        for sign in (1, -1):
            t = angle + sign * .52
            line(xx, yy, xx - 4 * math.cos(t), yy - 4 * math.sin(t), color)

    def box(x, width, headline, subline, special=False):
        pdf.setStrokeColor(TEAL if special else EDGE)
        pdf.setFillColor(WASH if special else PALE)
        pdf.setLineWidth(.7)
        pdf.roundRect(x, 43, width, 40, 4, fill=1, stroke=1)
        text(x + width / 2, 66, headline, True, 9.8,
             TEAL if special else INK, width - 8)
        text(x + width / 2, 53, subline, False, 9.5, GREY, width - 8)

    box(58, 74, "Channel", "b uses")
    box(161, 109, "Random unitary", "index hidden", True)
    box(299, 98, "Displacement", "input control")
    text(17, 59.5, "Input", True)
    arrow(37, 63, 58, 63)
    arrow(132, 63, 161, 63)
    arrow(270, 63, 299, 63)
    arrow(397, 63, 417, 63)
    text(435, 59.5, "Data", True)
    text(215.5, 111, "List of L independent uniform draws", color=TEAL)
    arrow(215.5, 103, 215.5, 83, TEAL)
    arrow(215.5, 103, 417, 103, TEAL)
    text(435, 99.5, "List", True, color=TEAL)
    text(135, 11, "Sender chooses a signed cyclic shift")
    line(231, 14, 348, 14)
    arrow(348, 14, 348, 43)
    pdf.showPage()
    pdf.save()


if __name__ == "__main__":
    draw()
