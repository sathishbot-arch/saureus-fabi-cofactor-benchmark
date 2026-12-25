import re
from docx import Document
from docx.shared import Pt, Inches, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_LINE_SPACING
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.section import WD_ORIENT
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

SUB = {"₀":"0","₁":"1","₂":"2","₃":"3","₄":"4","₅":"5","₆":"6","₇":"7","₈":"8","₉":"9","₊":"+","₋":"-","ₐ":"a","ₑ":"e"}
SUP = {"⁰":"0","¹":"1","²":"2","³":"3","⁴":"4","⁵":"5","⁶":"6","⁷":"7","⁸":"8","⁹":"9","⁺":"+","⁻":"-"}

def add_runs(p, text, bold=False, italic=False, size=None):
    """Parse markup: **bold**, //italic//, ^{sup}, _{sub}; unicode super/subscripts converted."""
    text = str(text)
    # convert unicode scripts into markup
    out = []; i = 0
    while i < len(text):
        ch = text[i]
        if ch in SUB:
            j = i
            while j < len(text) and text[j] in SUB: j += 1
            out.append("_{" + "".join(SUB[c] for c in text[i:j]) + "}"); i = j
        elif ch in SUP:
            j = i
            while j < len(text) and text[j] in SUP: j += 1
            out.append("^{" + "".join(SUP[c] for c in text[i:j]) + "}"); i = j
        else:
            out.append(ch); i += 1
    text = "".join(out)
    tokens = re.split(r"(\*\*.*?\*\*|//.*?//|\^\{.*?\}|_\{.*?\})", text)
    for t in tokens:
        if not t: continue
        b, it, sup, sub = bold, italic, False, False
        if t.startswith("**") and t.endswith("**"):
            t = t[2:-2]; b = True
        elif t.startswith("//") and t.endswith("//") and len(t) > 4:
            t = t[2:-2]; it = True
        elif t.startswith("^{") and t.endswith("}"):
            t = t[2:-1]; sup = True
        elif t.startswith("_{") and t.endswith("}"):
            t = t[2:-1]; sub = True
        # nested markup inside bold/italic
        if (b != bold or it != italic) and re.search(r"\^\{|_\{|//", t):
            add_runs(p, t, b, it, size); continue
        parts = t.split("\n")
        for pi, part in enumerate(parts):
            r = p.add_run(part)
            if pi < len(parts) - 1: r.add_break()
            r.bold = b; r.italic = it
            if sup: r.font.superscript = True
            if sub: r.font.subscript = True
            if size: r.font.size = Pt(size)
        continue
        r = p.add_run(t)
        r.bold = b; r.italic = it
        if sup: r.font.superscript = True
        if sub: r.font.subscript = True
        if size: r.font.size = Pt(size)
    return p

def setup(doc, landscape=False, margin=1.0, font="Times New Roman", size=11):
    st = doc.styles["Normal"]
    st.font.name = font; st.font.size = Pt(size)
    st.element.rPr.rFonts.set(qn("w:eastAsia"), font)
    pf = st.paragraph_format
    pf.space_after = Pt(4); pf.space_before = Pt(0); pf.line_spacing = 1.15
    for s in doc.sections:
        if landscape:
            s.orientation = WD_ORIENT.LANDSCAPE
            s.page_width, s.page_height = Inches(11), Inches(8.5)
        s.left_margin = s.right_margin = Inches(margin)
        s.top_margin = s.bottom_margin = Inches(margin)
    for name, sz in [("Heading 1", 13), ("Heading 2", 11.5), ("Heading 3", 11)]:
        h = doc.styles[name]
        h.font.name = font; h.font.size = Pt(sz); h.font.bold = True; h.font.color.rgb = RGBColor(0, 0, 0)
        h.element.rPr.rFonts.set(qn("w:eastAsia"), font)

def para(doc, text="", align=None, bold=False, italic=False, size=None, space_after=None, space_before=None):
    p = doc.add_paragraph()
    if align == "center": p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    elif align == "justify": p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    elif align == "right": p.alignment = WD_ALIGN_PARAGRAPH.RIGHT
    elif align is None: p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    add_runs(p, text, bold, italic, size)
    if space_after is not None: p.paragraph_format.space_after = Pt(space_after)
    if space_before is not None: p.paragraph_format.space_before = Pt(space_before)
    return p

def heading(doc, text, level=1):
    p = doc.add_paragraph(style=f"Heading {level}")
    add_runs(p, text, bold=True)
    p.paragraph_format.keep_with_next = True
    return p

def caption(doc, label, text, size=9.5):
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    add_runs(p, f"**{label}** " + text, size=size)
    p.paragraph_format.space_after = Pt(8)
    return p

def shade(cell, color):
    tcPr = cell._tc.get_or_add_tcPr()
    shd = OxmlElement("w:shd"); shd.set(qn("w:val"), "clear"); shd.set(qn("w:color"), "auto"); shd.set(qn("w:fill"), color)
    tcPr.append(shd)

def set_cell_border(cell, **kw):
    tcPr = cell._tc.get_or_add_tcPr()
    b = tcPr.find(qn("w:tcBorders"))
    if b is None:
        b = OxmlElement("w:tcBorders"); tcPr.append(b)
    for edge, val in kw.items():
        e = b.find(qn(f"w:{edge}"))
        if e is None:
            e = OxmlElement(f"w:{edge}"); b.append(e)
        for k, v in val.items(): e.set(qn(f"w:{k}"), str(v))

def table(doc, header, rows, size=8, widths=None, bold_rows=(), header_fill="DCE6F1"):
    t = doc.add_table(rows=1, cols=len(header))
    t.alignment = WD_TABLE_ALIGNMENT.CENTER
    t.autofit = True
    for i, h in enumerate(header):
        c = t.rows[0].cells[i]; c.text = ""
        p = c.paragraphs[0]; p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        add_runs(p, h, bold=True, size=size)
        p.paragraph_format.space_after = Pt(1)
        shade(c, header_fill)
    # repeat header row
    trPr = t.rows[0]._tr.get_or_add_trPr()
    th = OxmlElement("w:tblHeader"); th.set(qn("w:val"), "true"); trPr.append(th)
    for ri, row in enumerate(rows):
        cells = t.add_row().cells
        for i, v in enumerate(row):
            c = cells[i]; c.text = ""
            p = c.paragraphs[0]
            p.alignment = WD_ALIGN_PARAGRAPH.LEFT if i == 0 else WD_ALIGN_PARAGRAPH.CENTER
            add_runs(p, v, bold=(ri in bold_rows), size=size)
            p.paragraph_format.space_after = Pt(1)
    # ACS style: horizontal rules only
    n = len(t.rows)
    for ri, row in enumerate(t.rows):
        for c in row.cells:
            kw = {"left": {"val": "nil"}, "right": {"val": "nil"}, "insideH": {"val": "nil"}, "insideV": {"val": "nil"}}
            kw["top"] = {"val": "single", "sz": 8, "color": "000000"} if ri == 0 else {"val": "nil"}
            kw["bottom"] = {"val": "single", "sz": 8 if ri in (0, n - 1) else 2, "color": "000000" if ri in (0, n - 1) else "BFBFBF"}
            set_cell_border(c, **kw)
    if widths:
        tblPr = t._tbl.tblPr
        mar = OxmlElement("w:tblCellMar")
        for side, v in (("left", 40), ("right", 40)):
            e = OxmlElement(f"w:{side}"); e.set(qn("w:w"), str(v)); e.set(qn("w:type"), "dxa"); mar.append(e)
        tblPr.append(mar)
        t.autofit = False
        lay = OxmlElement("w:tblLayout"); lay.set(qn("w:type"), "fixed"); t._tbl.tblPr.append(lay)
        grid = t._tbl.find(qn("w:tblGrid"))
        if grid is not None:
            for i, gc in enumerate(grid.findall(qn("w:gridCol"))):
                if i < len(widths): gc.set(qn("w:w"), str(int(widths[i] * 1440)))
        for row in t.rows:
            for i, w in enumerate(widths):
                row.cells[i].width = Inches(w)
    doc.add_paragraph().paragraph_format.space_after = Pt(2)
    return t

def picture(doc, path, width):
    p = doc.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.add_run().add_picture(path, width=Inches(width))
    p.paragraph_format.keep_with_next = True
    return p

def page_break(doc):
    doc.add_page_break()

def footer_page_numbers(doc, text):
    for s in doc.sections:
        f = s.footer.paragraphs[0]; f.alignment = WD_ALIGN_PARAGRAPH.CENTER
        add_runs(f, text + "  |  Page ", size=8.5)
        fld = OxmlElement("w:fldSimple"); fld.set(qn("w:instr"), "PAGE")
        f._p.append(fld)

MINUS = "−"
def f3(x, sign=False):
    s = f"{abs(x):.3f}"
    if x < 0: return MINUS + s
    return ("+" + s) if sign else s
def f2(x, sign=False):
    s = f"{abs(x):.2f}"
    if x < 0: return MINUS + s
    return ("+" + s) if sign else s
def fp(p):
    if isinstance(p, str): p = float(p)
    if p < 0.001:
        m, e = f"{p:.2e}".split("e")
        return f"{m} × 10{''.join({'0':'⁰','1':'¹','2':'²','3':'³','4':'⁴','5':'⁵','6':'⁶','7':'⁷','8':'⁸','9':'⁹','-':'⁻'}[c] for c in str(int(e)))}"
    return f"{p:.3f}" if p < 0.1 else f"{p:.2f}" if p < 1 else f"{p:.2f}"
def ci(c, sign=True):
    return f"[{f3(c[0], sign)}, {f3(c[1], sign)}]"
