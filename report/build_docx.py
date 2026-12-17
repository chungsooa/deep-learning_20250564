import re, os, sys, glob, pathlib
from docx import Document
from docx.shared import Pt, Cm, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

SRC, OUT = sys.argv[1], sys.argv[2]
# 저장소 루트는 이 스크립트(report/build_docx.py)의 상위 폴더다. 절대경로를 박지 않는다.
_ROOT = pathlib.Path(__file__).resolve().parent.parent
FIG = str(_ROOT / 'experiment' / 'figures') + os.sep
FONT = '맑은 고딕'
BODY, CAP, TAB, TAB_WIDE = 11, 9, 8.5, 7.5
_raw = open(SRC, encoding='utf-8').read()
# 솔라 출력 정규화: `[그림 N 위치]`·`[그림 N 위치 (부록 A)]` → `그림 N 위치`, `##`/`###` 제목 → 맨 제목
_raw = re.sub(r'^\[그림 (\d+) 위치[^\]]*\]$', r'그림 \1 위치', _raw, flags=re.M)
_raw = re.sub(r'^#{2,4} ', '', _raw, flags=re.M)
lines = _raw.split('\n')

doc = Document()
sec = doc.sections[0]
sec.page_width, sec.page_height = Cm(21.0), Cm(29.7)
sec.left_margin = sec.right_margin = Cm(2.0)
sec.top_margin = sec.bottom_margin = Cm(2.0)
TEXTW = 17.0

def setfont(run, size, bold=False, color=None):
    run.font.name = FONT; run.font.size = Pt(size); run.font.bold = bold
    rpr = run._element.get_or_add_rPr()
    rf = rpr.find(qn('w:rFonts'))
    if rf is None: rf = OxmlElement('w:rFonts'); rpr.append(rf)
    for a in ('w:ascii','w:hAnsi','w:eastAsia','w:cs'): rf.set(qn(a), FONT)
    if color: run.font.color.rgb = RGBColor(*color)

st = doc.styles['Normal']; st.font.name = FONT; st.font.size = Pt(BODY)
st.element.rPr.rFonts.set(qn('w:eastAsia'), FONT)
pf = st.paragraph_format; pf.space_before = Pt(0); pf.space_after = Pt(3); pf.line_spacing = 1.15

def para(text, size=BODY, bold=False, align=None, after=3, before=0, keep=False):
    p = doc.add_paragraph(); r = p.add_run(text); setfont(r, size, bold)
    p.paragraph_format.space_after = Pt(after); p.paragraph_format.space_before = Pt(before)
    if align: p.alignment = align
    if keep: p.paragraph_format.keep_with_next = True
    return p

def caption(cell_or_doc, caplines):
    # 첫 줄(그림 N. 결론 문장)은 굵게, 나머지는 보통. 글은 그대로.
    p = cell_or_doc.add_paragraph()
    p.paragraph_format.space_after = Pt(8); p.paragraph_format.line_spacing = 1.0
    first = caplines[0]
    m = re.match(r'(그림 \d+\.)(.*)', first)
    r = p.add_run(m.group(1)); setfont(r, CAP, True)
    r = p.add_run(m.group(2)); setfont(r, CAP, True)
    for c in caplines[1:]:
        r = p.add_run(' ' + c); setfont(r, CAP)
    return p

# 보고서 그림 번호 → experiment/figures/ 파일 번호 (references/figures.md의 대조표)
FILENO = {1: 1, 2: 8, 3: 16, 4: 2, 5: 4, 6: 9, 7: 15, 8: 10, 9: 12, 10: 6,
          11: 7, 12: 11, 13: 14, 14: 13, 15: 20, 16: 17, 17: 18, 18: 19,
          19: 21, 20: 3, 21: 5}

def figfile(n):
    return glob.glob(FIG + f'fig{FILENO[int(n)]:02d}_*.png')[0]

# 보고서 번호 기준 그림 너비(cm)
WIDTH = {4: 11, 10: 8.3, 11: 8.3, 6: 11, 14: 15.5, 13: 11, 19: 15}
def picture(container, n, width):
    p = container.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_after = Pt(2); p.paragraph_format.keep_with_next = True
    p.add_run().add_picture(figfile(n), width=Cm(width))

def no_split(table, header_repeat=False):
    """표의 각 행이 페이지 경계에서 쪼개지지 않게 한다. Word가 행을 통째로 다음 쪽으로 넘긴다."""
    for ri, row in enumerate(table.rows):
        trPr = row._tr.get_or_add_trPr()
        trPr.append(OxmlElement('w:cantSplit'))
        if header_repeat and ri == 0:
            trPr.append(OxmlElement('w:tblHeader'))   # 쪽이 넘어가면 머리행을 다시 그린다


def shade(cell, hexcolor):
    tcPr = cell._element.get_or_add_tcPr(); sh = OxmlElement('w:shd')
    sh.set(qn('w:val'), 'clear'); sh.set(qn('w:color'), 'auto'); sh.set(qn('w:fill'), hexcolor); tcPr.append(sh)

def table(rows):
    rows = [[c.strip() for c in r.strip().strip('|').split('|')] for r in rows]
    rows = [r for r in rows if not all(re.fullmatch(r'-+', c) for c in r)]
    ncol = len(rows[0])
    t = doc.add_table(rows=len(rows), cols=ncol); t.style = 'Table Grid'
    no_split(t, header_repeat=True)
    t.alignment = WD_TABLE_ALIGNMENT.CENTER; t.autofit = False
    # 열 너비: 열별 최대 글자 수 비율(최소·최대 제한)
    L = [max(min(len(r[j]), 34) for r in rows) + (5 if ncol >= 10 else 4) for j in range(ncol)]
    # 한 낱말이 잘려 줄바꿈되지 않도록 열마다 최소 너비를 준다
    _size = TAB_WIDE if ncol >= 10 else TAB
    _unit = _size * 0.0353 * 0.98
    def _tw(word):
        return sum(1.0 if ord(c) > 0x2000 else 0.55 for c in word) * _unit
    MIN = [min(max(max((_tw(w) for w in r[j].split()), default=0) for r in rows) + 0.22, 4.2)
           for j in range(ncol)]
    W = [TEXTW * l / sum(L) for l in L]
    for _ in range(8):
        short = [j for j in range(ncol) if W[j] < MIN[j] - 1e-6]
        if not short: break
        need = sum(MIN[j] - W[j] for j in short)
        slack = [(j, W[j] - MIN[j]) for j in range(ncol) if W[j] > MIN[j]]
        tot = sum(v for _, v in slack)
        if tot <= 0: break
        take = min(need, tot * 0.9)
        for j, v in slack: W[j] -= take * v / tot
        for j in short: W[j] += take * (MIN[j] - W[j]) / need
    for i, r in enumerate(rows):
        for j, c in enumerate(r):
            cell = t.cell(i, j); cell.width = Cm(W[j])
            p = cell.paragraphs[0]; p.paragraph_format.space_after = Pt(0); p.paragraph_format.line_spacing = 1.0
            run = p.add_run(c); setfont(run, TAB_WIDE if ncol >= 10 else TAB, bold=(i == 0))
            if i == 0: shade(cell, 'D9E2F3')
    for j in range(ncol):
        for cell in t.columns[j].cells: cell.width = Cm(W[j])
    grid = t._tbl.tblGrid
    for j, gc in enumerate(grid.findall(qn('w:gridCol'))): gc.set(qn('w:w'), str(int(W[j] / 2.54 * 1440)))
    # 표가 쪽 사이에서 갈라지지 않게(쪽보다 크면 자연히 나뉨)
    for r_ in (t.rows[:-1] if len(t.rows) <= 25 else []):
        for cell in r_.cells:
            for p_ in cell.paragraphs: p_.paragraph_format.keep_with_next = True
    # 머리행 반복
    trPr = t.rows[0]._tr.get_or_add_trPr(); h = OxmlElement('w:tblHeader'); h.set(qn('w:val'), 'true'); trPr.append(h)
    doc.add_paragraph().paragraph_format.space_after = Pt(2)

def block(i):
    out = []
    while i < len(lines) and lines[i].strip():
        out.append(lines[i].strip()); i += 1
    return out, i

heading_re = re.compile(r'^(?:\d+(?:-\d+)?|부록 [A-Z])\. \S')
i = 0
while i < len(lines):
    s = lines[i].strip()
    if not s: i += 1; continue
    if s.startswith('# '):
        para(s[2:], 16, True, WD_ALIGN_PARAGRAPH.CENTER, after=8); i += 1; continue
    m = re.fullmatch(r'그림 (\d+) 위치', s)
    if m:
        n = int(m.group(1))
        if n == 10:   # 그림 10·11(타겟 틀린 모델 vs 맞춘 모델) 나란히
            cap6, j = block(i + 1)
            while not lines[j].strip(): j += 1
            assert lines[j].strip() == '그림 11 위치'
            cap7, j = block(j + 1)
            t = doc.add_table(rows=1, cols=2); t.alignment = WD_TABLE_ALIGNMENT.CENTER
            no_split(t)
            for k, (fn, cp, w) in enumerate(((10, cap6, 6.4), (11, cap7, 10.2))):
                cell = t.cell(0, k); cell.width = Cm(w + 0.2)
                cell.paragraphs[0].paragraph_format.space_after = Pt(0)
                picture(cell, fn, w); caption(cell, cp)
            for gj, gc in enumerate(t._tbl.tblGrid.findall(qn('w:gridCol'))): gc.set(qn('w:w'), str(int((6.6, 10.4)[gj] / 2.54 * 1440)))
            i = j; continue
        cap, i = block(i + 1)
        picture(doc, n, WIDTH.get(n, 16.5)); caption(doc, cap); continue
    if re.match(r'^표 \d+\. ', s):
        para(s, CAP + 0.5, True, after=2, before=4, keep=True); i += 1
        while not lines[i].strip(): i += 1
        rows = []
        while i < len(lines) and lines[i].strip().startswith('|'):
            rows.append(lines[i]); i += 1
        table(rows); continue
    if s.startswith('|'):          # 번호 없는 표도 표로 그린다 (안 그리면 마크다운이 글로 찍힌다)
        rows = []
        while i < len(lines) and lines[i].strip().startswith('|'):
            rows.append(lines[i]); i += 1
        table(rows); continue
    if heading_re.match(s) and len(s) < 45 and not s.endswith('다.'):
        lvl1 = '-' not in s.split('.')[0]
        para(s, 13 if lvl1 else 11.5, True, after=3, before=8 if lvl1 else 4, keep=True); i += 1; continue
    blk, i = block(i)
    if blk[0].startswith('표 4 각주:') or blk[0].startswith('표 5 각주:'):
        for b in blk: para(b, CAP, after=2)
        continue
    para(' '.join(blk))

# 쪽 번호
footer = sec.footer.paragraphs[0]; footer.alignment = WD_ALIGN_PARAGRAPH.CENTER
r = footer.add_run()
for tag, txt in (('begin', None), (None, 'PAGE'), ('end', None)):
    if tag:
        e = OxmlElement('w:fldChar'); e.set(qn('w:fldCharType'), tag)
    else:
        e = OxmlElement('w:instrText'); e.set(qn('xml:space'), 'preserve'); e.text = txt
    r._r.append(e)
setfont(r, 9)
doc.save(OUT)
