#!/usr/bin/env python3
"""
보고서 자동 검수기 (check_report.py 보조)
재현 테스트 때 솔라가 새로 쓴 docx를 사람 눈 대신 걸러주는 용도.

usage: python check_report_extra.py report.docx [--pages]
"""
import sys, re, zipfile, difflib, itertools, subprocess, shutil, tempfile, os
from xml.etree import ElementTree as ET

W = '{http://schemas.openxmlformats.org/wordprocessingml/2006/main}'

# 과제 명세가 요구하는 값
BODY_PT        = 11.0     # 본문 글자 크기 고정
MAX_PAGES      = 20       # 최대 장수
DUP_THRESHOLD  = 0.75     # 문장 중복 판정 유사도
VERSION_PREFIX = 'skill 버전'

# 필수 포함 항목(명세 30~34행) — 각 항목을 대표하는 키워드
REQUIRED = {
    '1. 질병·타겟 단백질 선정': ['타겟', '단백질'],
    '2. 모델 선정 설명':        ['모델', '선정'],
    '3. 최종 후보 구조 설명':   ['최종', '후보'],
    '4. 탐색 범위 확장':        ['생성', '화학 공간'],
}

results = []   # (level, message) — level: 'OK' | 'WARN' | 'FAIL'

def log(level, msg):
    results.append((level, msg))


def load(path):
    z = ET.fromstring(zipfile.ZipFile(path).read('word/document.xml'))
    return z.find(W + 'body')


def para_text(p):
    return ''.join(t.text or '' for t in p.iter(W + 't')).strip()


# ---------- 1. 본문 글자 크기 ----------
def check_font(body):
    bad = []
    started = False          # 첫 절 제목 전(문서 제목·이름·학번)은 본문이 아니다
    for p in body.findall(W + 'p'):
        txt = para_text(p)
        if not started:
            if re.match(r'^0\.\s', txt):
                started = True
            continue
        if len(txt) < 25:                      # 제목·캡션은 제외
            continue
        if re.match(r'^(그림|표)\s*\d+\.', txt):
            continue
        if re.match(r'^(\d+(-\d+)?\.|부록\s)', txt):   # 절 제목·부록 제목 제외
            continue
        sizes = {int(s.get(W + 'val')) / 2
                 for s in p.iter(W + 'sz') if s.get(W + 'val')}
        off = sizes - {BODY_PT}
        if off:
            bad.append((sorted(off), txt[:40]))
    if bad:
        for sz, t in bad[:5]:
            log('FAIL', f'본문 글자 크기 {sz}pt (11pt 아님): {t}…')
        if len(bad) > 5:
            log('FAIL', f'…외 {len(bad)-5}개 단락')
    else:
        log('OK', f'본문 글자 크기 전부 {BODY_PT}pt')


# ---------- 2. 그림·표 번호 연속성 ----------
def check_numbering(body):
    for kind in ('그림', '표'):
        nums = []
        for p in body.iter(W + 'p'):
            m = re.match(rf'^{kind}\s*(\d+)\.', para_text(p))
            if m:
                nums.append(int(m.group(1)))
        if not nums:
            log('WARN', f'{kind} 캡션을 못 찾음')
            continue
        expected = list(range(1, len(nums) + 1))
        if nums == expected:
            log('OK', f'{kind} 번호 1~{len(nums)} 연속')
        else:
            missing = sorted(set(expected) - set(nums))
            dup = sorted({n for n in nums if nums.count(n) > 1})
            log('FAIL', f'{kind} 번호 불연속 — 실제 {nums}'
                        + (f' / 빠짐 {missing}' if missing else '')
                        + (f' / 중복 {dup}' if dup else ''))


# ---------- 3. 중복 문장 ----------
def check_duplicates(body):
    paras = [t for t in (para_text(p) for p in body.findall(W + 'p'))
             if len(t) > 15]
    sents = []
    for pi, t in enumerate(paras):
        if re.match(r'^(그림|표)\s*\d+\.', t):   # 캡션↔본문 호응은 정상이므로 제외
            continue
        for s in re.split(r'(?<=다\.)\s+', t):
            s = s.strip()
            if len(s) > 15:
                sents.append((pi, s))
    norm = lambda s: re.sub(r'[^0-9A-Za-z가-힣%]', '', s)
    hits = 0
    for (a, s1), (b, s2) in itertools.combinations(sents, 2):
        n1, n2 = norm(s1), norm(s2)
        if len(n1) < 20 or len(n2) < 20:
            continue
        r = difflib.SequenceMatcher(None, n1, n2).ratio()
        if r >= DUP_THRESHOLD:
            hits += 1
            log('FAIL', f'중복 문장 (유사도 {r:.2f})\n'
                        f'        단락{a}: {s1[:60]}\n'
                        f'        단락{b}: {s2[:60]}')
    if not hits:
        log('OK', f'중복 문장 없음 (유사도 {DUP_THRESHOLD} 기준, {len(sents)}문장 검사)')


# ---------- 4. 필수 포함 항목 ----------
def check_required(body):
    full = '\n'.join(para_text(p) for p in body.iter(W + 'p'))
    for name, kws in REQUIRED.items():
        if all(k in full for k in kws):
            log('OK', f'필수 항목 {name}')
        else:
            miss = [k for k in kws if k not in full]
            log('WARN', f'필수 항목 {name} — 키워드 {miss} 안 보임')


# ---------- 5. 버전 꼬리 ----------
def check_version(body):
    lines = [t for t in (para_text(p) for p in body.iter(W + 'p')) if t]
    last = lines[-1] if lines else ''
    if last.startswith(VERSION_PREFIX):
        log('OK', f'버전 꼬리: {last}')
    else:
        log('FAIL', f'마지막 줄이 "{VERSION_PREFIX}"로 시작하지 않음: {last[:50]}')


# ---------- 6. 쪽수 (--pages, LibreOffice 필요) ----------
def check_pages(path):
    if not shutil.which('soffice'):
        log('WARN', '쪽수 검사 건너뜀 (soffice 없음)')
        return
    with tempfile.TemporaryDirectory() as d:
        subprocess.run(['soffice', '--headless', '--convert-to', 'pdf',
                        '--outdir', d, path],
                       capture_output=True, timeout=180)
        pdf = os.path.join(d, os.path.splitext(os.path.basename(path))[0] + '.pdf')
        if not os.path.exists(pdf):
            log('WARN', '쪽수 검사 실패 (변환 안 됨)')
            return
        out = subprocess.run(['pdfinfo', pdf], capture_output=True, text=True).stdout
        m = re.search(r'Pages:\s+(\d+)', out)
        if not m:
            log('WARN', '쪽수 검사 실패 (pdfinfo)')
            return
        n = int(m.group(1))
        if n <= MAX_PAGES:
            log('OK', f'{n}쪽 (최대 {MAX_PAGES}쪽)')
        else:
            log('FAIL', f'{n}쪽 — 최대 {MAX_PAGES}쪽 초과')


def main():
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit(2)
    path = sys.argv[1]
    body = load(path)

    check_font(body)
    check_numbering(body)
    check_duplicates(body)
    check_required(body)
    check_version(body)
    if '--pages' in sys.argv:
        check_pages(path)

    icon = {'OK': '  [OK]  ', 'WARN': '  [WARN]', 'FAIL': '  [FAIL]'}
    print(f'\n=== {os.path.basename(path)} ===')
    for lv, msg in results:
        print(icon[lv], msg)
    n_fail = sum(1 for lv, _ in results if lv == 'FAIL')
    n_warn = sum(1 for lv, _ in results if lv == 'WARN')
    print(f'\nFAIL {n_fail} / WARN {n_warn}')
    sys.exit(1 if n_fail else 0)


if __name__ == '__main__':
    main()