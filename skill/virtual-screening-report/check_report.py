"""보고서 점검 스크립트.
절을 저장할 때마다: python -X utf8 check_report.py 보고서.md
마지막 절까지 끝낸 뒤:  python -X utf8 check_report.py 보고서.md --final"""
import re, sys, io
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
MAX_SENT = 4                      # 한 문단 최대 문장 수
args = [a for a in sys.argv[1:] if not a.startswith('--')]
FINAL = '--final' in sys.argv
text = open(args[0], encoding='utf-8').read()
errors, notes = [], []

def count_sentences(p):           # 마침표 뒤가 공백이나 끝일 때만 센다 (0.85, 가운뎃점은 세지 않음)
    return len(re.findall(r'[.!?][\"”)\]]*(?=\s|$)', p))

# 1. 문단 길이
for i, raw in enumerate(text.split('\n\n'), 1):
    p = raw.strip()
    if not p or p[0] in '|#[>-' or re.match(r'^(그림|표) \d+\.', p) or p.startswith(('skill 버전', '부록 A.')):
        continue
    n = count_sentences(p)
    if n > MAX_SENT:
        errors.append(f'문단 {i}: {n}문장. {MAX_SENT}문장 이하로 나눈다 - {p[:30]}')
    elif n == 1:
        notes.append(f'문단 {i}: 1문장 - {p[:30]}')

# 2. 그림 자리표시
marks = [int(x) for x in re.findall(r'^\[그림 (\d+) 위치[^\]\n]*\]\s*$', text, re.M)]
bad = re.findall(r'^(?!\[)[#\s]*그림 (\d+) 위치', text, re.M)
if bad: errors.append(f'그림 자리표시 형식 오류(대괄호 한 줄이어야 함): 그림 {", ".join(bad)}')
if marks != list(range(1, len(marks) + 1)): errors.append(f'그림 번호가 1,2,3…으로 이어지지 않음: {marks}')
for n in marks:
    if not re.search(rf'^\[그림 {n} 위치[^\]\n]*\]\s*\n+그림 {n}\.', text, re.M):
        errors.append(f'그림 {n}: 자리표시 바로 아래에 "그림 {n}. 결론 한 문장" 캡션이 없음')

# 3. 표 번호
tabs = [int(x) for x in re.findall(r'^#+ 표 (\d+)\.', text, re.M)]
if tabs != list(range(1, len(tabs) + 1)): errors.append(f'표 번호가 겹치거나 건너뜀: {tabs}')

# 4. 본문에 있으면 안 되는 말
for pat, why in [(r'\.(py|json|csv|md|npz|png)\b', '파일 이름'), (r'experiment[/\\]', '폴더 경로'),
                 (r'outline|figures\.md|style\.md|SKILL|manifest', '지침 파일 이름'),
                 (r'\[사진|\[데이터 필요', '자리표시/미확인 칸'), (r'직접 세어|확인했으므로|그대로 (쓴다|남긴다)', '작업 메모'),
                 (r'형식이다|순서로 적었다|맨 윗행', '지침 문장')]:
    for m in re.finditer(pat, text):
        s = text.rfind('\n', 0, m.start()) + 1
        errors.append(f'{why}: "{m.group(0)}" - {text[s:s+40].strip()}')
        break

_ne = [i for i, l in enumerate(text.splitlines()) if l.strip()]
_vl = [i for i, l in enumerate(text.splitlines()) if l.startswith('skill 버전')]
if _vl and (not FINAL or _vl != [_ne[-1]]):
    errors.append('skill 버전 줄은 맨 마지막 줄에만 둔다(중간 저장 중에는 쓰지 않는다)')

_num = re.compile(r'(?:−?[0-9][0-9,]*\.?[0-9]*\s?(?:%|Å|kcal/mol|배|초))'
                  r'|(?:[0-9]{1,3}(?:,[0-9]{3}){2,})')

# 4-c. 한 절 안에서 같은 수치를 여러 문단이 되풀이하는 경우
_seen = {}
def _flush():
    for _k, _v in _seen.items():
        if len(_v) > 1:
            errors.append('한 절에서 같은 수치를 ' + str(len(_v)) + '번 설명함(' + _k
                          + '). 처음 쓴 문단에만 두고 나머지에서 뺀다 - ' + _v[1][:30])
for _q in [q.strip() for q in text.split('\n\n')]:
    if not _q:
        continue
    if _q.startswith('#'):
        if not re.match(r'^#+\s*(그림|표) [0-9]+\.', _q):   # 표·그림 제목은 절이 아니다
            _flush(); _seen = {}
        continue
    if (_q[0] in '|[>-*' or re.match(r'^(그림|표) [0-9]+\.', _q)
            or _q.startswith(('skill 버전', '부록 A.'))):
        continue
    for _m in {m.group(0) for m in _num.finditer(_q)}:
        _seen.setdefault(_m, []).append(_q)
_flush()

# 5. 줄머리 공백, 구조
_indent = re.findall(r'^[ \t]+\S', text, re.M)      # f-string 안에 역슬래시를 두지 않는다(3.11 이하 호환)
if _indent: errors.append('줄머리 공백이 있는 줄 ' + str(len(_indent)) + '개')
if FINAL:                         # 구조 검사는 마지막에만 한다
    if '## 10.' not in text: errors.append('10절 없음')
    if '부록 A' not in text: errors.append('부록 A 없음')
    last = [l for l in text.splitlines() if l.strip()][-1]
    if not last.startswith('skill 버전'): errors.append('마지막 줄이 skill 버전 줄이 아님')

for e in errors: print('고칠 것:', e)
for n in notes[:5]: print('참고:', n)
print('글자 수:', len(text))
print('통과' if not errors else f'고칠 항목 {len(errors)}개')
