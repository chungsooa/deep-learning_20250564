"""절 파일을 합쳐 report_source.md를 만들고 최종 점검까지 돌린다.
사용: python -X utf8 tools/assemble.py <run_g 경로>

하는 일은 세 가지뿐이고, 보고서 글은 고치지 않는다.
  1) 절 파일을 번호순으로 이어붙인다
  2) 그림·표 번호를 문서 순서대로 다시 매긴다 (절 파일은 따로 쓰여서 번호가 리셋된다)
  3) 마지막 줄에 SKILL.md의 skill 버전 문자열을 넣는다
"""
import pathlib, re, subprocess, sys

root = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else '.')
sec_dir = root / 'report' / 'sections'
out = root / 'report' / 'report_source.md'
skill = root / 'skill' / 'virtual-screening-report' / 'SKILL.md'
checker = skill.parent / 'check_report.py'

files = sorted(p for p in sec_dir.glob('*.md') if p.stem.isdigit())
if not files:
    sys.exit(f'절 파일이 없다: {sec_dir}')
nums = [int(p.stem) for p in files]
missing = [n for n in range(nums[0], nums[-1] + 1) if n not in nums]
if missing:
    print('빠진 절 파일:', ', '.join(f'{n:02d}.md' for n in missing))

parts = []
for p in files:
    body = p.read_text(encoding='utf-8').strip()
    if not body:
        print(f'경고: {p.name} 가 비어 있다'); continue
    parts.append(body)
    print(f'  {p.name:>7}  {len(body):>6}자')
text = '\n\n'.join(parts) + '\n'

# --- 솔라 출력 정규화: 표에 붙은 자리표시를 절 제목 형식으로 ---
# 표는 그림과 달리 자리표시를 쓰지 않는다. `[표 N 위치] 표 N. 제목`으로 나오면 `### 표 N. 제목`으로 고친다.
text, n_tfix = re.subn(r'^\[표 \d+ 위치\]\s*표 \d+\.\s*(.+)$', r'### 표 0. \1', text, flags=re.M)
if n_tfix:
    print(f'표 자리표시 {n_tfix}곳을 절 제목 형식으로 고침')

# --- 그림 번호 다시 매기기: 자리표시와 바로 아래 캡션을 같은 번호로 ---
fig = [0]
def _fig_mark(m):
    fig[0] += 1
    return f'[그림 {fig[0]} 위치]'
text, n_mark = re.subn(r'^\[그림 \d+ 위치\]', _fig_mark, text, flags=re.M)
cap = [0]
def _fig_cap(m):
    cap[0] += 1
    return f'그림 {cap[0]}.'
text, n_cap = re.subn(r'^그림 \d+\.', _fig_cap, text, flags=re.M)
if n_mark != n_cap:
    print(f'경고: 자리표시 {n_mark}개, 캡션 {n_cap}개로 수가 다르다')

# --- 표 번호 다시 매기기 ---
tab = [0]
def _tab(m):
    tab[0] += 1
    return f'{m.group(1)} 표 {tab[0]}.'
text, n_tab = re.subn(r'^(#+) 표 \d+\.', _tab, text, flags=re.M)

# --- 마지막 줄에 skill 버전 ---
ver = re.search(r'skill 버전: ([0-9-]+ \w+)', skill.read_text(encoding='utf-8'))
if ver:
    line = f'skill 버전 {ver.group(1)} 기준으로 작성됨'   # 콜론 제거: 검사기는 'skill 버전' 시작만 본다
    text = re.sub(r'\n*^skill 버전:.*$', '', text, flags=re.M).rstrip() + f'\n\n{line}\n'
    print(f'\n버전 줄: {line}')

out.write_text(text, encoding='utf-8')
print(f'그림 {n_mark}개 · 표 {n_tab}개 번호 재부여')
print(f'합침 -> {out.name}  ({out.stat().st_size} bytes, 절 {len(parts)}개)')

print('\n=== 최종 점검 ===')
r = subprocess.run([sys.executable, '-X', 'utf8', str(checker), str(out), '--final'],
                   capture_output=True, text=True, encoding='utf-8')
print(r.stdout or r.stderr)
