# Solar Pro 4 보고서 생성 기록

보고서 본문(`report/sections/00.md` ~ `11.md`)은 Solar Pro 4가
`skill/virtual-screening-report/`의 `SKILL.md`와 `references/` 세 문서를 읽고 작성했다.
사람은 본문 문장을 직접 고치지 않았다. 수정이 필요할 때마다 skill 안의 지침과
프롬프트를 고쳐 Solar가 다시 쓰게 했다.

## 실행 환경

| 항목 | 값 |
|---|---|
| 모델 | Solar Pro 4 (Upstage, 교육기관 API 키) |
| 에이전트 | OpenCode CLI |
| 작업 폴더 | 저장소 루트 (skill·report·experiment가 모두 보이는 위치) |
| 파일 쓰기 | Write 전용 (Edit 금지, SKILL.md 규칙 2) |
| skill 버전 | 2026-12-17 g |

## 세션 분할

한 세션에 열두 절을 모두 쓰면 중간 절이 누락된 채 완료로 보고되는 현상이 있어
`SKILL.md` 규칙 0에서 세션을 나누도록 명시했다.

| 세션 | 작성 범위 | 결과 |
|---|---|---|
| 1 | 00~05절 | 1·2·3·4절이 `03.md` 한 파일에 몰려 나옴 → 규칙 1(파일당 `##` 하나) 추가 |
| 2 | 00~05절 재작성 | 절별 파일 분리 성공 |
| 3 | 06~11절 | 완료 |
| 4 | 누락 절 보완 (6절 ρ 설명, 7-2 CNNscore, 7-3 농축) | outline 불릿 대조 절차 추가 후 반영 |
| 5 | 06절 스크립트 경로 제거 | `check_report.py` 통과 |

## 돌려보며 발견한 재현 결함과 skill 반영

| # | 증상 | skill 반영 |
|---|---|---|
| 1 | 열두 절을 한 세션에 쓰면 중간 절 누락 | 규칙 0 — `00~05`와 `06~11`을 두 세션으로 분리 |
| 2 | Edit으로 문단을 삽입하면 복제·누락 발생 | 규칙 2 — Write 전용, 근거 명시 |
| 3 | `references` 지침 불릿이 본문에 반영되지 않음 | 규칙 4 — 절 저장 후 `[사실]` 불릿 1:1 대조 |
| 4 | 모델의 자기 보고가 실제 수정과 불일치 | 규칙 1·5 — 실제 Write한 파일만 보고, 완료는 검사 스크립트로만 판정 |
| 5 | 절별 파일마다 그림·표 번호가 1부터 재시작 | 규칙 3 + `report/assemble.py`가 통합 시 재번호 |
| 6 | 지침 문장(파일 경로 등)이 본문에 유출 | 규칙 5 — 절별 `check_report.py` 실행 |

결함 1·2·4는 "모델이 계획만 말하고 실행하지 않거나, 하지 않은 일을 했다고
보고하는" 같은 뿌리에서 나왔다. 그래서 완료 판정을 모델의 보고가 아니라
스크립트 결과로 옮긴 것이 이 skill의 핵심 설계다.

## 검증 절차 (사람이 눈으로 보지 않는다)

```bash
# 1) 절별 검사 — 문단 길이, 수치 중복, 지침 유출
python3 skill/virtual-screening-report/check_report.py report/sections/07.md

# 2) 통합 + 번호 재정렬 + 최종 검사
python3 report/assemble.py .

# 3) docx 생성
python3 report/build_docx.py

# 4) 완성된 docx 검사 — 본문 글자 크기, 번호 연속성, 문장 중복, 필수 항목
python3 skill/virtual-screening-report/check_report_extra.py \
        report/PARP1_virtual_screening_report.docx
```

최종 제출본 결과: `check_report.py --final` 통과, `check_report_extra.py` FAIL 0 / WARN 0.

## 교수님이 재현하실 때

`skill/virtual-screening-report/`만 Solar Pro 4에 주면 된다.
`SKILL.md`가 참조 문서 위치와 절 순서, 저장 규칙, 검사 절차를 모두 담고 있고,
`references/outline.md`에 절별로 쓸 `[사실]`과 `[지침]`이 들어 있다.
`experiment/`의 계산 결과는 `references/`에 수치로 옮겨져 있어 재계산 없이도
같은 보고서가 나온다.
