# 공주님이 직접 돌려야 하는 것 — 순서대로

제가 돌릴 수 있는 건 전부 돌려서 `experiment/`에 넣어 뒀습니다.
**여기 적힌 것만 공주님 Colab/노트북에서 돌리면 됩니다.**

---

## ✅ 끝난 것 — 재도킹 검증 (2026-12-14)

| 항목 | 결과 |
| --- | --- |
| 최상위 포즈 RMSD | **1.25 Å** (기준 < 2 Å) → **통과** |
| 최상위 포즈 affinity | −13.48 kcal/mol |
| 포켓 중심 / 박스 | (−9.294, 6.130, 26.348) / 24 Å |

**이제 도킹 점수를 보고서에 써도 됩니다.** 포켓 설정이 맞다는 게 증명됐습니다.
기록은 `04_docking/redock_validation.json`에 있습니다.

---

## ① 4a 도킹 — **Colab 말고 공주님 노트북에서** (약 2.6시간)

Colab에서 안 하는 이유가 둘입니다. 무료 세션은 몇 시간 만에 끊기고,
공주님 계정은 **Drive 마운트가 실패**해서 중간 결과를 남길 곳이 없습니다.
노트북에서 돌리면 둘 다 해결되고, **WSL도 필요 없습니다.**

### 준비 (한 번만)

1. **Vina 윈도우 실행파일**을 받습니다
   https://github.com/ccsb-scripps/AutoDock-Vina/releases → `vina_1.2.5_win.exe` 를 `vina.exe`로 저장
2. **수용체 파일**: Colab 2절에서 만든 `receptor.pdbqt`를 내려받아 같은 폴더에 둡니다
3. 파이썬 패키지 설치

```
pip install rdkit meeko gemmi
```

4. 이 세 파일을 한 폴더에 모읍니다
   - `vina.exe`
   - `receptor.pdbqt`
   - `candidates.csv` ← `experiment/04_docking/candidates.csv` (775개)
   - `run_docking_windows.py` ← `experiment/04_docking/run_docking_windows.py`

### 실행

```
python run_docking_windows.py --vina vina.exe --receptor receptor.pdbqt --ligands candidates.csv --out poses --workers 4
```

25개마다 남은 시간이 표시됩니다. **중간에 꺼도 됩니다.** 같은 명령을 다시 치면
이미 끝난 리간드는 건너뛰고 이어서 돌아갑니다. 밤에 걸어두고 주무시면 됩니다.

끝나면 **`poses` 폴더를 통째로 `poses.zip`으로 압축**합니다.

### 양성 대조군 검증도 같이 (선택, 약 3.4시간)

같은 명령에서 `--ligands validation_set.csv --out poses_validation` 으로 한 번 더 돌리면
승인 약물 4종 + 디코이 1,000개의 도킹 점수가 나옵니다. 여기서 **EF1% 수치**가 나오는데,
보고서에 넣으면 파이프라인이 작동한다는 직접 증거가 됩니다. 시간 여유가 있으면 같은 밤에 이어서 돌리세요.

---

## ② 4b·4c — Colab에서 (약 1시간 10분)

**파일**: `experiment/04_docking/parp1_docking_colab.ipynb`

**Drive를 쓰지 않도록 고쳐 뒀습니다.** 파일은 왼쪽 파일 탭에 끌어다 놓아 올리고,
결과는 마지막 셀에서 zip으로 내려받습니다.

| 순서 | 절 | 하는 일 | GPU | 시간 |
| --- | --- | --- | --- | --- |
| 1 | 1절 두 셀 | Vina·GNINA 바이너리 설치, 폴더 생성 | 불필요 | 5분 |
| 2 | 2절 두 셀 | 수용체 준비 | 불필요 | 3분 |
| 3 | **`poses.zip` 업로드** | 왼쪽 파일 탭에 끌어다 놓기 | — | — |
| 4 | 3절 세 셀 | 포즈 재채점(Vina·Vinardo·GNINA CNN) → 상위 120개 | 불필요 | 20분 |
| 5 | **런타임을 T4 GPU로 변경** | 런타임 > 런타임 유형 변경 | — | — |
| 6 | 4절 셀 | GNINA CNN 정밀 재도킹 | **필요** | 50분 |
| 7 | 5절 셀 | 결과 zip 내려받기 | — | 1분 |

**7번을 꼭 하세요.** Drive를 안 쓰므로 세션이 끊기면 결과가 사라집니다.
중간에 한 번씩 내려받아 두시고, 끊겼으면 그 zip을 다시 올리면 이어서 돌아갑니다.

2절의 "재도킹 재검증"은 **다시 돌릴 필요 없습니다.** 이미 통과했습니다.

---

## 제가 이미 끝낸 것 (돌리실 필요 없음)

| 단계 | 결과 |
| --- | --- |
| 1단계 물성 필터 | 2,897,819 → 1,197,731 |
| 2a 가벼운 모델 3종 + 120만 개 추론 | → 26,175 |
| 2b 무거운 모델 3종 | → 2,129 |
| 3단계 ADMET (기준 보정 포함) | → **775** |
| 양성 대조군 검증 (2단계) | 승인 약물 4종 상위 0.004~0.037% (LightGBM 기준) — 통과 |
| 수용체 준비·도킹 박스 | 확정, 재도킹 1.25 Å 통과 |
| 보고서용 그림 | 9종 |

---

## 막히면

| 증상 | 해결 |
| --- | --- |
| Colab에서 `pip install vina` 실패 | 정상입니다. Colab이 Python 3.13이라 안 됩니다. 노트북은 정적 바이너리를 받도록 고쳐 뒀습니다 |
| Drive 마운트 "credential propagation was unsuccessful" | Drive를 안 쓰도록 고쳤습니다. 파일 탭으로 올리고 zip으로 내려받으세요 |
| `gnina: command not found` | 1절 설치 셀을 다시 돌리세요 (세션이 끊기면 사라집니다) |
| GPU가 배정 안 됨 | 4c만 미루고 4b까지는 그대로 됩니다 (GPU 불필요) |
| 노트북 도킹이 너무 느림 | `--workers`를 6으로 올려보세요. 발열로 느려지면 4로 되돌리세요 |
