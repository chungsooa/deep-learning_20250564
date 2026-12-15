# PARP1 가상 스크리닝 — AI 기초 딥러닝 기말 프로젝트

ChEMBL 37 전체 화합물에서 출발해, 계산 비용이 싼 모델부터 비싼 모델 순으로 배치한
다단계 가상 스크리닝으로 PARP1 저해제 후보 8개를 골라낸 기록이다.

| 항목 | 값 |
| --- | --- |
| 타겟 질환 | BRCA1/2 변이 유방암·난소암 (상동재조합 복구 결손) |
| 타겟 단백질 | PARP1 촉매 도메인 — UniProt [P09874](https://www.uniprot.org/uniprotkb/P09874/entry) · ChEMBL CHEMBL3105 |
| 도킹 구조 | PDB [7KK4](https://www.rcsb.org/structure/7KK4) — X-ray 1.96 Å, 사람, wild type, 올라파립 공결정 |
| 조절 방향 | 저해 |
| 입력 라이브러리 | ChEMBL 37, 2,897,819개 |
| 최종 후보 | 8개 (1순위 CHEMBL5198673) |
| 양성 대조군 | FDA 승인 PARP 저해제 4종 (올라파립·니라파립·루카파립·탈라조파립), 학습에서 전부 제외 |

## 폴더 구성

| 폴더 | 내용 |
| --- | --- |
| `experiment/` | 계산 결과, 그림 16종, 실행 스크립트. 보고서의 모든 수치가 여기서 나온다 |
| `skill/` | 보고서 작성 지침 (Solar Pro 4가 읽는다) |
| `report/` | 최종 보고서 (docx/pdf, 본문 11pt, 최대 20장) |

읽는 순서를 하나만 고른다면 [`experiment/manifest.md`](experiment/manifest.md)다. 단계별 파일과 핵심 수치가 전부 거기에 있다.
모델별 실측 계산 시간은 [`experiment/model_timing.md`](experiment/model_timing.md)에 따로 정리했다.

## 후보 깔때기

| 단계 | 방법 | 통과 수 |
| --- | --- | ---: |
| 입력 | ChEMBL 37 | 2,897,819 |
| 1a | Lipinski · Veber · PAINS | 1,806,700 |
| 1b | 회전결합 · Brenk · 허용 원소 | 1,197,731 |
| 2a | QSAR 3종 합의 (LightGBM · RandomForest · Tanimoto k-NN) | 26,175 |
| 2b | QSAR 6종 합의 (+ SVM · Chemprop D-MPNN · ChemBERTa-2) | 2,129 |
| 3 | ADMET-AI 41개 엔드포인트 + 용해도 모델 2종 | 775 |
| 4a·4b | AutoDock Vina 도킹 → Vinardo 재채점 | 120 |
| 6 | Butina 골격 군집화 · 합성 접근성 · 신규성 | **8** |

단계 순서는 취향이 아니라 강제다. 1b 규칙 필터는 분자당 0.12 ms, 4a 도킹은 분자당 7.8초로
**약 65,000배** 차이가 난다. 290만 개를 전부 도킹하면 단순 계산으로 수백 년이 걸린다.

## 파이프라인이 작동한다는 증거

- **양성 대조군**: 학습에서 제외한 승인 약물 4종이 120만 개 중 QSAR 상위 0.004~0.037% (LightGBM 기준, 분모 1,197,731개)에 들어온다 (`figures/fig07`).
- **잘못된 타겟 대조**: 같은 라이브러리에 BACE1용 모델을 쓰면 같은 4종이 상위 26~73%로 흩어진다 (`figures/fig06`).
- **재도킹 검증**: 7KK4의 올라파립을 다시 도킹해 RMSD 1.25 Å (`04_docking/redock_validation.json`).
- **검증셋 도킹**: 활성 4개 + 디코이 1,000개로 도킹 단독 ROC-AUC 0.736 (`figures/fig11`).

## 보고서에 반드시 함께 적는 한계

1. 학습에 쓴 PARP1 활성 4,567개가 라이브러리에 섞여 있어 단계별 농축(약 230배)은 **암기에 의한 과대평가를 포함**한다. 편향 없는 증거는 학습 제외 승인약물 4종과 도킹 검증 쪽이다.
2. Vina 점수가 중원자 수와 상관 −0.69라서 큰 분자가 유리하다. 리간드 효율을 함께 산출해 점검했다.
3. 4b의 Vina와 Vinardo는 같은 계열이라 합의의 독립성이 원래 설계보다 약하다. GNINA CNN은 무료 Colab의 CUDA 버전 문제로 끝내 실행하지 못했다.
4. 용해도 모델 3종이 서로 맞지 않는다 (ADMET-AI vs MPNN 상관 0.55). 기준점으로 삼을 승인약물이 없어 가장 약한 필터다.
5. 최종 8개는 전부 프탈라지논 머리를 공유한다. 골격이 다양한 것이 아니라 공통 파마코포어를 유지하고 곁가지가 다르다.

## 재현 순서

Python 3.11 + RDKit. 1·2·3·6단계는 CPU 4코어로 돌아가고, 4단계 도킹만 별도 환경이 필요하다.

```bash
# 1단계 — 물리화학적 성질 필터 (약 3.7분 / 180만 개)
python experiment/scripts/step1b_filter.py

# 2a단계 — 학습셋 구성 → QSAR 3종 교차검증 → 120만 개 추론 (약 28분)
python experiment/scripts/fetch_chembl_activities.py
python experiment/scripts/build_trainset.py
python experiment/scripts/train_qsar.py
python experiment/scripts/score_library.py

# 2b단계 — 모델 3종 추가 후 6종 합의
python experiment/scripts/train_svm.py          # 64초
python experiment/scripts/run_chemprop_cv.py    # 약 17.5분
python experiment/scripts/train_chemberta.py    # 40.7분
python experiment/scripts/stage2b_consensus.py

# 3단계 — ADMET + 용해도
python experiment/scripts/run_admet.py
python experiment/scripts/esol_models.py

# 4단계 — 도킹. experiment/RUN_GUIDE.md를 따른다
#   4a 포즈 생성: run_docking_windows.py (Windows + AutoDock Vina, 약 101분)
#   4b 재채점:    parp1_docking_colab.ipynb (Colab, 약 20분)
python experiment/scripts/parse_poses.py
python experiment/scripts/build_4a_table.py
python experiment/scripts/build_4b_table.py

# 6단계 — 최종 후보 선정
python experiment/scripts/stage6_select.py

# 그림 전체
python experiment/scripts/make_figures.py
```

4단계는 외부 실행 환경(Windows의 AutoDock Vina, Colab)이 필요하다. 절차와 환경별 함정은
[`experiment/RUN_GUIDE.md`](experiment/RUN_GUIDE.md)에 한 곳에만 적어 두었다.

### 저장소에 넣지 않은 중간 산출물

용량 때문에 뺀 파일이 세 개 있다. 위 스크립트를 순서대로 돌리면 다시 만들어진다.

| 파일 | 크기 | 다시 만드는 법 |
| --- | ---: | --- |
| `experiment/01_physchem/step1b_passed.csv` | 128 MB | `step1b_filter.py` |
| `experiment/02_qsar/library_scores.csv` | 49 MB | `score_library.py` |
| `experiment/02_qsar/library_scores_arrays.npz` | 13 MB | `score_library.py` |

각 단계의 통계와 통과 목록(`*_stats.json`, `stage*_passed.csv`)은 전부 들어 있으므로,
보고서의 수치는 위 세 파일 없이도 그대로 확인할 수 있다.

## 보고서 재작성

보고서는 Solar Pro 4가 `skill/virtual-screening-report/`를 읽고 작성한다.
문체가 어색하면 보고서 글을 직접 고치지 말고 `SKILL.md` 또는 `references/style.md`의
프롬프트를 고친 뒤 새 세션에서 다시 생성한다.

| 파일 | 역할 |
| --- | --- |
| `skill/virtual-screening-report/SKILL.md` | 작업 순서, 절대 규칙, 자가 점검 |
| `references/outline.md` | 절 구성, 절별 글자 수 상한, 근거 URL 표 |
| `references/figures.md` | 그림·표 번호, 경로, 캡션, 읽어낼 수치 |
| `references/style.md` | 말투 한 벌, 금지 표현, 표기 고정 |
