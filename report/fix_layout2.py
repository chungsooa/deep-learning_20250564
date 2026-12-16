import sys
src = open('fixed.md', encoding='utf-8').read()
def rep(old, new, count=1):
    global src
    n = src.count(old); assert n == count, (old[:40], n)
    src = src.replace(old, new)

# 1. 개인·환경 표현 제거
rep("| 7단계 생성 | 컨테이너에서 REINVENT 4 강화학습 | 공주 님 컴퓨터 CPU에서 실행 + prior 샘플링·GA 대조 실험 | 컨테이너는 실행 환경 설치가 권한에 막힘 |",
    "| 7단계 생성 | 4코어 CPU 서버에서 REINVENT 4 강화학습 | 로컬 노트북 CPU에서 실행 + prior 샘플링·GA 대조 실험 | 4코어 CPU 서버는 실행 환경 설치가 권한에 막힘 |")
rep("하드웨어는 노트북(Intel Core Ultra 5 226V 8코어, RAM 16 GB, NVIDIA GPU 없음), 컨테이너 4코어, Colab 무료 T4다.",
    "하드웨어는 노트북(Intel Core Ultra 5 226V 8코어, RAM 16 GB, NVIDIA GPU 없음), 4코어 CPU 서버, Colab 무료 T4다.")

# 2. 표 3에 측정 환경 열 (출처: experiment/model_timing.md)
t3_old = src[src.index("| 단계 | 모델·도구 | 입력 수 | 실측 시간 | 처리 속도 |"):src.index("그림 16 위치")]
env = {"1b": "4코어 CPU 서버", "2a": "4코어 CPU 서버", "2b": "4코어 CPU 서버", "3": "4코어 CPU 서버",
       "4a": "노트북 8코어 CPU", "4-검증": "노트북 8코어 CPU", "4b": "Colab 무료(CPU)"}
out = []
for ln in t3_old.strip().split('\n'):
    cells = ln.strip().strip('|').split('|')
    key = cells[0].strip()
    if key == '단계': cells.append(' 측정 환경 ')
    elif key.startswith('-'): cells.append(' --- ')
    else: cells.append(' ' + env[key] + ' ')
    out.append('|' + '|'.join(cells) + '|')
src = src.replace(t3_old, '\n'.join(out) + '\n\n')

# 3. 학습셋 구성 수치 정정 (02_qsar/trainset.csv 재계산: 활성 2,825 + 비활성 1,742 = 4,567)
rep("활성 기준은 pChEMBL ≥ 7이며, 활성 2,829개와 비활성 1,742개로 총 4,567개다.",
    "활성 기준은 pChEMBL ≥ 7이며, 활성 2,825개와 비활성 1,742개로 총 4,567개다.")
# 4. 7-3: 4,567개는 활성만이 아니라 학습셋 전체
rep("7-3. 알려진 활성 분자의 농축", "7-3. 학습에 쓴 분자의 농축")
rep("ChEMBL 라이브러리에 2a 학습에 쓴 PARP1 활성 분자 4,567개가 그대로 들어 있었다.",
    "ChEMBL 라이브러리에 2a 학습에 쓴 PARP1 분자 4,567개(활성 2,825개 + 비활성 1,742개)가 그대로 들어 있었다.")
rep("그림 14. 파이프라인이 알려진 활성 분자를 230배 농축한다.",
    "그림 14. 파이프라인이 학습에 쓴 분자를 230배 농축한다.")

# 5. 리간드 효율 정의를 표 7에 한 행으로
rep("| 4a LE 평균 | 0.524 (최대 0.748) |",
    "| 리간드 효율(LE) 정의 | 1.366 × (−Vina 점수) ÷ 중원자 수 |\n| 4a LE 평균 | 0.524 (최대 0.748) |")

# 6. 그림 21을 실제 부록으로
rep("(그림 21, 부록)", "(그림 21, 부록 A)")
src = src.rstrip('\n') + """

부록 A. PARP2 선택성 지표 (후보 순위에 쓰지 않음)

그림 21 위치
그림 21. 선택성 지표는 모델 자체는 괜찮았으나 양성 대조군 검증에서 떨어졌다.
PARP2 모델 scaffold CV는 RMSE 0.770 · ρ 0.761 · ROC-AUC 0.940이다.
선택성(예측 PARP1 − 예측 PARP2)은 올라파립 −0.01, 탈라조파립 +0.07, 루카파립 +0.90, 니라파립 +1.14다.
니라파립은 실제로 PARP1 3.8 nM · PARP2 2.1 nM이라 선택적이지 않으므로 부호가 반대다.
PARP2 학습셋 798개 중 691개(86.6%)가 PARP1 학습셋과 같은 분자여서 두 모델이 독립이 아니다.
"""
open('fixed2.md', 'w', encoding='utf-8').write(src)
