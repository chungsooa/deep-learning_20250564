import sys
src = open(sys.argv[1], encoding='utf-8').read()
def rep(old, new, count=1):
    global src
    n = src.count(old)
    assert n == count, (old, n)
    src = src.replace(old, new)
# 1) 그림 8 블록을 표 2 뒤로 이동
fig8 = "그림 8 위치\n그림 8. 가장 무거운 딥러닝 모델 두 개가 꼴찌다.\n학습 라벨이 4,567개뿐이라 그래프 신경망과 트랜스포머가 단순 모델을 이기지 못했고, ChemBERTa-2는 CPU 8에폭 제약도 겹쳤다.\n\n"
rep(fig8, "")
anchor = "| 4c | GNINA CNN | CNN 기반 스코어링 | 결합에너지 | PDBQT | — | 실행 불가 | Colab CUDA 13에서 libnvToolsExt.so.1 없음 |\n\n"
rep(anchor, anchor + fig8)
# 2) 그림 6+7 나란히
rep("그림 6+7 위치\n그림 6.", "그림 6 위치\n그림 6.")
# 3) 잘못된 상호참조 괄호 삭제
rep("탈라조파립 29.3%(표 4).", "탈라조파립 29.3%.")
rep("99.9백분위 8.02(표 4).", "99.9백분위 8.02.")
rep("Murcko 골격 2,050종이다(표 5 학습셋 구성을 뒷받침하는 근거).", "Murcko 골격 2,050종이다.")
rep("양쪽이 합의한 2,129개를 남겼다. (그림 7)", "양쪽이 합의한 2,129개를 남겼다.")
# 4) 메타 문장 삭제
rep("표 3은 그림 16과 같은 데이터이므로 중복을 피하고 단계 대표 행만 남겼다.\n\n", "")
# 5) 표 5 정리 (값 출처: experiment/01_physchem/step1b_stats.json, manifest.md)
old5 = src[src.index("| 필터 | 기준값 | 통과 수 | 통과율 | 근거 |"):src.index("그림 2 위치")]
new5 = """| 필터 | 기준값 | 통과 수 | 통과율 | 근거 |
| --- | --- | --- | --- | --- |
| 입력 화합물 | — | 2,897,819개 | 100% | 실제 처리한 수(과제 명세 2,921,148과 다름) |
| 1a Lipinski · Veber · PAINS | HBD ≤ 5, HBA ≤ 10, logP ≤ 5, MW ≤ 500 / 회전가능결합 ≤ 10, TPSA ≤ 140 / PAINS 경보 없음 | 1,806,700개 | 62.3% | 약물유사성·경구 흡수 일반 기준, 위양성 구조 제외 |
| 1b Brenk 경보 | Brenk 경보 없음 | 603,859개 탈락 | 33.4% 탈락 | 위양성 구조 추가 배제 |
| 1b 회전가능결합 | ≤ 10 | 29,121개 탈락 | 1.6% 탈락 | Veber 보충 |
| 1b 허용 원소 | C, H, N, O, S, P, F, Cl, Br, I만 | 14,905개 탈락 | 0.8% 탈락 | 비정상 원소 제외 |
| 1b 통과 (종합) | 위 3종 모두 통과 | 1,197,731개 | 41.3% | 1a 통과분 대비 66.3% |

"""
src = src.replace(old5, new5)
open(sys.argv[2], 'w', encoding='utf-8').write(src)
