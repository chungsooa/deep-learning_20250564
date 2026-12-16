src = open('fixed3.md', encoding='utf-8').read()
def rep(old, new, count=1):
    global src
    n = src.count(old); assert n == count, (old[:50], n)
    src = src.replace(old, new)

# LE 재계산: (−Vina) ÷ 중원자 수
rep("LE 평균 0.524(최대 0.748).", "LE 평균 0.383(최대 0.547).")
rep("상위 120개 LE 평균 0.558 > 전체 0.524.", "상위 120개 LE 평균 0.409 > 전체 0.383.")
rep("| 리간드 효율(LE) 정의 | 1.366 × (−Vina 점수) ÷ 중원자 수 |",
    "| 리간드 효율(LE) 정의 | (−Vina 점수) ÷ 중원자 수 |")
rep("| 4a LE 평균 | 0.524 (최대 0.748) |", "| 4a LE 평균 | 0.383 (최대 0.547) |")
rep("| 4b 상위 120개 LE 평균 | 0.558 |", "| 4b 상위 120개 LE 평균 | 0.409 |")
rep("| 4b 1위 | CHEMBL5397203 (Vina −14.43, Vinardo −11.88, LE 0.563, 예측 pChEMBL 8.63) |",
    "| 4b 1위 | CHEMBL5397203 (Vina −14.43, Vinardo −11.88, LE 0.412, 예측 pChEMBL 8.63) |")
rep("4b 상위 120개의 리간드 효율 평균은 0.558로 전체 775개의 0.524보다 높다.",
    "4b 상위 120개의 리간드 효율 평균은 0.409로 전체 775개의 0.383보다 높다.")
rep("Vina −14.43, Vinardo −11.88, 리간드 효율 0.563, 예측 pChEMBL 8.63이다(표 7).",
    "Vina −14.43, Vinardo −11.88, 리간드 효율 0.412, 예측 pChEMBL 8.63이다(표 7).")
rep("Vina −14.24~−13.34, LE 0.52~0.60, 예측 pChEMBL 7.48~8.38, SA 2.56~3.71, 학습셋 유사도 0.442~0.771.",
    "Vina −14.24~−13.34, LE 0.38~0.44, 예측 pChEMBL 7.48~8.38, SA 2.56~3.71, 학습셋 유사도 0.442~0.771.")
rep("8개의 Vina 점수는 −14.24~−13.34 kcal/mol, 리간드 효율은 0.52~0.60, 예측 pChEMBL은 7.48~8.38, SA score는 2.56~3.71이다.",
    "8개의 Vina 점수는 −14.24~−13.34 kcal/mol, 리간드 효율은 0.38~0.44, 예측 pChEMBL은 7.48~8.38, SA score는 2.56~3.71이다.")
rep("Vina −14.04, 리간드 효율 0.60, 예측 pChEMBL 8.03, SA 2.68, 학습셋 유사도 0.643이다.",
    "Vina −14.04, 리간드 효율 0.44, 예측 pChEMBL 8.03, SA 2.68, 학습셋 유사도 0.643이다.")
rep("1순위 CHEMBL5198673(Vina −14.04, LE 0.60, 예측 8.03, SA 2.68, 유사도 0.643)(표 8).",
    "1순위 CHEMBL5198673(Vina −14.04, LE 0.44, 예측 8.03, SA 2.68, 유사도 0.643)(표 8).")
le8 = {'CHEMBL4465805': '0.415', 'CHEMBL5633842': '0.435', 'CHEMBL5631418': '0.430',
       'CHEMBL3981049': '0.407', 'CHEMBL5198673': '0.439', 'CHEMBL4802152': '0.384',
       'CHEMBL3740114': '0.390', 'CHEMBL3742216': '0.416'}
old8 = {'CHEMBL4465805': '0.566', 'CHEMBL5633842': '0.594', 'CHEMBL5631418': '0.588',
        'CHEMBL3981049': '0.556', 'CHEMBL5198673': '0.599', 'CHEMBL4802152': '0.525',
        'CHEMBL3740114': '0.533', 'CHEMBL3742216': '0.568'}
out = []
for ln in src.split('\n'):
    if ln.startswith('| CHEMBL') and '|' in ln:
        cid = ln.split('|')[1].strip()
        if cid in le8:
            assert f'| {old8[cid]} |' in ln, ln
            ln = ln.replace(f'| {old8[cid]} |', f'| {le8[cid]} |')
    out.append(ln)
src = '\n'.join(out)

# GNINA 탈락 사유 통일
rep("GPU가 없다는 제약이 GNINA를 탈락시켰고, 4b 재채점을 Vina·Vinardo 2종으로 바꿨다(표 4).",
    "무료 Colab이 CUDA 13으로 올라가 GNINA 1.3이 요구하는 libnvToolsExt.so.1이 사라진 것이 GNINA를 탈락시켰고, 4b 재채점을 Vina·Vinardo 2종으로 바꿨다(표 4).")
rep("| 4c | GNINA CNN | CNN 기반 스코어링 | 결합에너지 | PDBQT | — | 실행 불가 | Colab CUDA 13에서 libnvToolsExt.so.1 없음 |",
    "| 4c | GNINA CNN | CNN 기반 스코어링 | 결합에너지 | PDBQT | — | 실행 불가 | 무료 Colab이 CUDA 13으로 올라가 libnvToolsExt.so.1이 사라짐 |")
# 1절 URL 중복 제거: 표 1의 근거 URL 행을 빼고 한 줄 형식에만 남긴다
rep("| 근거 URL | https://www.rcsb.org/structure/7KK4 · https://www.cancer.gov/about-cancer/treatment/drugs/olaparib · https://platform.opentargets.org/target/ENSG00000143799 · https://www.uniprot.org/uniprotkb/P09874/entry |\n", "")
rep("BRCA1/2 변이 유방암·난소암 > PARP1, 단일가닥 DNA 손상 복구(BER) 핵심 효소 > 저해 > https://platform.opentargets.org/target/ENSG00000143799 · https://www.cancer.gov/about-cancer/treatment/drugs/olaparib > PDB 7KK4",
    "BRCA1/2 변이 유방암·난소암 > PARP1, 단일가닥 DNA 손상 복구(BER) 핵심 효소 > 저해 > https://platform.opentargets.org/target/ENSG00000143799 · https://www.cancer.gov/about-cancer/treatment/drugs/olaparib · https://www.rcsb.org/structure/7KK4 · https://www.uniprot.org/uniprotkb/P09874/entry > PDB 7KK4")
open('fixed4.md', 'w', encoding='utf-8').write(src)
