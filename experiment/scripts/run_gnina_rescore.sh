#!/usr/bin/env bash
# 4b 통과 120개 + 승인 약물 4종의 Vina 1위 포즈를 GNINA CNN으로 재채점한다.
# 도킹을 다시 하지 않는다. 같은 포즈에 세 번째 계열(CNN) 점수만 덧붙이는 사후 검증이다.
#
# 환경: GPU 없이 CPU로 돌아간다. 리간드당 약 0.6초.
set -e

# 1) GNINA 정적 바이너리 (약 1.4GB)
curl -L -C - -o gnina https://github.com/gnina/gnina/releases/download/v1.3.1/gnina1.3.1
chmod +x gnina

# 2) CUDA 런타임 라이브러리 (GPU가 없어도 링크에 필요하다)
pip install --no-cache-dir nvidia-cuda-runtime-cu12 nvidia-cublas-cu12 nvidia-cusparse-cu12 \
                           nvidia-cufft-cu12 nvidia-curand-cu12 nvidia-cusolver-cu12 nvidia-nvjitlink-cu12

# 3) libnvToolsExt.so.1 스텁
#    CUDA 12에는 이 라이브러리가 없다. gnina가 쓰는 심볼은 프로파일링 마커 세 개뿐이라
#    비어 있는 구현으로 대체해도 채점 결과에 영향이 없다. (원래 막혔던 지점)
mkdir -p nvtxstub && cd nvtxstub
cat > stub.c <<'C'
void nvtxMarkA(const char *m) { (void)m; }
int  nvtxRangePushA(const char *m) { (void)m; return 0; }
int  nvtxRangePop(void) { return 0; }
C
cat > stub.ver <<'V'
libnvToolsExt.so.1 { global: nvtxMarkA; nvtxRangePushA; nvtxRangePop; local: *; };
V
gcc -shared -fPIC -O2 -o libnvToolsExt.so.1 stub.c \
    -Wl,--version-script=stub.ver -Wl,-soname,libnvToolsExt.so.1
cd ..
export LD_LIBRARY_PATH="$PWD/nvtxstub:$(find ~/.local -path '*nvidia*' -name lib -type d | tr '\n' ':')"

# 4) 포즈 준비와 재채점
#    Vina 출력은 MODEL 5개가 한 파일에 들어 있다. 1위 포즈만 떼고 MODEL/ENDMDL 줄과
#    널 바이트를 지워야 gnina가 읽는다. 일부 리간드의 CG0 원자 타입은 C로 바꾼다.
echo "chembl_id,vina_pose,gnina_affinity,cnnscore,cnnaffinity" > gnina_rescore.csv
cut -d, -f2 experiment/04_docking/stage4b_top120.csv | tail -n +2 > ids.txt
printf "CHEMBL521686\nCHEMBL1094636\nCHEMBL1173055\nCHEMBL3137320\n" >> ids.txt
while read -r id; do
  src="poses/$id.pdbqt"; [ -f "$src" ] || src="poses_validation/$id.pdbqt"
  awk '/^MODEL/{m++; next} /^ENDMDL/{if(m==1) exit; next} m==1{print}' "$src" \
    | tr -d '\r\000' | awk 'NF>0' | sed 's/CG0$/C  /; s/ G0$/ C /' > t.pdbqt
  v=$(grep -m1 "VINA RESULT" t.pdbqt | awk '{print $4}')
  out=$(./gnina -r receptor.pdbqt -l t.pdbqt --score_only --cnn fast --cpu 2 2>/dev/null \
        | grep -E "^Affinity|^CNNscore|^CNNaffinity" | awk '{print $2}' | paste -sd,)
  echo "$id,$v,$out" >> gnina_rescore.csv
done < ids.txt
