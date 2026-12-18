#!/usr/bin/env bash
# 인증서 탐색과 수치 검증 스크립트를 모두 다시 실행한다 (NumPy, SciPy 필요). 로그는 logs/에 저장된다.
# 1코어 기준 약 6분 (check_s3_rms_theorem.py 약 2.5분, check_rms_general.py D4 약 1분이 가장 김).
set -u
cd "$(dirname "$0")/code"; mkdir -p ../logs
{ date -u +%FT%TZ; python3 --version; python3 -c "import numpy,scipy;print('numpy',numpy.__version__,'scipy',scipy.__version__)"; } | tee ../logs/environment.txt
rc=0
run() { n=$(echo "$*" | tr ' .' '__'); echo "== $*"; ( time python3 "$@" ) > "../logs/$n.log" 2>&1; e=$?; echo "   exit=$e"; [ $e -ne 0 ] && rc=1; }
run rms_cert_general.py C2xC2 3   # 5f: RMS 인증서 (켤레 <=3)
run rms_cert_general.py S3 4      # 5f.3: 켤레 <=4
run rms_cert_general.py D4 4      # 5f.2: D4는 켤레 4개 필요
run rms_cert_v2.py C2xC2          # 5g: lambda_g bound와 재탐색
run rms_cert_v2.py S3
run rms_cert_v2.py D4
run s3_rms_certificate.py         # 5e.3: S3 RMS 인증서 (36개 항등식)
run check_theorem1_v2.py          # 5d/5e: 정리 사슬 수치 검증 + S3 적대적 탐색
run check_s3_rms_theorem.py       # 5e.5: S3 RMS 정리 검증 + 적대적 탐색 (약 2.5분)
run check_rms_general.py C2xC2 8  # 5f.5
run check_rms_general.py S3 8
run check_rms_general.py D4 8
[ $rc -eq 0 ] && echo "ALL RUNS FINISHED" || echo "SOME RUN FAILED"
exit $rc
