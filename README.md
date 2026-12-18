# 군 관계식 Frobenius 안정성: 추가 정리 5e–5g (RMS 인증서)

*(AI 보조 작업 노트, 동료 심사 전)*

`group-relation-stability`(본문 논문 저장소)의 후속 노트 모음이다. 본문의 정리 1(보정 구성)을 **최악 쌍 결함 δ=max** 대신 **평균제곱(RMS) 결함**으로 다시 쓰고, 군별 **대표 단어 인증서**(c(g,h) = 관계자 켤레 개수)로 상수와 반지름을 줄인 과정을 기록한다.

**작성일:** 2026-12-18 · **저자:** Park JuHyeok ([ORCID 0009-0003-7180-273X](https://orcid.org/0009-0003-7180-273X))

## 요약

| 절 | 내용 | 상태 |
|---|---|---|
| 5e | Theorem 1‴ (RMS 버전): `‖u(g)−π(g)‖_F ≤ δ₁(g)+Φ(η)`, η=√2·δ̄<1/2. S₃ 인증서: 생성원 상수 √2, 반지름 0.2701 | 증명 [A] (독립 검산 전), 수치 [N] |
| 5f | 같은 정리를 C₂×C₂, D₄에 적용. 군별 인증서 표. 반지름 0.385 / 0.207, ε=0.1에서 bound/ε = 1.45 / 2.72 | 인증서 [A 인증], 점검 [N] |
| 5g | 1차 상수를 평균 켤레 개수 λ_g로 바꾼 bound (Theorem 1⁗). 반지름 0.569 / 0.410 / 0.320 (C₂×C₂ / S₃ / D₄) | **증명 없음 [Open]**, 인증서 수치 [A 인증] |

## 읽기 전에: 증명 상태

| 태그 | 의미 |
|---|---|
| **[A]** | 문서에 해석적 증명이 적혀 있음. 기계 검증이나 독립 검산은 받지 않음 |
| **[A 인증]** | 대표 단어의 항등식 w_g w_h w_{gh}⁻¹를 관계자 켤레 곱으로 명시적으로 복원하고 자유 약분으로 재확인한 것 (`code/`) |
| **[N]** | 부동소수점 수치 실험. 적대적 탐색값은 특정 π까지의 거리이므로 참 거리의 **상계**이다 |
| **[Open]** | 미확립 |

**주의 (5g).** Theorem 1⁗의 부등식은 **증명이 이 저장소에 없다.** `docs/progress_addendum_5g_ko.md`의 수치는 이 공식에 인증서 값을 넣은 계산이며 증명 검산이 아니다. 따라서 5g의 개선된 상수·반지름은 "가정 하의 값"으로 읽어야 하고, 증명 가능한 결과는 5e/5f(Theorem 1‴)까지이다.

## 재현 확인

모든 스크립트를 Python 3.12.3, NumPy 2.5.4, SciPy 1.18.1에서 각각 같은 명령줄로 실행했고 종료 코드는 모두 0이다. 로그는 `logs/`에 있다. 인증서 탐색(`rms_cert_*`, `s3_rms_certificate`)은 약 1.5분이고, 수치 검증·적대적 탐색은 합쳐 약 5분이다. `run_all.sh` 자체는 처음부터 끝까지 한 번에 실행하지 **않았다**(인증서 부분만 한 번에 실행했고, 나머지는 개별 실행). 문서의 수치와 로그를 수동으로 대조한 결과:

| 항목 | 문서 값 | 로그 |
|---|---|---|
| 5e S3 인증서 a_a, a_b, b | 1.354, 1.414, 1.3091 | 일치 |
| 5f 인증서 (C₂×C₂ / S₃ / D₄) a_gen, b, 반지름 | 1.2247/0.9186/0.3849, 1.3540/1.2914/0.2738, 1.6583/1.7043/0.2074 | 일치 |
| 5g λ_gen, 반지름 | 1.000/0.5685, 1.000/0.4099, 1.250/0.3198 | 일치 |
| 5e.5 S3 적대적 탐색 (ε=0.05, 0.2) | 0.668, 0.674 | 0.6683, 0.6740 |
| 5f.5 위반 수 | 세 군 모두 0건 | 0건 |
| 5f.5 적대적 탐색 (ε=0.05, 0.15) | C₂×C₂ d=2 0.707, D₄ 0.746/0.759, S₃ 0.766/0.772 | 0.7071/0.7073, 0.7460/0.7594, 0.7661/0.7721 |

무작위·적대적 탐색은 시드가 고정되어 있고 SciPy 최적화기에 의존하므로 끝자리는 버전에 따라 다를 수 있다. 표는 수동 대조이며 자동 비교 스크립트는 없다.

**한계.** `check_*` 스크립트는 5e/5f의 정리(Theorem 1‴) 사슬만 점검한다. 5g.3의 사후 λ̂_g 점검(400회 섭동, 위반 0건)을 하는 스크립트는 자료에 없어서 재현되지 않았다. 5g의 bound 자체도 증명이 없다.

**업로드본 수정 1건.** 업로드된 `check_theorem1_v2.py`는 반환 dict에 `pi`가 없어서 `check_s3_rms_theorem.py`와 `check_rms_general.py`가 `KeyError: 'pi'`로 멈췄다. 5e 문서가 "(수정) 반환값에 π 추가"라고 적은 변경에 해당하므로, `chain()`의 반환값에 `pi=pi` 한 항목만 추가했다(74행). 다른 로직은 바꾸지 않았다.

## 저장소 구성

```
docs/progress_addendum_5e_ko.md   5e: RMS 정리(Theorem 1‴), S3 인증서
docs/progress_addendum_5f_ko.md   5f: C2xC2, D4 인증서, 세 군 비교
docs/progress_addendum_5g_ko.md   5g: λ_g bound(Theorem 1⁗), 인증서 재탐색
code/rms_cert_general.py          2생성원 군(S3, C2xC2, D4)의 RMS 인증서 탐색 (5f)
code/rms_cert_v2.py               λ_g bound, 반지름 이분법, 재탐색 (5g). rms_cert_general.py를 import
code/s3_rms_certificate.py        S3 RMS 대표 탐색, 36개 항등식 복원 (5e)
code/check_theorem1_v2.py         정리 사슬 수치 검증 모듈 (chain 함수, pi 반환 추가). 단독 실행 가능
code/check_s3_rms_theorem.py      S3 RMS 정리 검증 + 적대적 탐색 (5e.5)
code/check_rms_general.py         세 군 정리 사슬 검증 + 적대적 탐색 (5f.5, 5g.3 일부)
logs/                             실행 로그와 환경
run_all.sh                        위 스크립트 전체 재실행
requirements.txt                  numpy, scipy
CHECKSUMS.sha256                  문서와 코드의 SHA-256
```

## 포함되지 않은 파일

- 5g.3의 사후 λ̂_g 수치 점검(랜덤·랭크-1 섭동 400회)을 하는 스크립트
- 본문(5d 이전, `check_theorem1_chain.py` 등)은 `group-relation-stability` 저장소에 있고 여기에는 없다. 문서 속 "5d", "원문 §6" 등은 그쪽을 가리킨다.

## 재현

```bash
pip install -r requirements.txt
bash run_all.sh          # 로그는 logs/에 저장
# 하나씩
cd code
python3 rms_cert_general.py D4 4   # 인자 4: 켤레 최대 개수
python3 rms_cert_v2.py S3          # S3 | C2xC2 | D4
python3 check_rms_general.py D4 8  # 인자 8: 적대적 재시작 수 (약 1분)
```

## 남은 과제 (문서에서 발췌)

- 5g bound의 증명 검산 (연산자 수준 평균과 (1−x)^{-1/2} 인자의 출처)
- 5d.3, 5e.2 증명의 독립 검산
- C₂×C₂, D₄의 참 국소 상수(하계) 계산
- 관계자별 가중 인증서, 부호 상쇄 인증서, 반지름 η<1/2 한계의 sinΘ형 확장

## AI 보조 명시

이 노트는 Claude(Anthropic)의 상당한 도움으로 작성되었다(유도, 수치 실험, 코드). **동료 심사를 받지 않았으므로** 증명과 수치를 직접 재확인하기 바란다.

## 라이선스

- **코드** (`code/`): MIT — [`LICENSE`](LICENSE)
- **문서** (`docs/`): CC BY 4.0 — https://creativecommons.org/licenses/by/4.0/ (저자 Park JuHyeok 표기 시 공유·변경 가능)

## 무결성

```bash
sha256sum -c CHECKSUMS.sha256
```
