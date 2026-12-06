# A-TRXL Calculator v3.0.0 · Stage 2 검증 보고서

| 평가 범위 | 판정 |
| --- | --- |
| Stage 2 구현 | **PASS** · 다중 에너지, 경쟁 구조 모델, 모형 불일치 분석 |
| Stage 2 과학 수치 검증 | **PASS** · 동결 Step 3.5–3.7 대조 및 독립 수치 감사 |
| 전체 historical regression | **PARTIAL PASS** · 기존 원본 fixture 156개에 대한 직접 회귀는 미실행 |

기존 개발 브랜치 `atrxl-calculator-v3.0.0`의 Stage 1 기준은
`83c8e5101334eaee0d60dd88762f02d9df22b5f3`다. v2.0.4 기준은
`0395ee641f734976587e98e572d6d9088599c228`이며 Stage 2 구현 커밋은
`0308f6a6e8ecbedd6f05e48d235a404106173b58`이다.

## 공유 엔진과 기존 회귀

Stage 1의 동일한 Debye, Cartesian 모형, analytic Jacobian과 TRF 최적화를 재사용했다.
다중 에너지에서만 공동 잔차와 Jacobian을 같은 whitening 변환에 통과시킨다.
Stage 1 단일 관측 기본 설정에서는 변환이 항등이며 새 단일 관측 및 2E double-difference
일치 테스트를 통과했다. Gaussian 파서, 기존 독립 원자 factor, 고정 참조와 Streamlit
경로 및 의존성 설정은 보존했다. Stage 3 연동에 필요한 구조화 결과, JSON 변환, 진행률
callback 및 입력 예제를 추가했다. [Stage 2 API 및 연동 안내](docs/Advanced_Stage2_API.md)

| 실행 | 수집 | PASS | FAIL | SKIP |
| --- | ---: | ---: | ---: | ---: |
| Stage 1 기준 커밋 전체 | 1,057 | 901 | 0 | 156 |
| Stage 2 최종 전체 | 1,067 | 911 | 0 | 156 |
| Stage 2 신규 테스트 | 10 | 10 | 0 | 0 |

Stage 1의 원본 동결 비교를 다시 실행해 고정 p 10/10, 자유 p 4/4, 무신호 4/4,
Jacobian/SVD 56/56, 고정 p 전체 랭크 13/14와 자유 p 10/14를 확인했다. Model C
조건수는 119.0196349123이었다. 기존 Phase 2 ZIP이 필요한 153개와 과거 Gaussian
원본 3개가 양쪽 전체 실행에서 건너뛰었다. 복구한 CSV 기반 회귀, 새 Gaussian 출력 검증,
Stage 1/2 동결 검증은 모두 실행했다. [Stage 1 기준 로그](results/v3-stage2/baseline-pytest.txt) · [Stage 1 동결 재실행](results/v3-stage2/stage1-frozen-rerun.txt) · [Stage 2 전체 로그](results/v3-stage2/pytest.txt)

## 참조 자료 무결성

제공된 `Step 3.7.zip` 안에서 Step 3.5–3.7 계산 입력과 동결 수치 출력을 확보했다.
`SHA256SUMS.txt`의 120개 파일이 모두 일치했다. native XrayDB/Chantler 4.5.8
NetCDF, 구조 registry, XYZ와 mp65 관측값은 독립적으로 핀한 Stage 1 해시와 일치했다.
Step 3.5–3.7 원문 보고서 3개는 별도로 제공된 Phase 3 Final Gate 번들의 사본과 바이트가
일치했다. 제공 ZIP의 외부 SHA-256은 `6ee4142d05224bda2493f704c76c3704b57e1ccb8798be02c9a38f800f390d22`이며,
Phase 3 감사서의 원 배포 ZIP 해시 `deddad0e042aac6f1c5fd332d0fe96ea26168943ffdf755fabee5d55cfc9fe43`와
다르다. 이번 검증의 재현 단위는 제출된 ZIP 내부의 체크섬 확인 파일과 Stage 1에서 핀한
원본 자료다. Step 3.4는 앞서 확보한 별도 로컬 번들을 사용했다.

## Step 3.5 · 다중 에너지

1E, 2E, 3E, 4E, 6E를 같은 물리 q 291점에서 비교했다. 14개 구조대조 × 3개 source ×
2개 scenario의 raw ΔI/Jacobian 및 고정·자유 p 진단 **1,680건**을 동결 결과와 비교했다.
에너지원은 모두 native grid의 정확한 knot를 사용했다. q별 또는 energy-only 블록으로
A C Aᵀ를 계산했고, shared reference의 비대각 공분산을 보존했다. 중복 대비는
선형 종속성 확인 후 독립 기저에서 Cholesky whitening을 적용했다. 측정 공간에
남는 결정론적 공분산 방향은 강제 제약이 필요하므로 오류로 반환한다.

Model C composite, 고정 p, native realistic의 σmin은 아래와 같다. 모든 행에 동일한
`J S / sqrt(291)`를 적용했다. 고정 예산은 총량 1의 균등 분배다.

| 측정 에너지 | 에너지당 동일 정밀도 | 고정 총 예산 |
| --- | ---: | ---: |
| 2E | 0.0483891788731 | 0.0342163165172 |
| 3E | 0.0485688119691 | 0.0280412166646 |
| 4E | 0.0517319028358 | 0.0258659514179 |
| 6E | 0.0557506690062 | 0.0227601153140 |

원본과 에너지당 동일 정밀도 특이값 최대 절대 차이는 1.14 × 10⁻¹³, 고정 예산 σmin은
9.05 × 10⁻¹⁵였다. Whitening identity 최대 차이는 2.72 × 10⁻¹⁶이었다. 유효 신호가 있는
경우는 랭크가 일치했고, 이상적 C-only의 72건은 원본에서 최대 특이값 10⁻¹³ 미만의
반올림 잔차에 상대 랭크가 매겨졌다. Stage 2는 동일한 raw C-only 에너지 응답에 A를
먼저 적용해 정확히 상쇄하므로 해당 랭크는 0이다. 이 비교는 원본의 ideal null
허용 기준으로 별도 기록했다. 예산·공분산은 가정한 대수적 모델이다.

## Step 3.6 · 경쟁 구조 모델

Model C 7개 경우와 11개 모델 가족에서 **77개 피팅, 357개 multistart 또는 직접 평가**,
alternating-q holdout 22건을 재현했다. 동결 초기값과 TRF 종료 설정을 적용했다. 네
terminal-Br 사례에서 원소 일치 순열과 proper rotation을 계산해 합동을 확인했다.
대칭 신호의 최대 차이는 1.78 × 10⁻¹⁵ e²였다. Weak direction 6건에서 유한 변위와
유한 잔차를 확인했다. Br-source 재평가 20건과 별도 ordered Debye 피팅 곡선 대조
22건도 통과했다.

| C_COMPOSITE_P1 모델 | RMS 잔차 e² |
| --- | ---: |
| FULL_L | 2.50 × 10⁻¹⁴ |
| FULL_R | 2.49 × 10⁻¹⁴ |
| BB_CC | 0.0318516519056 |
| BC_CC | 0.0585441108207 |

동결 RMS 대비 최대 차이는 2.52 × 10⁻¹⁴ e²였다. 일부 근접해에서 표준 정밀도
평가와 최적화 경로 차이로 파라미터 최대 차이 1.36 × 10⁻⁸ Å 및 개별 예측점 최대
차이 1.59 × 10⁻⁷ e²가 있었다. 선형 모델 family 하나가 낮은 잔차를 가지는
사실만으로 구조의 유일성이나 추가 모드의 물리적 필요성을 추론할 수 없다.

## Step 3.7 · 모형 불일치

**23개 시나리오, 175개 multistart, 7개 holdout**을 재현했다. 합성 Br Gaussian/flat
보정은 excited complex factor에만 적용하여 self와 pair 항을 각각 계산했다. 네 강도
차, 추가 Cartesian in-plane 및 out-of-plane, Br-only source 교체, 독립 population
계약, 합성 additive baseline을 원본 결과와 비교했다. 독립 ordered-complex 이중합이
계산한 excited self 및 pair 최대 차이는 각각 4.21 × 10⁻¹³, 7.76 × 10⁻¹³ e²였다.
원본 truth D에 대한 최대 차이는 4.34 × 10⁻¹³ e²였다. q=0 전자항 진단 9건은
fit grid와 별도로 대조했다.

| 사례 | 최대 core-mode bias Å | 상대 잔차 |
| --- | ---: | ---: |
| C_Z_MISSING | 0.0582543318 | 0.2092007% |
| C_SOURCE_HENKE | 0.0023194898 | 0.1783634% |
| C_SOURCE_NIST | 0.0045312776 | 0.3373652% |
| B_POPULATION_ZERO_AS_100 | 0.1000000000 | 관측 및 fit 잔차 정확히 0 |

p=0 대조에서 구조 변위가 있어도 무신호로 분류했다. 위 상대 잔차와 구조 bias 비교는
선언한 1% 및 0.001 Å 서술적 컷을 사용한다. 연구 기하와 source 조건에서 해석하는
수치 민감도다. [구조화 수치 보고서](results/v3-stage2/frozen-validation.json) · [벤치마크 로그](results/v3-stage2/frozen-validation.txt)

## 실행 기록과 범위

Python 3.12.14, NumPy 2.5.4, SciPy 1.18.1, xarray 2026.9.0, XrayDB 4.5.8 및
Streamlit 1.67.0을 사용했다. `pip check`와 기존 repo SHA-256 검사도 통과했다.
Streamlit `/_stcore/health`는 `ok`, `/`는 HTTP 200이었다. Windows 실행은 미검증이다.

```sh
export ATRXL_PHASE3_STEP37_DIR="/path/to/Step 3.7"
(cd "$ATRXL_PHASE3_STEP37_DIR" && sha256sum --quiet -c SHA256SUMS.txt)
sha256sum --quiet -c SHA256SUMS.txt
python -m pip check
# 아래의 외부 경로는 각 원본 자료가 있는 로컬 경로로 설정한다.
export ATRXL_TEST_DATA=/path/to/current/testdata
export ATRXL_PHASE3_STEP34_DIR="/path/to/Step 3.4"
export ATRXL_PHASE2_MP65_CSV=/path/to/all_42048_mp65_decimal_values.csv
export ATRXL_GAUSSIAN_REPLACEMENT_DIR=/path/to/new-gaussian-outputs
python -m pytest -q -ra --tb=short       # Stage 1 기준 83c8e51에서 실행
python -m pytest -q -ra --tb=short       # Stage 2 코드에서 재실행
PYTHONPATH=src python scripts/validate_inverse_stage1.py "$ATRXL_PHASE3_STEP34_DIR" --output stage1-rerun.json
PYTHONPATH=src python -m scripts.validate_advanced_stage2 "$ATRXL_PHASE3_STEP37_DIR" --output stage2-validation.json
python -m streamlit run app.py --server.address 0.0.0.0 --server.port 8511 --server.headless true --browser.gatherUsageStats false
curl -fsS http://127.0.0.1:8511/_stcore/health
curl -fsS http://127.0.0.1:8511/
```

이번 환경에서 동결 대조는 Step 3.5부터 각각 56.7초, 16.6초, 14.8초였다.
공동 분석은 에너지별 factor와 reference 강도를 캐시하고, 에너지 covariance 블록만 저장한다.

임의 cross-q 공분산과 측정 공간의 정확한 제약을 가진 optimizer는 후속 확장 범위다.
모형 불일치 분석은 가상 f′/f″ 보정으로 만든 관측을 선언된 population과
geometry-only 역모형으로 평가한다. 실험 SNR이나 실험 불확실성의 해석은 계산 범위 밖이다.

변경 범위는 `inverse.py`의 공유 optimizer와 q subset,
`multi_energy.py`, `competing_models.py`, `model_mismatch.py`, `stage2_export.py`,
독립 검증 러너 `scripts/validate_advanced_stage2.py`, `tests/test_advanced_stage2.py`,
API 안내 및 이 보고서와 집계 로그다.
