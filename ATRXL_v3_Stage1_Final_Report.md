# A-TRXL Calculator v3.0.0 Stage 1 검증 보고서

**Stage 1 Final Gate · PARTIAL PASS**

Inverse core와 원본 Phase 3 벤치마크를 검증했다. v2.0.4 회귀 테스트의 외부
Phase 2 참조 153건 및 비공개 Gaussian 입력 3건은 원본 파일을 확보해야 실행할 수 있다.

| 항목 | 결과 |
| --- | --- |
| 개발 브랜치 | `atrxl-calculator-v3.0.0` |
| v2.0.4 기준 커밋 | `0395ee641f734976587e98e572d6d9088599c228` |
| 검수 전 개발 브랜치 | `5eb19e63691e4c6051dc927724f46af7f150fe90` |
| 구현 커밋 | `dc482b17f94001c7b18ecb607df712f84535e744` |
| v2.0.4 회귀 | 870 수집, 714 통과, 0 실패, 156 건너뜀 |
| Stage 1 전체 회귀 | 896 수집, 740 통과, 0 실패, 156 건너뜀 |
| Stage 1 inverse 테스트 | 26 통과, 원본 Phase 3 비교 포함 |
| 기존 Streamlit | `/_stcore/health` 응답 `ok`, `/` HTTP 200 |
| 기존 Phase 1 입력 | 저장소의 `SHA256SUMS.txt` 검증 성공 |

Linux x86-64에서 Python 3.12.14, NumPy 2.5.4, SciPy 1.18.1, Pandas 3.1.1,
xarray 2026.9.0, XrayDB 4.5.8, Streamlit 1.67.0, mpmath 1.4.1, pytest 9.2.0을
사용했다. 기존 의존성 설정을 그대로 사용했으며 `pip check`에서 오류가 없었다.
Windows 실행은 미검증이다.

## 계산 방법

- 관측 입력은 기존 `DifferenceResult`, 분자 워크스페이스의 evaluated rows, 명시적
  keV/eV와 source를 가진 CSV, 또는 별도로 생성한 synthetic 관측값을 지원한다.
  물리적인 q와 source/원소별 에너지 범위를 확인한다. q=0은 진단용으로 보관한다.
- 단일 원자와 group의 Cartesian 이동, 고정 reference 축의 bond 및 nonbonded stretch,
  사용자 지정 변위 벡터를 지원한다. 모든 pair 거리는 같은 Cartesian geometry에서
  계산한다. 각 파라미터의 초기값, 경계, scale, fixed/free, 원자 인덱스를 기록한다.
- 기존 Debye 엔진의 두 reference 강도를 캐시한다. 각 target의 두 강도를 평가해
  near-minus-far 네 강도 차를 구한다. 단일 에너지에서는 한 개 on/off 차를 구한다.
  binary intensity mixture의 결과인 p 곱을 적용한다. 원자 좌표에는 p를 적용하지 않는다.
- 후보 탐색은 RMS 기준 순위, 동률, 자유 p의 [0, 1] 해를 반환한다. 연속 최적화는 bounds와
  analytic Jacobian을 사용하는 SciPy TRF이며, 정해진 seed의 multi-start 결과를 모두 기록한다.
  알려진 p는 별도 계약에서 받았다. 모든 fitting을 마치고 나서 구조 정답을 읽어 채점했다.
- Jacobian에 모드별 scale을 적용하고 √Nq로 나눠 SVD를 계산했다. 랭크, 조건수, 최소 민감도
  방향, null-space, column cosine 및 tolerance 변화에 따른 랭크를 반환한다.
  Optimizer 수렴, 무신호 판정, 국소 랭크는 별도 필드다. 후보의 단위 p 응답 RMS가
  수치 임계값 1e−12 e² 이하일 경우 p를 식별할 수 없다고 기록한다.

## 원본 Phase 3 검증

제공된 Phase 3 Final Gate ZIP의 Step 3.1–3.4 보고서와 Step 3.2 canonical 보고서를
검토했다. Step 3.4 ZIP의 원본 데이터와 체크섬을 확인했다. 새 검증 러너가 원본 XYZ,
Cartesian registry, native factor NetCDF, mp65 관측값과 동결 SVD를 읽었다. 원본 factor
NetCDF SHA-256은 `c31596a60aaa9a985fa6895708a062eb65ea6c21a77374bd136323afd5577235`였다.

A, B, C에 대해 원본 0.20–6.00 Å⁻¹, 0.02 Å⁻¹ 간격의 291점, 13.450−12.000 keV,
native XrayDB/Chantler realistic geometry 시나리오를 사용했다.
구조 scale은 0.1 Å, p scale은 1이었다. 독립 ordered-complex Debye 이중합과
명시적 intensity mixture를 계산하고, 그 구현의 5점 수치 미분으로 Jacobian을 대조했다.

| 판정 항목 | 실제 결과 |
| --- | ---: |
| Step 3.3 known-p 구조 복원 | 10/10 |
| 무신호 대조 분류 | 4/4 |
| 별도 free-p 복원 | 정보가 있는 4/4, 무신호 1건 별도 분류 |
| 동결 Model C XYZ 후보 라이브러리 | 고정·자유 p에서 모두 `C_VAR_BrC_LOCAL_v1` 1위 |
| Step 3.4 known-p 전체 랭크 | 13/14 |
| Step 3.4 free-p 전체 랭크 | 10/14 |
| C composite p=1 조건수 | 119.0196349123 |
| 동결 Jacobian/SVD 대조 | 56/56, 랭크 및 tolerance 민감도 일치 |

| 최대 차이 | 실제 결과 |
| --- | ---: |
| known-p 복원 변위 오차 | 2.87 × 10⁻¹⁴ Å |
| known-p 상대 L2 잔차 | 1.47 × 10⁻¹³ |
| free-p 복원 최대 변위 오차와 p 오차 | 2.97 × 10⁻⁹ Å 및 3.02 × 10⁻⁸ |
| known-p RMS 잔차 | 3.30 × 10⁻¹⁴ e² |
| 앱 표준 강도 누산과 동결 mp65 관측값 | 1.40 × 10⁻¹³ e² |
| 원본 canonical Float64 재계산과 mp65 관측값 | 2.24 × 10⁻¹² e² |
| 독립 ordered-complex 계산과 앱 예측 | 1.53 × 10⁻¹³ e² |
| 독립 5점 차분과 analytic 구조 Jacobian | 4.32 × 10⁻⁹ e²/Å |
| 동결 raw Jacobian | 3.17 × 10⁻¹³, 각 열의 본래 단위 |
| SVD 특이값 | 1.78 × 10⁻¹⁴ e², RMS 및 파라미터 scale 적용 |

표준 계산의 차이는 각각 큰 on/off 강도를 구한 후 빼는 소거 과정과 커널 및 factor 합산의
반올림 크기를 반영한다. 이 Linux 환경의 표준 Debye 누산은 `longdouble`을 사용하고
피팅 관측값과 파라미터는 binary64다. 작은 잔차와 국소 전체 랭크에서 전역 유일성이나
실험 불확실성을 추론할 수 없다.

## 실행 기록

```sh
ATRXL_TEST_DATA=/workspace/work/atrxl-testdata python -m pytest -q -ra --ignore=tests/test_inverse_stage1.py
ATRXL_TEST_DATA=/workspace/work/atrxl-testdata ATRXL_PHASE3_STEP34_DIR="/path/to/Step 3.4" python -m pytest -q -ra
ATRXL_PHASE3_STEP34_DIR="/path/to/Step 3.4" python -m pytest -q -ra tests/test_inverse_stage1.py
PYTHONPATH=src python scripts/validate_inverse_stage1.py "/path/to/Step 3.4" --output benchmark.json
sha256sum --quiet -c SHA256SUMS.txt
python -m pip check
python -m streamlit run app.py --server.address 0.0.0.0 --server.port 8510 --server.headless true --browser.gatherUsageStats false
curl --fail http://127.0.0.1:8510/_stcore/health
curl --fail http://127.0.0.1:8510/
```

[기준 회귀 로그](results/v3-stage1/baseline.txt) · [최종 회귀 로그](results/v3-stage1/pytest.txt) · [inverse 테스트 로그](results/v3-stage1/inverse-pytest.txt) · [동결 벤치마크 실행 로그](results/v3-stage1/frozen-benchmark.txt) · [수치 결과 JSON](results/v3-stage1/frozen-benchmark.json)

## 성능과 남은 범위

동일한 291점과 native XrayDB를 사용해 직선상의 Br/C 테스트 구조를 비교했다. 후보 변위는
−0.19~+0.19 Å 균등 간격이었다. 4원자 200개는 0.49초, 20원자 200개는 3.99초,
80원자 30개는 7.99초에 평가했다. 80원자의 자유 p Jacobian 5회는 1회 평균 0.26초였다.
이 값은 해당 환경에서의 단일 실행 시간이다. 조절 가능한 기본 작업 예산은 평가당
2백만 atom²×q, 후보 집합당 1억 atom²×q×frame이다. 실제 피팅 시간은 모드, 초기값,
최적화 횟수에도 좌우된다. [성능 측정 JSON](results/v3-stage1/performance.json)

남은 Stage 1 검증에는 원본 `ATRXL_Phase2_Precision_Refinement` 자료가 필요하다.
기존 테스트가 사용하는 파일은 `SHA256SUMS.txt`와 그 매니페스트의 원본 파일들,
특히 `results/tables/high_precision_four_intensity_closure.nc`,
`data/reference/step22_forward_intensity.nc`,
`data/reference/step12_native_xraydb_4_5_8.nc`,
`data/geometries/synthetic_structures_with_variants.xyz`다.
비공개 Gaussian 원본 `opt.out`, `scan.out`, `irc.out`도 필요하다.
Phase 3 벤치마크의 자료는 두 첨부에 있었다.

구현 범위는 선형 Cartesian 모드와 geometry-only single-observable inverse core다.
내부 각·비틀림·회전 파라미터, 다중 에너지 비교, 경쟁 모델 및 electronic-state mismatch,
실험 잡음·공분산 분석과 신규 GUI는 후속 범위다.

## 변경 파일

- `src/atrxl/inverse.py` · 관측, 파라미터화, 예측, 후보 탐색, 연속 피팅, Jacobian/SVD
- `tests/test_inverse_stage1.py` · 예비 테스트 보존 및 단위·통합 검증 추가
- `scripts/validate_inverse_stage1.py` · 고정 참조 재현과 독립 수치 검증
- `README.md`, `docs/Inverse_Stage1_API.md` · API와 Stage 2 연동 방법
- `ATRXL_v3_Stage1_Final_Report.md`, `results/v3-stage1/` · 보고서, 실행 로그, 결과 JSON
