# A-TRXL Calculator v3.0.3 검증 보고서

기준은 v3.0.2의 `f13df5c97046670487666552871c9553dfa3557d`다. 구현은
개발 브랜치 `atrxl-calculator-v3.0.3`의 `c66b066070ccd0151166ff214ca10cfafdf08dcb`다.
판정은 **PASS**다. 필수 검증 A–I를 통과했으며 기존 역사적 fixture의 제약은 아래에 명시했다.

## 구현 및 과학적 기준

- 두 입력에서 선택한 값으로 순서 중복 없는 부분집합을 생성한다. 조합 개수와 전체 개수를
  실행 전에 표시한다. 각 조합은 현재 Structure Fitting의 기준 구조, 변위, 한계, 스케일,
  여기 분율 설정 및 결정론적 multistart를 독립적으로 사용한다.
- 1E는 해당 에너지의 ΔI를, 2E 이상은 조합의 최저 에너지를 공통 내부 기준으로 삼아
  N−1개의 차이를 피팅한다. 기존 Phase 3 GLS와 대비 공분산 CΣCᵀ를 적용한다.
  공급된 공분산은 선택된 에너지와 q의 부분행렬로 유지한다. 공급값이 없으면 기존 단위
  공분산을 수치 가중에 사용한다. 여기에는 측정 자원 배분이나 실험적 불확실성 추정이 포함되지 않는다.
- 결과에는 수렴 상태, 고정·피팅 진폭, 여기 분율, 랭크, 최소 특이값, 조건수와 잔차 지표를
  기록한다. 같은 에너지 개수에서 수렴한 전체 랭크 피팅의 최소 특이값을 직접 비교할 수 있다.
  공통 기준이 필요한 상대 정보 변화는 기본 결과에 표시하지 않는다. JSON에서 비유한 조건수는
  별도의 `Condition status`로 무한과 미정의를 구별한다.
- 기존 피팅별 작업량 제한을 적용한다. 전체 조합 실행에는 기존 inverse 배치의 atom² × q × energy
  작업량 상한을 적용하고, 초과 시 필요한 작업량과 이유를 표시한다. 피팅별 실패 및 수렴 중단은
  해당 결과를 유지하고 상태나 원인을 기록한다.
- Molecular의 2E 차분과 에너지별 강도, 고정밀 및 접근 가능 마스크의 경로를 보존했다.
  Pump-on 좌표는 Inverse 전달에서 제외된다. 에너지별 관측 CSV는 입력으로 지원하며
  Structure Fitting에서는 단일 에너지 신호를 선택할 수 있다. Raw joint fit은 연구용 백엔드에 유지했다.
- Candidate Search, TRF, 변위 모델, Collision Guard, Windows dtype 방어, Gaussian과 IRC 파서에는
  구현 변경이 없다. Phase 4 연구 범위는 유지했다.

## 검증 항목

| 항목 | 판정 | 검증 방법 및 관측 |
| --- | --- | --- |
| A. 조합 생성 | PASS | 단위 테스트에서 네 에너지의 4·6·4·1개 조합과 열 에너지의 1,023개를 확인했다. AppTest에서 여섯 에너지의 63개를 피팅하고, 에너지와 크기를 일부 선택한 경우를 확인했다. |
| B. 관측 자동 결정 | PASS | 에너지별 관측, 독립 대비 수, 각 내부 기준과 공통 q를 AppTest·CLI·브라우저 내보내기에서 확인했다. |
| C. 대비 기저 불변성 | PASS | 최저 에너지 기준, 최고 에너지 기준, 인접 차이 기저를 같은 파라미터 점에서 비교했다. 단위·제공·q 의존 공분산에서 GLS 목적함수, 랭크, 백색화 및 스케일링된 Jacobian 특이값과 조건수가 허용 오차 안에서 일치했다. |
| D. 측정 예산 제거 | PASS | 실제 브라우저에서 예산·관측량·기준 선택이 사라진 것을 확인했다. AppTest에서 모든 조합의 단위 공분산과 공유 기준의 비대각 성분을 검증했다. |
| E. 구조 모델 일치 | PASS | AppTest에서 끝점, 초기값, 범위, 고정 상태, 변위 유형, 여기 분율 및 optimizer 시작을 편집하고 요약, 내보낸 피팅 registry와 결과 무효화를 확인했다. |
| F. 첨부 CBr₄ | PASS | 최종 수렴 CBr₄와 iso-CBr₄ 구조의 12.00, 13.00, 13.40, 13.45 keV를 직접 계산해 Molecular에서 Inverse로 전달했다. 공통 q 604점에서 고정 p 및 자유 p 각각 15개 조합이 수렴했다. CSV와 JSON 내보내기를 확인했다. |
| G. 화면 단순화 | PASS | Chromium에서 비교 입력이 에너지 및 에너지 개수 두 개임을 확인했다. 읽기 전용 구조 요약, 결과 선택, 비교 CSV·JSON, 선택한 Jacobian/SVD 및 작업공간 상태를 확인했다. |
| H. Windows | PASS | Windows Server 2025 x64에서 NumPy 2.5.4와 2.5.5 모두 집중 테스트 22건을 통과했다. 각 버전에서 공개용 CBr₄의 고정 p 및 자유 p 15개 조합을 별도로 실행했다. |
| I. 과학 회귀 | PASS | 전체 회귀 943건 통과, 0건 실패, 기존 fixture 156건 건너뜀. 참조 해시와 동결 Stage 1·2 검증이 통과했다. |

### 실행 증거

- Linux x86_64에서 Python 3.12.14, NumPy 2.5.4, SciPy 1.18.1과 Streamlit 1.67.0을 사용했다.
  전체 회귀의 경고 7건은 기존 pandas `float_precision` 인자의 지원 중단 예고다.
  [전체 회귀 로그](results/v3.0.3/pytest.txt)
- 실제 첨부 자료로 Molecular에서 Inverse 전달, 두 여기 분율 설정, 상세 결과 및 내보내기를
  검증했다. 브라우저에서는 Structure Fitting의 multistart를 2로 설정했다. 브라우저에서 기존 IRC
  에너지 프로파일과 선택한 Cartesian 프레임도 유지됐다.
  [첨부 구조 CLI](results/v3.0.3/cbr4-linux.txt) · [첨부 구조 브라우저](results/v3.0.3/browser-cbr4.txt) · [IRC 브라우저](results/v3.0.3/browser-irc.txt)
- 공개용 예제로 같은 브라우저 흐름을 실행했다.
  [공개 예제 로그](results/v3.0.3/browser-public.txt) · [입력 화면](results/v3.0.3/screenshots/comparison-inputs.png) · [비교 결과 화면](results/v3.0.3/screenshots/comparison-results.png) · [공분산과 대비 행렬 화면](results/v3.0.3/screenshots/comparison-diagnostics.png)
- Windows CI에서는 공개용 예제로 검증했다.
  [CI 실행](https://github.com/Kohn-Sham-Pople/A-TRXL-Calculator/actions/runs/48271830085) · [NumPy 2.5.4](results/v3.0.3/windows-numpy-2.5.4.txt) · [NumPy 2.5.5](results/v3.0.3/windows-numpy-2.5.5.txt)
- 동결 Stage 1은 고정 p 복원 10건, 자유 p 복원 4건, 무신호 대조 4건, Jacobian/SVD 평가
  56건을 통과했다. 복합 모델 조건수는 119.01963491227735였다. 동결 Stage 2에서 Step 3.5의
  1,680개 레코드, Step 3.6의 77개 모델 피팅, Step 3.7의 23개 불일치 사례를 재검증했다.
  [참조 체크섬](results/v3.0.3/reference-integrity.txt) · [Stage 1](results/v3.0.3/frozen-stage1.txt) · [Stage 2](results/v3.0.3/frozen-stage2.txt)

### 기존 fixture로 인한 건너뜀

- 153건은 Phase 2 원본 Precision Refinement 번들에 의존한다. Decimal 참조 144건과 기존
  Float64 참조 9건이다. 확보한 mp65 원본 CSV의 별도 회귀는 실행했다.
- 3건은 분실된 원본 Gaussian Optimization·Scan·IRC fixtures에 의존한다. 확보한 대체 Gaussian
  fixtures의 별도 파서 검증과 첨부 IRC 브라우저 검증은 실행했다.
- 두 범주의 건수와 사유는 v3.0.2와 일치하며 기존 허용 오차를 유지했다.

### 모형 및 해석 한계

첨부 구조 차이를 하나의 Br 1–2 쌍 변위로 표현했으므로 전체 iso-CBr₄ 구조를 복원했다고
해석할 수 없다. 결과의 랭크와 조건수는 해당 조합이 피팅한 파라미터 점에서의 국소 진단이다.
피팅 관측량이 서로 다르면 RMS 잔차만으로 에너지 조합을 순위 매길 수 없다. 첨부 Gaussian
출력과 그 구조를 보여 주는 스크린샷은 로컬에 보관했다. 공개 스크린샷은 별도로 구성한 CBr₄ 예제다.

## 실행 명령

```sh
export OPENBLAS_NUM_THREADS=1
export PYTHONPATH=src
export ATRXL_TEST_DATA=/path/to/testdata
export ATRXL_GAUSSIAN_REPLACEMENT_DIR=/path/to/replacement-gaussian
export ATRXL_PHASE2_MP65_CSV=/path/to/recovered-mp65-values.csv
export ATRXL_PHASE3_STEP34_DIR="/path/to/Step 3.4"
export ATRXL_PHASE3_STEP37_DIR="/path/to/Step 3.7"
export ATRXL_V301_IRC=/path/to/irc.out
python -m pytest -q -ra --tb=short
python scripts/validate_inverse_stage1.py "$ATRXL_PHASE3_STEP34_DIR" --output stage1.json
python -m scripts.validate_advanced_stage2 "$ATRXL_PHASE3_STEP37_DIR" --output stage2.json
python scripts/validate_cbr4.py --gaussian /path/to/off.out /path/to/on.out
python -m streamlit run app.py --server.headless true --server.port 8528 --browser.gatherUsageStats false
ATRXL_APP_URL=http://127.0.0.1:8528 ATRXL_SCREENSHOTS=/path/to/public-screens python scripts/browser_workflow_v303.py
ATRXL_APP_URL=http://127.0.0.1:8528 ATRXL_SCREENSHOTS=/path/to/private-screens python scripts/browser_workflow_v303.py --gaussian /path/to/off.out /path/to/on.out
ATRXL_APP_URL=http://127.0.0.1:8528 ATRXL_SCREENSHOTS=/path/to/private-screens python scripts/browser_workflow_v303.py --irc "$ATRXL_V301_IRC"
sha256sum --quiet -c SHA256SUMS.txt
```
