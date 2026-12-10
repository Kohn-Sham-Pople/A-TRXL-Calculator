# A-TRXL Calculator v3.0.1 검증 보고서

기준은 v3.0.0 검증 커밋을 포함한 `main`의 `99277111d2c2254b8cc2817b83644245c520f3ac`이다.
작업 브랜치는 `atrxl-calculator-v3.0.1`이다.

**판정 · PASS.** IRC 68점의 에너지와 구조가 일치했고, 세 작업공간의 반복 이동 뒤에도
입력과 계산 결과를 다시 사용할 수 있었다. 전체 회귀 927개가 통과했고 실패는 0개였다.

## IRC Potential Energy Profile

v3.0.0 파서는 채택된 `CURRENT STRUCTURE`의 좌표가 평가된 SCF 좌표와 정확히 일치할 때만
에너지를 표시했다. 첨부한 forward IRC에서는 채택 구조 68개에 대응하는 SCF 좌표가 없었고,
Gaussian이 별도로 출력한 TS 상대 에너지 표도 읽지 않았다. 그 결과 차트에 표시할 점이 없었다.

v3.0.1은 Gaussian job마다 채택 구조와 그 뒤에 출력된 요약 표를 읽는다. 방향과 path,
point 식별자와 출력 순서를 확인하고 두 좌표의 인쇄 정밀도 안에서 유일하게 대응되는 행을 사용한다.
중복되거나 비교할 수 없는 점은 비워 둔다. TS-relative, 복원된 절대 에너지, 기존 SCF 값과
corrector 원문을 별도로 기록한다. 절대 에너지는 인쇄된 TS 에너지와 상대 에너지를 합산한 값이다.
원문 자릿수에 따른 반올림 한계를 메타데이터에 포함한다.

첨부 파일의 원문에서 구조, signed coordinate, 에너지 행을 독립적으로 읽어 68/68개를 대조했다.
채택된 point 번호와 요약 행 번호는 각각 한 칸씩 차이가 있었다. 68개 모두 반응 좌표의 인쇄값은 일치했다.
TS 행은 에너지 기준으로 쓸 수 있었고, 해당 위치에서 채택된 Cartesian 구조는 없었다.
원문 corrector 값과 요약 표에서 복원한 수치의 최대 차이는 `5 × 10⁻⁶`이며 출력 반올림 범위 안이었다.
corrector 행의 단위는 원문에 명시되지 않아 원문 그대로 보관했다.

기존 실제 Optimization 및 Scan 출력과 공개 forward IRC 파일을 회귀에 포함했다.
reverse-only 및 두 방향이 포함된 IRC 표는 구성한 테스트 입력으로 검증했다.
별도의 실제 reverse/bidirectional 요약 파일과 GaussView 비교는 이번에 수행하지 못했다.
Windows에서의 브라우저 실행은 검증 범위 밖이다.

## 작업공간 상태

Streamlit은 화면에서 사라진 위젯의 상태를 정리한다. 이전에는 Atomic과 Molecular의
계산 설정 대부분이 해당 위젯에만 저장됐다. Molecular의 파일 목록도 업로더에 연결되어
전환 뒤에는 저장된 결과를 다시 표시하는 데 필요한 구조를 복원할 수 없었다.
Inverse의 기존 상태 보존은 일부 환경설정에만 적용됐다.
[위젯 수명](https://docs.streamlit.io/develop/concepts/architecture/widget-behavior) ·
[페이지 이동과 위젯](https://docs.streamlit.io/develop/concepts/multipage-apps/widgets) ·
[Session State](https://docs.streamlit.io/develop/api-reference/caching-and-state/st.session_state)

작업공간별 입력값을 세션 내 별도 키에 저장해 복원한다. Molecular는 업로드 파일의 식별자,
이름과 파싱한 구조를 보관하며 Inverse는 현재 관측과 후보 라이브러리를 세션에 저장한다.
계산 결과는 기존 입력 서명으로 표시 여부를 결정한다. Molecular의 서명은 실제 참조와 대상 및
산란 조건을 추적하고, Path Evolution의 서명은 계산 대상 경로를 추적한다.
사용자가 파일을 제거하면 해당 파일을 참조하는 Molecular 결과가 해제된다.
Molecular에서 Inverse로 전달하는 데이터는 관측값, 참조 구조와 provenance로 제한한다.

| 검증 범위 | 검증 내용 |
| --- | --- |
| Atomic | 사용자 설정, W/ΔW, Energy Scan, q Scan과 JSON·CSV·PNG 다운로드 |
| Molecular | 업로드 목록, pump-off/on, 에너지 표시, 고정밀 산란, pair distance 표와 Path Evolution |
| Inverse | 전달 관측, 후보 라이브러리, Cartesian 레지스트리, 정련과 SVD, 다중 에너지·경쟁 모델·불일치 분석 |
| 수명과 무효화 | 반복 이동, 조건부 입력과 section 전환, 계산 영향이 있는 입력 변경, 개별 파일 제거, 작업공간 초기화 |

AppTest는 세 차례 순환에서 기존 결과 객체와 서명, 내보내기 선택지를 비교했다.
원자 계산, 분자 파싱·산란·경로 계산, 후보 탐색·정련·고급 분석이 재호출되면 이 검사가 실패한다.
작업공간 상태의 수명은 동일한 활성 Streamlit 세션이다. 새로고침, 앱 종료와 서버 재시작 후 복원은 제공하지 않는다.

## Chromium 검증

Chromium 156.0.8078.79에서 첨부 IRC 파일을 직접 업로드했다. 기준 앱에서 빈 프로필을
재현했고, 수정 앱에서 68점의 TS-relative 및 absolute 결과를 JSON으로 내보냈다.
차트에서 pump-off와 pump-on을 각각 선택해 올바른 프레임과 Cartesian 뷰를 확인했다.
첨부 파일과 비공개 스크린샷은 로컬 검증 디렉터리에 보관했다.
[수정 전 IRC 로그](results/v3.0.1/browser-attached-irc-baseline.txt) · [수정 후 IRC 로그](results/v3.0.1/browser-attached-irc.txt)

공개 원자 계산과 Br₂ 구조에서 Atomic → Molecular → Inverse → Home → About → Atomic →
Molecular → Inverse를 세 차례 반복했다. 동일한 설정과 수치 내보내기, 정련 결과의 XYZ 및
Jacobian·SVD가 유지됐다. 별도 브라우저 세션에 업로드와 결과가 표시되지 않는 것을 확인했다.
파일 제거와 Atomic 초기화, 새 관측 전달 시 의존하는 이전 결과의 무효화도 확인했다.
[Chromium 반복 전환 로그](results/v3.0.1/browser-navigation.txt)

외부 CSV 및 XYZ 업로드와 정련, 후보 라이브러리와 원자 대응 검증, 다중 에너지 공분산,
경쟁 모델 holdout, 모델 불일치 분석도 Chromium에서 실행했다. 공개 Gaussian Scan에서 구조 선택,
쌍 거리 표, 경로 계산과 내보내기가 작동했다.
[외부 CSV 로그](results/v3.0.1/browser-external.txt) · [후보 및 고급 분석 로그](results/v3.0.1/browser-advanced.txt) · [공개 Scan 로그](results/v3.0.1/browser-legacy.txt)

공개 예제로 촬영한 실제 화면이다.
[수정 전 Atomic 복귀](results/v3.0.1/screenshots/before-atomic-return.png) ·
[수정 후 Atomic 결과 복귀](results/v3.0.1/screenshots/after-atomic-return.png) ·
[복귀 후 Molecular 경로 히트맵](results/v3.0.1/screenshots/after-molecular-path-return.png) ·
[공개 예제의 다중 에너지 정련](results/v3.0.1/screenshots/multi-energy-fit.png)

## 동결 회귀

| 전체 회귀 | 통과 | 실패 | 건너뜀 |
| --- | ---: | ---: | ---: |
| v3.0.0 기준 소스 | 917 | 0 | 156 |
| v3.0.1 구현 커밋 | 927 | 0 | 156 |

두 실행 모두 기존 경고 7개를 기록했다. 검증 소스는 각각 해당 커밋에서 꺼내 고정했다.
[기준 회귀 로그](results/v3.0.1/baseline-pytest.txt) · [v3.0.1 회귀 로그](results/v3.0.1/pytest.txt) ·
[AppTest 로그](results/v3.0.1/workspace-apptest.txt)

| 검증 | 결과 |
| --- | --- |
| Stage 1 | known p 10/10, free p 4/4, 무신호 4/4 |
| Stage 1 Jacobian·SVD | 56/56, 전체 랭크 known p 13/14 및 free p 10/14 |
| Stage 1 Model C 조건수 | 119.0196349123 |
| Step 3.5 | 진단 1,680개, 이상적 C-only 대비 72개에서 정확한 랭크 0 |
| Step 3.6 | 경쟁 모델 피팅 77개, holdout 22개 |
| Step 3.7 | 불일치 시나리오 23개, holdout 7개 |

156개 건너뛰기는 기존 이력과 동일하다. Phase 2 원본 ZIP의 클래스 배열 144개 및
static Float64 배열 9개와 과거 비공개 Gaussian Optimization·Scan·IRC 각 1개가 해당한다.
외부 보존 mp65 CSV, 신규 Gaussian 입력 및 동결된 Stage 1·2 자료로 할 수 있는 검증은 실행했다.
[Stage 1 로그](results/v3.0.1/frozen-stage1.txt) · [Stage 2 로그](results/v3.0.1/frozen-stage2.txt)

Linux / Python 3.12.14에서 v3.0.1 wheel을 빌드하고 설치된 패키지 버전과 GUI 자산을 확인했다.
동결 파일은 기존 `SHA256SUMS.txt`와 일치했다.
[패키징 로그](results/v3.0.1/packaging.txt) · [참조 무결성 로그](results/v3.0.1/reference-integrity.txt)

## 실행 명령

첨부 IRC와 동결 자료 경로는 로컬 외부 경로로 지정한다. Chromium 실행에는 Playwright가 필요하다.

```sh
export ATRXL_TEST_DATA=/path/to/testdata
export ATRXL_GAUSSIAN_REPLACEMENT_DIR=/path/to/replacement-gaussian
export ATRXL_PHASE2_MP65_CSV=/path/to/all_42048_mp65_decimal_values.csv
export ATRXL_PHASE3_STEP34_DIR="/path/to/Step 3.4"
export ATRXL_PHASE3_STEP37_DIR="/path/to/Step 3.7"
export ATRXL_V301_IRC=/path/to/attached/irc.out
export OPENBLAS_NUM_THREADS=1
PYTHONPATH=src python -m pytest -q -ra --tb=short
PYTHONPATH=src python scripts/validate_inverse_stage1.py "$ATRXL_PHASE3_STEP34_DIR" --output stage1.json
PYTHONPATH=src python -m scripts.validate_advanced_stage2 "$ATRXL_PHASE3_STEP37_DIR" --output stage2.json
python -m streamlit run app.py --server.headless true --browser.gatherUsageStats false --server.port 8523
ATRXL_APP_URL=http://127.0.0.1:8523 ATRXL_SCREENSHOTS=/path/to/private-screens python scripts/browser_hotfix_v301.py
env -u ATRXL_V301_IRC ATRXL_APP_URL=http://127.0.0.1:8523 ATRXL_SCREENSHOTS=/path/to/public-screens python scripts/browser_hotfix_v301.py
for flow in external advanced legacy; do
    ATRXL_BROWSER_FLOW="$flow" ATRXL_APP_URL=http://127.0.0.1:8523 ATRXL_APP_VERSION=3.0.1 ATRXL_SCREENSHOTS=/path/to/public-screens python scripts/browser_inverse_v3.py
done
python -m pip wheel --no-deps . -w /path/to/wheels
sha256sum --quiet -c SHA256SUMS.txt
```

기준 커밋 소스는 포트 8522에서 같은 방식으로 실행하고 `ATRXL_BROWSER_BASELINE=1`로
`browser_hotfix_v301.py`의 수정 전 재현을 실행했다.

## 변경 파일과 커밋

- 파서와 프로필 · `gaussian_parser.py`, `gaussian_irc.py`, `energy_profile.py`, `geometry_explorer.py`
- 작업공간 상태 · `app.py`, `workspace_state.py`, `calculator_app.py`, `molecular_app.py`, `molecular_path.py`, `molecular_results.py`, `inverse_app.py`, `inverse_session.py`, `inverse_ui_inputs.py`
- 회귀 · `test_irc_summary.py`, `test_gaussian_replacement_fixtures.py`, `test_workspace_persistence.py`, `test_inverse_workspace_v3.py`, Chromium 검증 스크립트
- 배포와 문서 · `pyproject.toml`, `src/atrxl/__init__.py`, `README.md`, `CHANGELOG.md`, `results/v3.0.1/`

구현 커밋 · `7b07d5e72d6f5b05839fb3ea40cc4180ec00dccd`

검증 자료 커밋 · `021e7e282c90213e973025c2501a6b0817282312`
