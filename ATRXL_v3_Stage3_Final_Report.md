# A-TRXL Calculator v3.0.0 · Stage 3 검증 보고서

Stage 2 기준 커밋은 `1cbb77339546c2103652e94c78debedc409b38a0`이며
검증 브랜치는 `atrxl-calculator-v3.0.0`이다. Stage 3는 기존 두 산란 워크스페이스에
**Structural Recovery & Inverse Analysis**를 통합했다.

## 구현

- 분자 결과에서 물리적으로 접근 가능한 D·near ΔI·far ΔI, 에너지와 소스, 참조
  구조 및 수치 provenance를 전달한다. 정련 관측에는 pump-on 구조가 들어가지 않는다.
- 외부 단일·이중차분 CSV, 다중 에너지 raw/contrast CSV와 공개 Br₂ synthetic example을
  지원한다. 관측, 후보 구조, 모델과 결과는 세션 단위로 보관한다. 설정 해시가 바뀌면
  이전 설정의 결과 표시를 숨긴다.
- Cartesian 모드 편집, 후보 순위/동률 및 좌표별 비교, known/free-p multistart 정련, SVD 및
  Jacobian 시각화, 선택한 결과의 XYZ/CSV/JSON 다운로드를 제공한다.
- 다중 에너지 whitening·예산 비교, 경쟁 모델과 holdout·weak direction·Br-source 비교,
  truth/inverse를 분리한 모형 불일치 분석이 기존 Stage 1·2 엔진을 호출한다.
  다중 에너지 candidate ranking도 동일한 objective 변환을 사용한다.
  [GUI 사용법](docs/Structural_Recovery_Workspace.md)

## 회귀와 동결 수치

| 실행 | PASS | FAIL | SKIP |
| --- | ---: | ---: | ---: |
| Stage 2 기준 커밋 사본 | 911 | 0 | 156 |
| Stage 3 전체 | 917 | 0 | 156 |
| 신규 AppTest 및 버전 검사 | 6 | 0 | 0 |

건너뛴 기존 테스트는 Phase 2 ZIP의 원본 class 배열 비교 144개와 static Float64 원본
비교 9개, 과거 비공개 Optimization·Scan·IRC 입력 3개이다.
원본 mp65 CSV에 대한 replacement 회귀, 새 Gaussian 입력 검사, Stage 1·2 동결
테스트는 실행했다. 최종 전체 회귀는 구현 커밋을 고정한 소스 사본에서 실행했다.
기존 임계값과 동결 참조 파일을 보존했다.

| 동결 검증 | 재실행 결과 |
| --- | --- |
| Stage 1 복원 | known p 10/10, free p 4/4, 무신호 4/4 |
| Stage 1 Jacobian/SVD | 56/56, known p 전체 랭크 13/14, free p 10/14 |
| Stage 1 Model C 조건수 | 119.0196349123 |
| Step 3.5 | 진단 1,680개. 이상적 C-only 가상 모델의 72개 대비는 정확한 랭크 0 |
| Step 3.6 | 피팅 77개, multistart 및 직접 평가 357개, holdout 22개 |
| Step 3.7 | 불일치 23개, multistart 175개, holdout 7개 |

Stage 1 변위 오차 최대 2.87 × 10⁻¹⁴ Å, 독립 차분 Jacobian 최대 4.32 × 10⁻⁹ e²/Å였다.
Step 3.5 특이값의 최대 절대 차이는 1.14 × 10⁻¹³, Step 3.6 RMS 차이는
2.52 × 10⁻¹⁴ e², Step 3.7 truth D 차이는 4.34 × 10⁻¹³ e²였다. 부동소수점 반올림에
민감한 이상적 C-only 대비와 native realistic C-only의 수치 민감도는 각각 대조했다.
[Stage 1 집계](results/v3-stage3/frozen-stage1.json) · [Stage 2 집계](results/v3-stage3/frozen-stage2.json)

## 실제 GUI 검증

Chromium 156.0.8078.79에서 아래 흐름을 시작 화면부터 실행했다. AppTest와 기존
수치 테스트를 함께 사용해 작업량, 입력 범위, stale state 및 랭크 제약을 확인했다.

| 흐름 | 실행 증거 |
| --- | --- |
| 기존 Atomic / Molecular | Atomic JSON·CSV, 공개 Gaussian Scan의 읽기와 reference/target 선택, pair CSV, Path Evolution 13개 원래 point 및 export |
| 분자 전달 및 정련 | mp65 전방 결과와 provenance, D 전달, known/free p, 3D 구조, SVD, 선택한 해와 XYZ·CSV 숫자 일치 |
| 외부 관측 | 공개 Br₂ CSV 및 XYZ 업로드, source·unit·energy 명시, 자유 p로 0.10 Å와 p=0.65 복원 |
| 후보 라이브러리 | Br₂ 동률, public XYZ 업로드, 실제 atom mapping 오류 표시 |
| 고급 분석 | 6E shared-reference covariance와 고정 예산 비교, 경쟁 모델 holdout, 전자 보정·누락 모드·population mismatch |
| 오류와 상태 보호 | 잘못된 단위·CSV·bounds·mapping·공분산, 접근 불가능한 q/E, 작업량 제한, 무신호와 랭크 결손, 설정 변경 시 결과와 export 숨김 |

[Chromium 통합 실행 로그](results/v3-stage3/browser-all.txt) · [분자 전달 로그](results/v3-stage3/browser-transfer.txt) · [외부 관측 로그](results/v3-stage3/browser-external.txt) · [고급 분석 로그](results/v3-stage3/browser-advanced.txt) · [기존 기능 로그](results/v3-stage3/browser-legacy.txt)

실제 앱에서 공개 Br₂ 예제로 촬영했다.
[관측 전달](results/v3-stage3/screenshots/molecular-handoff.png) · [정련과 잔차](results/v3-stage3/screenshots/refinement-curves.png) · [SVD](results/v3-stage3/screenshots/identifiability.png) · [다중 에너지](results/v3-stage3/screenshots/multi-energy-fit.png)

## 설치와 플랫폼

Linux/Python 3.12의 새 가상환경에 고정 의존성을 설치하고 v3.0.0 wheel을 빌드했다.
wheel을 설치한 뒤 `pip check`, 번들된 클릭 자산 검사, 저장소 밖의 launch 파일을
사용한 앱 실행과 신규 워크스페이스 전환을 확인했다. [패키징 로그](results/v3-stage3/packaging.txt)
Windows 네이티브 실행 환경은 이번 검증에 포함되지 않았다. Conda 환경과 실행 명령은
README에 기록했다.

## 실행 명령과 파일

외부 동결 경로는 기존 자료가 있는 로컬 경로를 지정한다.

```sh
export ATRXL_TEST_DATA=/path/to/testdata
export ATRXL_PHASE3_STEP34_DIR="/path/to/Step 3.4"
export ATRXL_PHASE3_STEP37_DIR="/path/to/Step 3.7"
export ATRXL_PHASE2_MP65_CSV=/path/to/all_42048_mp65_decimal_values.csv
export ATRXL_GAUSSIAN_REPLACEMENT_DIR=/path/to/replacement-gaussian
python -m pytest -q -ra --tb=short
PYTHONPATH=src python scripts/validate_inverse_stage1.py "$ATRXL_PHASE3_STEP34_DIR" --output stage1.json
PYTHONPATH=src python -m scripts.validate_advanced_stage2 "$ATRXL_PHASE3_STEP37_DIR" --output stage2.json
python -m streamlit run app.py --server.port 8512 --server.headless true
ATRXL_APP_URL=http://127.0.0.1:8512 ATRXL_SCREENSHOTS=/path/to/screens python scripts/browser_inverse_v3.py
python -m pip install -r requirements.txt
python -m pip wheel --no-deps . -w /path/to/wheels
python -m pip install --no-deps /path/to/wheels/atrxl_calculator-3.0.0-py3-none-any.whl
python -m pip check
sha256sum --quiet -c SHA256SUMS.txt
```

- 앱과 API 연결 · `app.py`, `src/atrxl/inverse.py`, `src/atrxl/molecular_app.py`, `src/atrxl/inverse_*.py`
- 패키지와 예제 · `pyproject.toml`, `src/atrxl/__init__.py`, `examples/inverse_br2_double_difference.csv`
- 검증 · `tests/test_inverse_workspace_v3.py`, 기존 UI 테스트의 버전·메뉴 기대값,
  `scripts/browser_inverse_v3.py` 및 v2 브라우저 스크립트의 v3 선택 지원
- 문서와 결과 · `README.md`, `CHANGELOG.md`, GUI 안내, 최종 판정, `results/v3-stage3/`

Implementation commit · a22410b40da02e5aaf1e9b224e51511da997d3de

[Stage 2 기준 실행](results/v3-stage3/baseline-pytest.txt) · [최종 전체 실행](results/v3-stage3/pytest.txt) · [최종 릴리스 판정](ATRXL_v3_Final_Release_Gate.md)
