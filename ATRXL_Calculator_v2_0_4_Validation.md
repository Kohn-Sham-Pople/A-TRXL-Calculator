# A-TRXL Calculator v2.0.4 검증 보고서

기준 브랜치 `atrxl-calculator-v2.0.3`의 커밋은
`94406d78e9744b0285d3a3feac0b6d8637c5a0ee`입니다.
릴리스 브랜치는 `atrxl-calculator-v2.0.4`이며, 구현 커밋은
`03c958982117906b6b7886567e42297cd67c9142`입니다.

| 실행 | 수집 | PASS | FAIL | SKIP |
| --- | ---: | ---: | ---: | ---: |
| 변경 전 v2.0.3 | 866 | 710 | 0 | 156 |
| 변경 후 v2.0.4 | 870 | 714 | 0 | 156 |

Linux에서 Python 3.12.14, Streamlit 1.67.0, XrayDB 4.5.8을 사용했습니다.
건너뛴 156건은 접근할 수 없었던 frozen Phase 2 대조 153건과 비공개 Gaussian
`opt.out`, `scan.out`, `irc.out` 입력 검사 3건입니다. 공개 Gaussian 검사와
기존 Phase 1 NetCDF 회귀를 실행했습니다. Windows Conda 실행은 미검증입니다.
Python wheel 빌드, 번들된 브라우저 자산, 기존 의존성 설치 상태를 확인했습니다.

## 피드백별 상태

| 피드백 | 상태 | 검증 근거 |
| --- | --- | --- |
| GUI 도메인 통합 | PASS | 두 selector 제거, 전체 수치 범위, qmax 버튼, source 검증 및 물리 제한 ON/OFF |
| 워크스페이스 명칭 | PASS | Sidebar 순서, 실제 두 route, 제목, Home과 Scientific Notes |
| Path Evolution hover | PASS | Original 번호와 좌표, 선택 원자쌍 거리, 고정 Pump-off 기준 Δr, D 재사용, CSV/JSON 일치 |

두 GUI의 모든 계산에 `Extended` 수치 정책을 전달합니다. Python API의 `Default`와
`Extended`는 이전과 같이 동작합니다. GUI에서 역사적 범위의 안내는 Scientific Notes와
계산 상세 및 metadata에서 볼 수 있습니다.

## 수치 및 geometry 검증

- Br–C의 Phase 1 조건과 Eu–C의 q = 5 Å⁻¹, Efar = 0.5 keV, Enear = 48.5 keV,
  N–O의 q = 0.3 Å⁻¹, Efar = 0.35 keV, Enear = 0.54 keV에서 같은 정책으로
  v2.0.3과 직접 비교했습니다. Pair weight 결과, 세 소스의 분할 scan 배열,
  Br₂의 네 65자리 intensity 문자열 및 Path Evolution 배열이 정확히 일치했습니다.
- Phase 1 체크섬 8개, source 도메인, 금지 interpolation, 외삽 차단, 독립 pair closure를 확인했습니다.
  Chromium에서 N–O의 q = 6.231 Å⁻¹를 제한 ON에서 차단하고 OFF에서 계산했습니다.
- Tooltip은 cached frame ID에 연결된 원래 좌표와 실제 zero-based pair를 사용합니다.
  같은 좌표의 다른 구조, 비연속 원래 point 번호, IRC reverse branch, 미지원 행을 회귀 검사했습니다.
  Heatmap이 각도 unwrap 또는 frame index를 Y축에 사용할 때도 원래 좌표가 별도로 남습니다.
- AppTest에서는 원자 변경 재렌더링 동안 Path Evolution의 four-intensity 엔진 호출을 실패하도록
  패치했습니다. 기존 q grid와 D 배열이 유지되고 tooltip pair만 변경됐습니다.

## Chromium 156.0.8078.79 실제 실행

- Atomic 워크스페이스에서 원소 선택 후 Tab으로 다음 입력에 이동했습니다. 세 소스의 scan을 실행해 Efar, Enear, q 축과 source별 제외점 처리를 확인했습니다. N–O의 유효한 전체 도메인 입력과 물리 제한의 ON/OFF를 확인했습니다.
- 공개 Gaussian Scan 파일 `dvb_scan_revA.02.log`를 업로드하고 에너지 프로필 위에서 Pump-off/Pump-on을 선택했습니다. 에너지 단위 및 기준 변경, reference와 target 교환, 두 3D viewer의 실제 원자 클릭, 카메라 회전과 확대를 확인했습니다. Molecular Double Difference 계산, 독립 closure PASS, 물리 제외 행과 결과 PNG·CSV·JSON 다운로드를 확인했습니다.
- All points에서는 원래 번호 1–13, Selected range에서는 1–3, Custom points에서는 1, 5, 10을 JSON과 대조했습니다. Pump-off와 Pump-on을 같은 구조로 설정했을 때 평가한 D값은 모두 0이었습니다. Chromium의 미처리 페이지 오류는 0건이었습니다.
- Custom points 1, 5, 10의 가운데 행에서 q = 0.24 Å⁻¹인 셀을 실제 포인터로 가리켰습니다. `Scan point 5`, 원래 `−60°` 좌표, 선택한 원자쌍, Å 단위 거리 및 Δr, e² 단위 D를 확인했습니다. 같은 셀에서 H(12)–C(1)을 H(19)–C(1)로 바꾸자 거리 및 Δr이 변경됐습니다. 계산 버튼을 누르지 않은 상태로 q, frame ID, D가 두 plot과 JSON에서 정확히 일치했습니다. 실제 다운로드한 CSV와 JSON에 현재 원자쌍과 거리 정보가 반영됐습니다.

[원자쌍 변경 전 H(12)–C(1)](results/v2.0.4/figures/heatmap-pair-before.png) · [원자쌍 변경 후 H(19)–C(1)](results/v2.0.4/figures/heatmap-pair-after.png)

브라우저 재현 시 `ATRXL_APP_VERSION=2.0.4`와 `ATRXL_APP_URL`을 지정하고
`scripts/browser_calculator_v202.py` 및 `scripts/browser_molecular_v203.py`를 실행합니다.
Molecular 실행에는 `ATRXL_TEST_DATA/public` 아래의 공개 Gaussian 입력을 사용합니다.
`ATRXL_SCREENSHOTS`를 지정하면 브라우저 스크립트가 화면을 저장합니다.

## 남은 검증 범위

누락된 외부 참조에 대한 156개 비교와 Windows Conda 실행은 이 릴리스에서 미검증입니다.
물리적 q 상한은 이상적인 탄성 역산란 조건입니다. 실제 검출기 허용각과 실험 SNR은 계산 범위 밖에 있습니다.

## 변경 파일

- `app.py`, `src/atrxl/calculator_app.py`, `src/atrxl/molecular_app.py`,
  `src/atrxl/feasibility_app.py`, `src/atrxl/validation.py`, `src/atrxl/molecular_results.py`
- `src/atrxl/molecular_path.py`, `src/atrxl/__init__.py`, `pyproject.toml`, `README.md`
- `tests/test_refinements_v204.py`, `tests/test_app.py`, `tests/test_app_v11.py`, `tests/test_calculator_v201.py`,
  `tests/test_feasibility_v203.py`, `tests/test_molecular_app_v2.py`
- `scripts/browser_calculator_v202.py`, `scripts/browser_molecular_v203.py`, `scripts/browser_molecular_smoke.py`
- `ATRXL_Calculator_v2_0_4_Validation.md`, `results/v2.0.4/figures/heatmap-pair-before.png`,
  `results/v2.0.4/figures/heatmap-pair-after.png`
