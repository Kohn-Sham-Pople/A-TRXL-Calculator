# A-TRXL Calculator v2.0.3 검증 보고서

기준 브랜치 `atrxl-calculator-v2.0.2`의 커밋은
`ec0393d29a66bdde2098ee3c402c30364294ef2f`입니다.
릴리스 브랜치는 `atrxl-calculator-v2.0.3`입니다.
검증한 구현 커밋은 `98fa7fb2733a28f76436148f34045b99bde8c5a5`입니다. 검증은 Linux, Python 3.12.14,
Streamlit 1.67.0, Plotly 및 XrayDB 4.5.8을 고정한 환경에서 실행했습니다.

| 실행 | 수집 | PASS | FAIL | SKIP |
| --- | ---: | ---: | ---: | ---: |
| 변경 전 v2.0.2 | 849 | 693 | 0 | 156 |
| 변경 후 v2.0.3 | 866 | 710 | 0 | 156 |

기존 CSV 정밀도 테스트의 pandas deprecation warning 7건이 두 실행에서 발생했습니다.
SKIP 156건은 접근할 수 없었던 frozen Phase 2 대조 153건과 비공개 Gaussian
`opt.out`, `scan.out`, `irc.out` 검사 3건입니다. 공개 Gaussian 검사는 실행했습니다.
Windows Conda에서의 실행은 검증하지 못했습니다. Linux 실행, Python wheel 빌드,
wheel 내 HTML/CSS/JS 클릭 자산 및 기존 의존성은 확인했습니다.

## 과학 회귀 결과

- Physical q–E 검사는 180° 탄성 후방산란의 이론적 한계를 사용합니다.
  N–O 예제의 Efar = 0.35 keV, Enear = 0.54 keV에서 공통 q_max는
  **0.3547411502259396 Å⁻¹**입니다. q = 6.231 Å⁻¹는 제한 ON에서 차단되고
  OFF에서는 v2.0.2의 수치와 동일합니다. q = 0.3 Å⁻¹는 접근 가능합니다.
- Phase 1 원본 체크섬 8개와 기존 NetCDF 및 native factor 회귀 검사를 통과했습니다.
  v2.0.2 wheel과 v2.0.3의 직접 대조에서 Br–C의 세 소스별 segmented 수치와 factor 배열,
  Eu–C ΔW, Br₂ 네 65자리 intensity 문자열이 정확히 일치했습니다.
- 동일 q에서 계산한 primary four-intensity D와 independent pair identity의 기존 허용 기준을
  유지했습니다. 제한된 q grid에서 Fast와 High precision, 분자 source comparison, pair-class,
  path evolution을 각각 검사했습니다. 배제된 점의 수치는 JSON에서 null이며 CSV에서 비어 있습니다.
- Default/Extended numerical 정책과 source energy domain, 보간 금지 구간, raw knot,
  외삽 금지는 물리적 도달 가능성과 별개로 적용합니다. 기존 Python 산란 API와 frozen inputs를
  보존했습니다.

## 18개 피드백 확인

| # | 피드백 | 상태 | 검증 근거 |
| ---: | --- | --- | --- |
| 1 | Physical q–E | PASS | 해석식과 경계 허용 오차, ON/OFF, N–O, 세 소스 및 분자 masked q 검사 |
| 2 | Scan / IRC Explorer | PASS | endpoint 기본 목록, 공개 Gaussian scan과 IRC 파서 회귀, Advanced metadata |
| 3 | 단위와 상대 에너지 | PASS | 4개 단위 및 3개 reference, 누락·미확인 에너지·job 격리 테스트 |
| 4 | Workspace 순서 | PASS | Home → Calculator → Debye → About |
| 5 | 통합 energy profile | PASS | 공개 Gaussian scan의 dihedral 축, 거리 및 IRC branch 테스트, frame ID 연결 |
| 6 | Pump-off/Pump-on 클릭 | PASS | Chromium 실제 클릭, 두 역할 marker, 드롭다운, Swap, zoom/pan 및 null control |
| 7 | JSON atom mapping 입력 제거 | PASS | 공개 GUI에서 제거, 기존 API bijection과 ordering 검사 유지 |
| 8 | 3D 원자 클릭 | PASS | 양쪽 뷰어 실제 클릭, 동시 강조 및 camera 조작, 평면 구조에 공통 Å 축 범위 적용 |
| 9 | 분자 흡수단 | PASS | 실제 원소 K/L 표시, nominal provenance, Enear offset 및 shell 선택 |
| 10 | 경고 표시 | PASS | 중복 parser 안내는 접힌 영역에 보존하고 geometry·source·numerical 오류는 표시 |
| 11 | 계산 정밀도 | PASS | Fast/High precision, 65자리 문자열 및 closure 회귀 |
| 12 | 동적 target 원소 | PASS | 공개 C/H 구조의 실제 요소, 분류 및 offset 변경, stale 결과 제거 |
| 13 | 분자 q Scan | PASS | 고정 에너지, 공통 q, 범위 제한 및 최대 q 버튼 |
| 14 | Numerical Validation | PASS | relative/near-zero 기준과 details, q 전체 배제 시 Not evaluated |
| 15 | Atomic Pair Analysis | PASS | 표시용 필터 및 정렬, 전체 거리/분류 CSV |
| 16 | Selected Pair Contributions 제거 | PASS | GUI 제거, pair engine과 independent closure 유지 |
| 17 | Path Evolution | PASS | All/Range/Custom, 검증 좌표와 frame mapping, 실패 행 및 CSV/JSON |
| 18 | 작업 흐름과 재현성 | PASS | D(q) 우선, optional four-intensity curves, 표시 상태와 계산 서명의 분리 |

## Chromium 검증 기록

Chromium 156.0.8078.79에서 공개 Gaussian relaxed scan을 실제 업로드했습니다.
잠재 에너지 그래프에서 서로 다른 점을 클릭해 Pump-off/Pump-on을 설정했습니다.
단위와 reference를 바꾸고 그래프를 확대하거나 이동해도 두 frame ID는 유지됐습니다.
두 WebGL 뷰어에서 실제 원자 marker를 클릭했고, 같은 pair의 강조와 거리를 확인했습니다.
Pump-off의 원자 12와 Pump-on의 원자 7을 클릭했습니다. 거리 및 Δr은
4.299399 Å, 4.714924 Å, +0.415526 Å였습니다. Mouse drag와 wheel 조작 후에도
이 세 값과 원자 선택이 유지됐습니다.

분자 q Scan에서 물리적 상한을 표시하고 유효한 8개 q에 D(q)와 pair classes를 계산했습니다.
Numerical Validation, 표 필터, target element 변경 뒤 stale 결과 제거를 확인했습니다.
Path Evolution에서 All points, Selected range, Custom points의 각각 13, 3, 1개 구조를 확인했습니다.
유효한 값과 제외된 q가 있는 JSON/CSV, 그리고 Plotly/PNG의 실제 결과를 확인했습니다.
동일 구조를 두 역할로 선택한 브라우저 null control에서 접근 가능한 모든 q의 D가 0이었습니다.
Phase 1의 원소 Enter/Tab/마우스 선택과 세 소스의 segmented scans도 Chromium에서 통과했습니다.
두 브라우저 검사에서 페이지 오류는 0건이었습니다.

[에너지 프로필](results/v2.0.3/figures/energy-profile.png) ·
[3D 원자 선택](results/v2.0.3/figures/linked-atom-selection.png) ·
[D(q)와 물리 한계](results/v2.0.3/figures/double-difference.png) ·
[Path Evolution heatmap](results/v2.0.3/figures/path-heatmap.png)

## 변경 파일

- 물리 정책과 Calculator 연결은 `feasibility.py`, `feasibility_app.py`, `calculator.py`,
  `calculator_app.py`, `export.py`, `plotting.py`에 있습니다.
- Explorer와 profile은 `energy_profile.py`, `geometry_explorer.py`, `gaussian_parser.py`를
  사용합니다. Gaussian parser의 추가 부분은 원본 Z-matrix 변수의 좌표 종류만 기록합니다.
- 분자 흐름은 `molecular_app.py`, `molecular_results.py`, `molecular_path.py`,
  `molecular_viewers.py`, `geometry_visualization.py`, `plot_click.py`, `plot_click.js`,
  `molecular_export.py`에 있습니다. 기본 four-intensity engine은 기존 모듈을 호출합니다.
- `app.py`, `pyproject.toml`, `src/atrxl/__init__.py`, `README.md`에 버전, 작업 공간 순서,
  과학 설명 및 패키지 정보를 반영했습니다.
- `tests/test_feasibility_v203.py`, `tests/test_calculator_v201.py`,
  `tests/test_molecular_app_v2.py`, `scripts/browser_molecular_v203.py`,
  `scripts/browser_calculator_v202.py`에 검증을 추가하거나 새 UI에 맞췄습니다.
