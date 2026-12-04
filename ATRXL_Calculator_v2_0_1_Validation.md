# A-TRXL Calculator v2.0.1 검증 보고서

기준 브랜치는 `atrxl-calculator-v2.0`이며 기준 커밋은
`bf362ef6d92cbf50ffffd73028b4d7b71433f399`입니다. 릴리스 브랜치는
`atrxl-calculator-v2.0.1`입니다. 검증은 Linux, Python 3.12.14, XrayDB 4.5.8에서 수행했습니다.

## 테스트 결과

| 실행 | 수집 | PASS | FAIL | SKIP |
| --- | ---: | ---: | ---: | ---: |
| 수정 전 v2.0 | 798 | 633 | 0 | 165 |
| v2.0.1 전체 suite | 826 | 670 | 0 | 156 |

개정 전에는 외부 Phase 2 reference 153개와 외부 Gaussian 샘플 테스트 12개가 SKIP되었습니다.
개정 후에는 기존 스크립트로 고정 리비전의 공개 Gaussian 샘플을 외부 테스트 디렉터리에 받아
기존 검사 9개를 추가로 실행했습니다. 28개 v2.0.1 테스트도 추가했습니다.
두 실행에서 기존 CSV round-trip 테스트의 pandas deprecation warning 7건이 발생했습니다.

### Calculator 결과

- Efar와 Enear 각각 160개를 XrayDB, full Henke, full NIST에서 독립적인 Single-point 계산과
  대조했습니다. near-minus-far 부호, 고정 변수, 상대 변화율의 W_far 분모를 확인했습니다.
- AppTest로 Both의 두 독립 곡선, 단독 에너지 스캔, 단독 q 스캔과 동시 사용을 검증했습니다.
  W 모드에서는 E를 스캔하며 q Scan은 Single-point의 고정 에너지를 사용합니다.
- 메인 source가 선택 목록에 다시 들어가도 소스당 한 결과를 생성합니다.
  비교 소스들은 동일한 grid를 사용하며 full-element와 legacy Br-only provenance를 구분합니다.
- 금지 경계 통과, 범위 밖 에너지, 잘못된 범위 및 Default q 제한을 확인했습니다.
  소스 하나나 한 스캔의 실패 뒤에도 정상 결과와 그 내보내기를 유지합니다.
- XrayDB native eV의 keV 변환, shell과 원소 표시, 동일 원소의 중복 제거, offset 부호,
  NIST tabulated edge 및 Henke bracket의 구분을 검증했습니다. 계산이 막힌 경우에도
  범위 내 nominal edge와 소스별 제한을 확인할 수 있습니다.
- 입력 변경 시 이전 결과와 다운로드를 숨깁니다. 검증 상태는 caption에,
  소스 가용성과 도메인은 기본 접힘 영역에, 계산 오류는 각 결과 옆에 표시됩니다.
  Scientific limitations 및 source failure details는 metadata에서도 확인할 수 있습니다.

### 실제 GUI 실행

Chromium 156.0.8078.79에서 `scripts/browser_calculator_v201.py`가 통과했습니다.
초기 Br K-edge offset, ΔW benchmark 표시, Both와 q의 축 및 세 소스 overlay를 확인했습니다.
Single-point, Efar, Enear, q의 JSON과 Efar CSV 및 PNG, q metadata를 실제 다운로드했습니다.
차단된 Enear Scan에서도 Br K-edge 13.474 keV marker와 소스별 실패를 확인했습니다.
W에서는 단일 E Scan과 W export를 확인했습니다. 수집된 브라우저 페이지 오류는 0건입니다.

기존 분자 브라우저 smoke test는 예제 Br₂ XYZ 업로드, four-intensity 결과 JSON 다운로드와
path evolution을 통과했습니다. q ≈ 4 Å⁻¹의 D는 13.313907793843905 e²입니다.

### Scientific references

Phase 1 reference 파일과 보고서의 `SHA256SUMS.txt` 검사 8개가 모두 통과했습니다.
기존 NetCDF pair-weight 비교 및 native XrayDB benchmark도 전체 suite에서 통과했습니다.
Br–Br, q = 4 Å⁻¹, Enear = 13.45 keV, Efar = 12 keV의 ΔW는
−155.27584665917914 e²이며 GUI에는 −155.2758466592 e²로 표시됩니다.

Frozen Phase 2 high-precision bundle과 사용자 Gaussian `opt.out`, `irc.out`, `scan.out`은
이 실행에서 접근할 수 없었습니다. 외부 reference 대조 153개와 해당 사용자 샘플
테스트 3개의 재검증은 보류했습니다. Phase 2 엔진, acceptance thresholds 및 기존 검증 보고서는
이전 브랜치의 내용을 유지합니다.

### 실행 환경

Windows와 동일한 `python -m streamlit run app.py` 진입점으로 Linux에서 실행했습니다.
고정 의존성의 CPython 3.12 Windows x86-64용 wheel 54개와 `pip check`를 확인했습니다.
Windows Conda 및 Windows 브라우저에서의 실제 실행은 보류했습니다.

## 변경 파일

| 파일 | 변경 |
| --- | --- |
| `app.py`, `src/atrxl/calculator_app.py` | Calculator 내부 소스 비교, 스캔 입력과 결과, edge 정보, 경고 표시 및 세션 서명 |
| `src/atrxl/calculator.py`, `src/atrxl/export.py` | 공통 scan grid와 고정 변수, 소스별 실행 및 실패 수집, Efar ΔW와 정밀 export |
| `src/atrxl/plotting.py` | Plotly와 PNG용 소스 스타일, 고정 조건 및 nominal edge markers |
| `pyproject.toml`, `src/atrxl/__init__.py`, `src/atrxl/molecular_export.py` | 패키지와 export 버전 v2.0.1 |
| `tests/test_app.py`, `tests/test_app_v11.py`, `tests/test_calculator_v201.py` | 기존 GUI 기대값 갱신, 수치 및 UI 회귀 검사 |
| `scripts/browser_calculator_v201.py` | Chromium Calculator 실행과 실제 다운로드의 반복 검증 |
| `AGENTS.md`, `README.md`, `ATRXL_Calculator_v2_0_1_Validation.md` | 스캔 계약, 사용법, scientific notes 및 검증 기록 |
