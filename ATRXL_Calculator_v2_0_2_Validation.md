# A-TRXL Calculator v2.0.2 검증 보고서

작업 기준은 `atrxl-calculator-v2.0.1` 커밋
`ac9d4ebcb13d4a50b1a55ecedebd55c887ae84c2`입니다.
릴리스 브랜치는 `atrxl-calculator-v2.0.2`입니다.
검증 환경은 Linux, Python 3.12.14, Streamlit 1.67.0, XrayDB 4.5.8입니다.

## 테스트 결과

| 실행 | 수집 | PASS | FAIL | SKIP |
| --- | ---: | ---: | ---: | ---: |
| 변경 전 v2.0.1 | 826 | 670 | 0 | 156 |
| 변경 후 v2.0.2 | 849 | 693 | 0 | 156 |

두 실행에서 기존 pandas CSV round-trip deprecation warning 7건이 발생했습니다.
보류된 156개는 frozen Phase 2 대조 153개와 비공개 Gaussian
`opt.out`, `irc.out`, `scan.out` 입력 검사 3개입니다. 고정 리비전의 공개 Gaussian 샘플을
사용한 기존 검사는 실행했습니다.

## 과학 계산

- q = 5 Å⁻¹, Efar = 0.5 keV, Enear = 48.5 keV의 Eu–C에서 XrayDB ΔW는
  **32.75803354618231 e²**로, 독립적인 두 W의 차와 일치합니다. 에너지 순서 반전 시 부호도 반전됩니다.
  Henke는 30 keV 상한을 적용하고, NIST는 48.4705–48.7616 keV Eu 보간 금지 구간을 적용합니다.
- 같은 에너지를 고정한 q Scan, 여러 edge를 포함한 XrayDB 스캔, full Henke/NIST
  gap 경계 및 원본 knot를 검증했습니다. 계산 불가 grid 행은 소스별 사유와 함께 CSV 및 JSON에 남습니다.
  Efar/Enear/Both와 W는 요청 grid를 보존하며, 그래프의 연속 선은 유효한 각 구간 안에서만 표시됩니다.
- Eu–C의 molecular D를 독립적으로 평가한 네 Debye intensity와 대조했습니다.
  standard와 high precision, pair decomposition, path evolution이 일치했습니다.
- 원본 `SHA256SUMS.txt` 항목 8개와 Phase 1 NetCDF 및 native factor 회귀 검사가 통과했습니다.
  v2.0.1의 source 파일을 별도로 불러와 동일 조건의 Br–C W/Efar/Enear 및 edge 양쪽의 지원 점을
  비교했습니다. XrayDB, Henke, NIST의 factor 및 수치 결과 배열이 정확히 일치했습니다.
  Br₂ 예제의 standard/high 결과 배열과 네 65자리 intensity 문자열도 v2.0.1과 정확히 일치했습니다.
  외부 frozen Phase 2 결과와의 재대조는 자료 부재로 보류했습니다.

## GUI 및 패키징

원소 선택은 Streamlit 1.67.0의 공식 bidirectional component API를 사용합니다.
같은 Streamlit의 `st.selectbox()`는 Python API로 검색 문자열이나 Tab 이벤트를 제공하지 않습니다.
두 컴포넌트는 현재 소스가 지원하는 기호만 전달하며 Python에서도 확정 값을 검사합니다.

Chromium 156.0.8078.79에서 `scripts/browser_calculator_v202.py`가 통과했고 페이지 오류는
0건이었습니다. Sr에서 He로의 Tab 확정, 대소문자·공백 정규화, 잘못된 기호·미지원 기호·빈 입력·
Escape의 선택 유지, A/B 독립 동작, Enter와 마우스 선택을 확인했습니다.
Tab은 Element A에서 Element B로, Element B에서 Data source로 이동했습니다.
원소를 바꾸자 흡수단과 offset이 갱신되고 이전 다운로드가 숨겨졌습니다.

Both와 q Scan의 축, Br K-edge marker, Plotly 선의 구간 분리 및 W 전환을 확인했습니다.
13.465–13.486 keV Enear의 동일 160점 grid에서 XrayDB, Henke, NIST의
미지원 점은 각각 0, 1, 91개였습니다. JSON, CSV, PNG, metadata의 실제 다운로드를 확인했습니다.
분자 워크스페이스에서는 Br₂ XYZ 업로드, four-intensity JSON 다운로드, path evolution을
실행했습니다. q ≈ 4 Å⁻¹의 D는 13.313907793843905 e²입니다.

Python 3.12에서 `python -m streamlit run app.py`로 실행했고 `pip check`가 통과했습니다.
`py3-none-any` wheel에 HTML, CSS, JavaScript 자산이 모두 포함되는 것을 확인했습니다.
Windows Conda에서의 실제 실행은 보류했습니다.

## 변경 범위

- `sources.py`, `weights.py`, `export.py`, `calculator.py`, `plotting.py`에서
  개별 에너지 검증, 원래 grid 기반 구간 분리, 소스별 invalid point 내보내기를 구현했습니다.
- `debye.py`, `difference.py`, `pair_analysis.py`, `molecular_app.py`에 개별 에너지 검증과
  간결한 안내를 적용했습니다.
- `calculator_app.py`, `element_selector.py`, `element_selector_assets/`에서
  검색, 키보드 확정, 마우스 선택, 포커스 이동 및 지원 원소 검증을 구현했습니다.
- `pyproject.toml`, `__init__.py`, `README.md`, `AGENTS.md`의 패키지 정보와 사용 설명을
  갱신했습니다. Python, AppTest 및 Chromium 회귀 검사를 추가하거나 정책 변경 부분을 갱신했습니다.
