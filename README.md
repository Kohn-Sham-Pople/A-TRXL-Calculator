# A-TRXL Calculator v3.0.3

Atomic Scattering & Contrast에서 Single-point W/ΔW, 독립적인 Efar/Enear 및 q Scan, 소스 비교를 실행합니다.
Molecular Scattering & Contrast에서는 Gaussian molecular geometries를 사용해
coherent Debye intensity와 noise-free four-intensity double difference를 계산합니다.
두 워크스페이스의 산란 인자는 neutral independent atom 모델을 사용합니다.
Structural Recovery & Inverse Analysis에서는 관측값, 참조 구조와 Cartesian 파라미터를
선택해 후보 구조 탐색, 연속 정련, 식별성 및 고급 민감도 분석을 실행합니다.
### 구조 복원 빠른 시작

1. Molecular Workspace에서 Pump-off와 Pump-on을 선택하고 분자 산란을 계산합니다. 여러 에너지가 필요하면 **Additional photon energies (keV)**에 값을 쉼표로 구분해 입력합니다.
2. **Send to Inverse Analysis**를 누르고 **Observation & Reference**에서 관측값과 기준 구조를 확인합니다.
3. 후보 구조를 비교하려면 **Candidate Search**에서 파일을 열고 실행합니다. 구조를 맞추려면 **Structure Fitting**에서 변위, 범위, 여기 분율을 설정하고 **Run Structure Fitting**을 누릅니다.
4. **Multi-energy Comparison**에서 현재 구조 변위 모형을 확인하고, **Photon energies to compare**와 **Number of energies to compare**를 선택한 뒤 실행합니다. 가능한 모든 조합을 계산합니다. 1E는 해당 에너지의 ΔI, 2E 이상은 조합 내 최저 에너지를 기준으로 만든 독립 대비를 사용합니다.

[Phase 3 GUI 사용법](docs/Structural_Recovery_Workspace.md)

### Gaussian IRC 에너지와 작업 상태

- **Potential Energy Profile**은 Gaussian 반응 경로 요약의 에너지를 확인된 IRC 구조와 연결합니다.
  좌표와 경로가 일치하는 점을 표시하며, 에너지 근거가 없는 점은 비워 둡니다.
  TS 에너지가 출력되면 상대 에너지 기준으로 선택할 수 있습니다.
  절대 에너지는 출력된 TS 에너지와 상대 에너지의 합이며, 내보내기에는 두 값과 출력 정밀도가 포함됩니다.
- 같은 브라우저 세션에서는 Workspace를 이동해도 입력, 업로드한 구조, 계산 결과와 내보내기를 다시 사용할 수 있습니다.
  업로드한 분자 구조는 **Workspace files**에 표시됩니다. 개별 파일은 **Remove**로 지울 수 있습니다.
  사이드바의 **Reset**은 현재 Workspace를 초기화합니다. 페이지 새로고침이나 서버 재시작 시 작업 상태가 초기화됩니다.

[v3.0.1 검증 보고서](ATRXL_v3_0_1_Validation_Report.md)

## Windows / Anaconda Prompt 설치

GitHub의 `atrxl-calculator-v3.0.3` branch를 선택해 내려받거나 clone한 뒤,
`app.py`가 있는 경로에서 실행합니다. 공백·Unicode·OneDrive 경로는 따옴표로 묶으세요.

```bat
cd /d "C:\Users\사용자\OneDrive\연구\A-TRXL-Calculator"
conda create -n atrxl-v3 python=3.12 pip -y
conda activate atrxl-v3
python -m pip install -r requirements.txt
python -m pip install --no-deps -e .
python -m pip check
python -m streamlit run app.py
```

일반 local desktop에서 Streamlit이 브라우저를 엽니다. 자동으로 열리지 않으면 터미널의
Local URL을 여세요. 종료는 Ctrl+C입니다. 업데이트 후에는 실행 중인 서버를 종료하고 다시 실행합니다.
포트 충돌은 `python -m streamlit run app.py --server.port 8503`으로 해결할 수 있습니다.

검증 환경, Windows x64 실행 결과, 공개 예제의 화면은 [v3.0.3 검증 보고서](ATRXL_v3_0_3_Validation_Report.md)에 기록했습니다.
Windows Conda 환경 이름과 실행 명령은 위와 같습니다. 의존성 버전과 XrayDB 4.5.8,
기존 atomic source tables 및 Phase 1 reference를 유지합니다.
원소 선택기는 패키지에 포함된 HTML, CSS, JavaScript를 사용하며 별도 frontend 빌드가 필요 없습니다. 분자 그래프의 클릭 연결 자산도 같은 패키지에 포함됩니다.

## Atomic Scattering & Contrast 사용법

1. **1 — Single-point Calculation**에서 두 원소, primary data source 및 W/ΔW를 선택합니다.
   **Element A/B**에 원소 기호를 입력한 뒤 Enter 또는 Tab으로 확정할 수 있습니다.
   대소문자와 앞뒤 공백은 무시하며, Tab은 확정 후 다음 입력으로 이동합니다.
   목록에서 마우스로 선택하거나 화살표 키로 탐색할 수도 있습니다.
   빈 입력, 일치하지 않는 기호, 현재 소스 미지원 원소 또는 Escape에서는 기존 선택이 유지됩니다.
   에너지와 q를 입력하면 이론적으로 접근 가능한 q 범위가 즉시 표시됩니다.
   ΔW는 W(q, Enear) − W(q, Efar)입니다. 상대 변화율은 100 × ΔW / W_far이며,
   |W_far| ≤ 10⁻¹² e²이면 정의되지 않은 값으로 내보냅니다.
2. 선택한 원소의 XrayDB nominal K, L1, L2, L3 edge가 입력 위에 표시됩니다.
   **Show all absorption edges**에서 다른 shell과 offset 기준 edge를 확인할 수 있습니다.
   Enear 또는 W의 E 아래에 edge까지의 간격과 방향을 eV로 표시합니다.
3. **Enable Source Comparison**으로 모든 활성 계산에 소스 비교를 적용합니다.
   primary source는 자동으로 포함됩니다. Full Henke/NIST는 두 원소의 anomalous factors를
   모두 교체합니다. **Phase 1 legacy** 채널은 Br만 교체합니다.
4. **2 — Energy Scan**을 켜면 ΔW의 **Enear**는 q와 Efar를 고정하고,
   **Efar**는 q와 Enear를 고정합니다. **Both**는 별도의 160점 곡선 두 개를 만듭니다.
   W 모드는 q를 고정하고 E를 스캔합니다. 범위 안의 nominal edges는 그래프에 점선으로 표시됩니다.
   소스별 유효 구간만 별도로 평가하며 edge나 forbidden gap을 가로질러 그래프 선을 연결하지 않습니다.
5. **3 — q Scan**은 물리적 q (Å⁻¹)를 스캔하며 Single-point의 에너지를 사용합니다.
   **Use maximum accessible q**는 명시적으로 눌렀을 때 qmax를 이론적인 후방산란 상한으로 설정합니다.
6. **Calculate**를 누르면 계산별로 결과가 표시됩니다. 소스별 곡선은 같은 입력 grid에 겹쳐 표시됩니다.
   소스나 스캔이 실패하면 해당 사유를 결과 옆에 표시하고 가능한 결과를 유지합니다.
   CSV 및 JSON은 표시된 소스의 수치와 calculation ID를 보존합니다.
   metadata에는 provenance, 고정 변수, grid, edge 정보, 경고와 실패 사유가 포함됩니다.
   에너지 스캔은 요청한 모든 grid 행과 구간 번호를 보존합니다. 계산 불가 행의 수치는
   CSV에서 빈 필드, JSON에서 `null`로 기록되며 각 행에 해당 사유가 표시됩니다.
   스캔 그래프는 PNG로도 저장할 수 있습니다.

### Atomic scientific notes

Phase 1 검증 범위는 Br/C/O/H, E 11.83–13.46 keV, 물리적 q 0.20–6.00 Å⁻¹이며,
q = 0은 해석적 forward-limit 진단입니다. GUI에서는 전체 수치 입력 범위를 사용하며 이 범위 밖의 계산은 수치 탐색에 해당합니다.
공통 f0는 XrayDB/Waasmaier–Kirfel에서 q/(4π)로 평가합니다. Neutral-atom near-edge
predictions do not model chemical-state spectra or experimental uncertainty.

**Domain details**에서 실제 소스별 에너지 envelope, usable bands 및 forbidden intervals를 확인합니다.
XrayDB nominal atomic edges는 eV를 keV로 변환한 값입니다. NIST archive는 별도의 tabulated edge를
제공하며, Henke bracket은 interpolation boundary를 표시합니다. Single-point ΔW와 q Scan에서
Enear와 Efar는 각각 검증합니다. 두 에너지 사이에 edge 또는 gap이 있으면 결과와 metadata에
안내를 표시합니다. 에너지 스캔의 고정 에너지도 개별적으로 검증합니다. 지원되지 않는 gap 내부와
소스 범위 밖의 에너지를 평가하지 않으며 원본의 유효한 knot와 구간 경계는 그대로 사용합니다.

## Physical q–E feasibility

탄성 X선 산란의 이론적 180° 후방산란 한계는 q_max(E) = 4πE / (hc)이며
hc = 12.39841984 keV·Å입니다. 두 에너지 비교의 공통 상한은 두 q_max 중 작은 값입니다.
고정 q에서 필요한 최소 에너지는 hcq / (4π)입니다. 실제 detector acceptance는 장비와
실험 기하에 따릅니다.

두 GUI에서 **Restrict to physically accessible q–E combinations**를 기본으로 켭니다.
Single-point의 접근 불가 조건은 계산을 차단합니다. 스캔에서는 요청 grid를 보존하고 접근 불가
점의 결과를 비워 둡니다. 회색 음영은 이론적 한계를 벗어난 범위입니다. 제한을 끄면 수치 탐색이
가능하며 비접근 점은 그래프와 exports에서 식별됩니다. 소스별 에너지 범위와 보간 금지 구간은 독립적으로 적용됩니다.
Python 산란 API에서는 과거 Default 및 Extended 검증 정책을 사용할 수 있습니다.

## Molecular Scattering & Contrast 사용법

1. Gaussian `.out`, `.log`, Cartesian `.gjf`/`.com`, 또는 `.xyz`를 업로드합니다.
   **Scan / IRC Explorer**에서 파일·job·branch별로 확인합니다. 기본 목록은 검증된 endpoint를 우선 표시합니다.
   중간 구조와 수렴하지 않은 구조는 별도로 표시할 수 있으며, parser 근거와 경고는 접힌 상세 영역에 있습니다.
2. **Potential Energy Profile**은 검증된 거리, 결합각, 이면각 또는 IRC 좌표를 사용합니다.
   Optimization은 step을, 좌표 근거가 부족한 경우는 file frame index를 표시합니다.
   기본값은 최저 에너지 기준 상대 에너지(kcal/mol)입니다. Hartree, eV, kcal/mol, kJ/mol,
   절대 에너지 및 다른 reference를 선택할 수 있습니다. 검증된 동일 job/에너지 근거를 사용합니다.
3. **Select structure**에서 Pump-off 또는 Pump-on을 먼저 지정한 뒤 프로필에서 점을 클릭합니다.
   두 역할은 파란 OFF와 주황 ON으로 표시됩니다. 드롭다운과 **Swap Pump-off / Pump-on**도 사용할 수 있습니다.
   동일 구조를 두 역할로 선택하면 null control을 계산할 수 있습니다.
4. 3D 뷰어에서 **Select atom i** 또는 **Select atom j**를 선택하고 어느 뷰어에서든 원자 마커를 클릭합니다.
   두 뷰어의 원자와 거리 선이 함께 갱신됩니다. Atom indices는 zero-based입니다.
   Geometry의 선언된 atom ordering을 사용하며, 원소 순서가 다르면 계산이 차단됩니다.
   동일 원소끼리의 재배열은 원소 목록으로 판별할 수 없습니다. 명시적 mapping은 Python API에서 사용할 수 있습니다.
5. **Scattering Conditions**에서 source, Enear/Efar, target element를 설정합니다.
   Target 목록은 구조에 실제 포함된 원소입니다. 선택된 원소의 nominal edge와 Enear offset을 표시합니다.
   Target element는 pair 분류 기준이며 모든 원자의 인자가 total D(q)에 포함됩니다.
6. **q Scan**에서 grid를 설정합니다. 기본 Enear=13.45 keV, Efar=12.00 keV, q=0.20–6.00 Å⁻¹,
   step=0.02입니다. 양쪽 에너지에서 유효한 동일 q를 사용합니다. **Advanced settings**에서
   Fast 또는 High precision과 비교 소스를 설정할 수 있습니다.
7. **Calculate molecular scattering**을 누르면 D(q), pair-class 곡선 및 Numerical Validation이 표시됩니다.
   네 intensity와 두 single-energy ΔI, 검증 상세, atomic pair 거리와 분류는 접힌 영역에서 확인할 수 있습니다.
   Atomic Pair Analysis의 필터와 |Δr| 정렬은 표시만 바꿉니다. 전체 CSV는 모든 pair를 포함합니다.
8. **Enable Path Evolution**을 켜고 한 파일·job·branch의 All points, Selected range, 또는 Custom points를 선택합니다.
   현재 Pump-off를 고정하고 동일한 scattering 조건으로 각 Pump-on에서 D(q)를 계산합니다.
   검증된 좌표 또는 frame index의 heatmap과 CSV/JSON을 제공하며 프레임별 실패를 기록합니다.
   이 좌표는 정적 구조 경로를 나타냅니다.
   Heatmap에 마우스를 올리면 원래 point 번호와 좌표, q, D 및 현재 3D 원자쌍의 거리와 Δr이 표시됩니다.
   Δr은 해당 구조의 거리에서 고정 Pump-off 구조의 거리를 뺀 값입니다. 원자 선택을 바꾸면
   저장된 D(q)는 재사용하고 tooltip과 CSV/JSON의 거리 정보만 갱신합니다.

Geometry와 scattering 입력이 바뀌면 이전 결과와 다운로드가 숨겨집니다. Energy profile 표시 단위,
카메라 및 pair 필터는 scattering 재계산을 요구하지 않습니다.

### Precision

- `standard`: native factors, chunked NumPy kernels, native extended accumulator.
  Linux에서는 보통 64-bit mantissa long double이지만 Windows의 long double은 다를 수 있습니다.
  dtype 이름만으로 IEEE binary128 precision이라고 해석하면 안 됩니다.
- `high`: **65 decimal digits four-intensity arithmetic**. Float64 f0/f′/f″ components와
  coordinates/q를 정확히 승격한 뒤 complex factors, distances, sine, 네 I와 두 subtraction을 계산합니다.
  큰 intensity의 cancellation 검증에는 이 모드를 사용하세요. 원본 데이터의 physical precision을 늘리는 것은 아닙니다.
- Primary D는 언제나 `(I_on_near−I_off_near)−(I_on_far−I_off_far)`입니다.
  Pair identity로 대신 계산하거나 silent fallback하지 않습니다.
- GUI는 independent pair identity와 discrepancy를 표시하며 기준 미달 시 high precision 사용을 안내합니다.
  High precision JSON metadata에는 **각각의 네 intensity의 긴 decimal strings**도 포함합니다.
  일반 화면/JSON numeric views는 표시·serialization precision으로 반올림될 수 있습니다.

### Actual Gaussian evidence / known limitations

제공된 실제 Gaussian 16 파일을 원래 확장자 그대로 검증했습니다.

| File | 실제 추출 결과 |
|---|---|
| `opt.out` | 31 frames, 30 atoms; Optimization job + 내부 Link1 frequency/single-point job; verified energies 31 |
| `scan.out` | 2,128 frames, 28 atoms; 228 scan points 중 converged endpoints 225, unconverged endpoints 3 |
| `irc.out` | 138 predictor/corrector frames + accepted CURRENT STRUCTURE endpoints 92; reverse direction / native signed coordinate 보존 |

Scan의 unconverged point는 zero-based 93/159/203 (Gaussian numbering 94/160/204)입니다.
이 파일에서는 cclib `scancoords`가 비어 있으므로 printed `on scan point`와 optstatus/convergence를
결합해 endpoint를 대응시킵니다. 225개의 optimized endpoints를 228 summary energies에 순서대로 붙이지 않습니다.

IRC에서 cclib의 coordinates 138개와 SCF energies 137개는 단순 zip하지 않습니다.
Unique position-verified energy만 기록합니다. 제공 파일의 accepted endpoints 92개에는
정확히 일치하는 evaluated SCF geometry가 없어 **verified energy는 missing**입니다.
Raw corrected endpoint energy는 unit-unverified evidence로 별도 보존하고 profile에서 명시적으로 표시합니다.
마지막/첫 geometry를 TS라고 가정하지 않습니다. 출력에 없는 checkpoint TS coordinates를 복원하지 않습니다.

추가 실제 공개 cclib samples로 SP, converged/failed Optimization, relaxed/unrelaxed Scan,
forward IRC, real Cartesian input 및 실제 Z-matrix rejection을 검사했습니다.
Synthetic output fixtures를 실제 Gaussian compatibility 근거로 사용하지 않았습니다.

Z-matrix/ONIOM/ghost-center input, checkpoint-dependent `.gjf/.com`, `.fchk` 및
state-dependent electronic scattering factors는 지원하지 않으며 오류/범위 제한을 명시합니다.
Shared neutral-atom geometry-only model에서만 self cancellation을 사용합니다.

메모리/작업 제한: 최대 2,000 atoms, 10,000 q points, parser input 64 MiB;
chunked pair/q evaluation, per-pair curve 2 million values, high-precision atom²×q 2 million,
path 최대 1,000 frames 및 atom²×q×frame 100 million입니다. 한도를 넘으면 명시적으로 차단합니다.

## Tests / frozen references

```bat
python -m pytest -q -ra
```

Full scientific validation에는 별도 외부 reference가 필요합니다. Frozen Phase 2 bundle이나
제공된 큰 Gaussian outputs는 application release/Git history에 포함하지 않았습니다.

```bat
set ATRXL_TEST_DATA=C:\testdata\atrxl-v2
set ATRXL_PHASE2_REFERENCE_DIR=C:\testdata\phase2\ATRXL_Phase2_Precision_Refinement
python scripts/fetch_gaussian_samples.py "%ATRXL_TEST_DATA%\public"
python -m pytest -q -ra
```

`ATRXL_TEST_DATA\user\`에 원래 `opt.out`, `irc.out`, `scan.out`을 보관합니다.
Phase 2 분할 archive는 `.z01`–`.z04`와 마지막 `.zip`을 같은 폴더에 두고 7-Zip 등으로
압축을 풀어야 합니다. Linux에서는 `zip -s 0 original.zip --out joined.zip` 후 extraction할 수 있습니다.
원본 `SHA256SUMS.txt`를 먼저 검증하며 reference generator를 실행해 원본을 덮어쓰지 마세요.
외부 reference가 없는 환경에서는 해당 테스트가 SKIP됩니다. 각 릴리스의 실제 실행 범위는 검증 보고서에 기록합니다.

Frozen original Float64 outputs와 refined mp65 artifact는 별도 버전으로 유지합니다.
v2.0 검증에서는 144개 mp65 곡선의 42,048개 값을 재계산해 비교했습니다.
Non-null L2 relative 1e−10 및 near-zero absolute 1e−9 e² 기준은 v2.0.4에서도 적용합니다.

v2.0.4 검증은 [ATRXL_Calculator_v2_0_4_Validation.md](ATRXL_Calculator_v2_0_4_Validation.md)에 기록했습니다.
기존 분자 엔진의 frozen-reference 검증은 [ATRXL_Calculator_v2_Validation.md](ATRXL_Calculator_v2_Validation.md)를 참조하세요.
방법론: [Molecular_Methodology_v2.md](docs/Molecular_Methodology_v2.md).
실제 로그: `results/v2.0/logs/`. 원본 Phase 1 및 v1.1 reports/logs는 그대로 보존되어 있습니다.

## Python API

```python
from pathlib import Path
import numpy as np
from atrxl.gaussian_parser import parse_geometry
from atrxl.debye import debye_intensity
from atrxl.difference import double_difference, path_evolution
from atrxl.pair_analysis import pair_analysis

frames = parse_geometry(Path('scan.out'))
endpoints = [f for f in frames if f.metadata.get('role') == 'scan_endpoint']
q = np.linspace(0.2, 6.0, 291)
I = debye_intensity(endpoints[0], q, 12.0)
D = double_difference(endpoints[0], endpoints[-1], q, 13.45, 12.0, precision='high')
pairs = pair_analysis(endpoints[0], endpoints[-1], q, target_element='Br')
```

위 scientific modules는 Streamlit 없이 import·실행할 수 있으며 Gaussian을 실행하지 않습니다.

## Phase 3 development

The Stage 1 Python inverse core is available on the v3.0.0 development branch.
See the [inverse API and frozen benchmark guide](docs/Inverse_Stage1_API.md).

See the [Stage 2 advanced analysis API](docs/Advanced_Stage2_API.md) for joint
energy fitting, competing structural models, mismatch analysis, and validation.

## Stage 3 검증

[최종 검증 보고서](ATRXL_v3_Stage3_Final_Report.md) · [릴리스 판정](ATRXL_v3_Final_Release_Gate.md) · [변경 기록](CHANGELOG.md)
