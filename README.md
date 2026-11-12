# A-TRXL Calculator v2.0.0 — Debye Scattering & Double Difference

기존 Single-point W/ΔW, Energy Scan, q Scan, Source Comparison을 유지하고,
Gaussian molecular geometries에서 coherent Debye intensity와 pump-on/off
four-intensity double difference를 계산하는 독립 모듈 및 GUI workspace를 추가했습니다.
**Source factors는 neutral independent atoms이며, 실험 intensity calibration·SNR·photochemical dynamics 모델은 아닙니다.**

## Windows / Anaconda Prompt 설치

GitHub의 `atrxl-calculator-v2.0` development branch를 선택해 내려받거나 clone한 뒤,
`app.py`가 있는 경로에서 실행합니다. 공백·Unicode·OneDrive 경로는 따옴표로 묶으세요.

```bat
cd /d "C:\Users\사용자\OneDrive\연구\A-TRXL-Calculator"
conda create -n atrxl-v2 python=3.12 pip -y
conda activate atrxl-v2
python -m pip install -r requirements.txt
python -m pip install --no-deps -e .
python -m pip check
streamlit run app.py
```

일반 local desktop에서 Streamlit이 브라우저를 엽니다. 자동으로 열리지 않으면 터미널의
Local URL을 여세요. 종료는 Ctrl+C입니다. 업데이트 후에는 실행 중인 서버를 종료하고 다시 실행합니다.
포트 충돌은 `streamlit run app.py --server.port 8503`으로 해결할 수 있습니다.

실제 테스트 환경은 **Linux / Python 3.12.14**입니다. Windows 실행 또는 Python 3.14.6 실행을
검증했다고 주장하지 않습니다. cclib 1.8.1, mpmath 1.4.1, periodictable 2.1.0을 추가했으며
XrayDB 4.5.8, 기존 atomic source tables/provenance/Phase 1 reference는 유지합니다.

## Atomic workspaces (v1.1 유지)

Calculator에서 source별 92종 neutral elements, A/B 선택, distinct W/ΔW mode,
독립적인 Energy/q Scan 및 CSV/JSON/PNG 다운로드를 계속 사용할 수 있습니다.
Source Comparison은 full Henke/NIST 및 명시적 legacy Br-only 비교를 유지합니다.
기존 domain/no-extrapolation policy와 q/(4π) 규칙을 변경하지 않았습니다.
상세 atomic 사용법: [보존한 v1.1 안내](docs/Atomic_Workspaces_v1_1.md).

## Debye Scattering & Double Difference 사용법

1. Workspace에서 **Debye Scattering & Double Difference**를 선택합니다.
2. `.out`, `.log`, Cartesian `.gjf`/`.com`, 또는 `.xyz`를 업로드합니다.
   `.out`을 `.log`로 바꿀 필요가 없습니다. Gaussian을 실행하거나 optimize하지 않습니다.
   여러 파일은 누적하여 유지되므로 파일을 교체하려면 uploader 목록에서 이전 파일을 제거하세요.
3. **Scan / IRC Explorer**의 job/frame/type/convergence/energy/unit/coordinate/warnings를 확인합니다.
   기본 선택 목록은 verified optimized/scan/IRC endpoints와 single-point/Cartesian frames입니다.
   중간 optimization/corrector frame 또는 unconverged frame은 checkbox로 명시적으로 포함할 수 있습니다.
4. Energy profile의 point를 선택하면 target frame이 바뀝니다. 서로 다른 energy units/evidence는
   별도 selector로 구분하며 임의 변환하지 않습니다. Scan 변수와 IRC reaction coordinate도 구분합니다.
5. **Reference = pump-off**, **Target = pump-on**을 선택합니다.
   서로 다른 파일이나 같은 Scan/IRC의 frame 모두 같은 engine을 사용합니다.
6. Atom count/element order가 다르면 차단합니다. 순서가 다르다면 target의 index를 reference 순서에
   대응시키는 **zero-based JSON permutation**을 입력합니다. 예: `[1,0,2]`.
   같은 원소끼리의 순서 변경은 원소 목록만으로 검출할 수 없으므로 declared ordering 책임을 명시합니다.
   자동 RMSD/element permutation matching은 하지 않습니다.
7. 3D reference/target과 zero-based atom labels, 선택 pair의 두 거리 및 Δr을 확인합니다.
   표시 bond는 1.2×summed covalent radii에 의한 시각화일 뿐입니다. Debye에는 **모든 i<j pairs**가 들어갑니다.
8. Default Enear=13.45 keV, Efar=12.00 keV, q=0.20–6.00 Å⁻¹, step=0.02입니다.
   모든 원소의 source-domain intersection과 excluded edge/interpolation intervals를 적용합니다.
9. **Calculate molecular scattering**을 누르면 네 I(q,E), 두 ΔI, D(q), pair classes,
   선택 pair contributions 및 선택 source comparison을 표시합니다.
10. **Path evolution**은 하나의 reference를 고정하고 선택 frame들에 같은 engine을 적용합니다.
    D(q) curves, q–frame heatmap과 frame-ID mapping을 제공합니다.
    Frame/IRC coordinate는 실험 pump–probe time이 아닙니다.

입력이나 geometry가 바뀌면 기존 결과는 숨기고 재계산을 요구합니다. Invalid enabled inputs로
실패하면 새 결과/export를 남기지 않습니다. 표준 CSV/JSON, metadata, PNG 및 path mapping을
다운로드할 수 있으며 네 intensity와 실제 primary subtraction을 함께 보존합니다.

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
Reference가 없는 fresh clone에서는 해당 external tests가 **명시적으로 SKIP**됩니다.
그 실행을 full validation PASS로 해석하면 안 됩니다. 이번 작업의 실제 full run은 모든 reference가 있는 상태입니다.

Frozen original Float64 outputs와 refined mp65 artifact는 별도 버전으로 유지합니다.
새 engine은 144 mp65 curves ×292 q =42,048 values를 실제 재계산해 비교했으며,
non-null L2 relative 1e−10 / near-zero absolute 1e−9 e² 기준을 유지했습니다.

검증 보고서: [ATRXL_Calculator_v2_Validation.md](ATRXL_Calculator_v2_Validation.md).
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
