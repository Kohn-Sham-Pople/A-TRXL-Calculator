# A-TRXL Calculator v3.0.2 검증 보고서

기준 커밋은 `1ce0a513b0cf22953e8381d6ee7c15adbb6b66ff`다. 확인 당시 `main`에는
v3.0.1 기준 커밋이 포함되어 있지 않아 해당 커밋에서 `atrxl-calculator-v3.0.2`를 시작했다.
구현 커밋은 `81960b28f2ef4f10600f7c1ee2a7acfead030d8b`다.
내보내기에서 원자 산란 인자 출처를 유지하는 수정은
`98c0b59d876fa459d33509400b52ab55ef156872`에 포함했다.

**판정** · GUI, 관측 전달, Windows x64 CI 및 과학 회귀를 통과했다.
사용자 PC에서 신고한 원래 예외의 정확한 호출 지점은 미확정이다.

## 사용자 피드백

| 항목 | 구현과 검증 | 판정 |
| --- | --- | --- |
| 1. 관측 입력 | Molecular Workspace와 External CSV 두 입력만 표시한다. 공개 Br₂ 벤치마크 및 검증용 함수는 보존했다. | PASS |
| 2. Inverse 화면 | Observation & Reference, Candidate Search, Structure Fitting 세 탭으로 재구성했다. 후보 탐색은 변위 정의 없이 실행하고 XYZ를 내보낼 수 있다. | PASS |
| 3. Pair Distance Displacement | 원자 쌍과 움직일 끝점을 지정한다. 기존 bonded·nonbonded 레지스트리와 세 끝점 설정에서 좌표, 신호, Jacobian이 일치했다. | PASS |
| 4. 고정 변위 | Optimize와 Fix를 분리했다. Fix는 고정 진폭만 표시하며 해당 진폭을 자유 변수에서 제외한다. | PASS |
| 5. 같은 화면에서 피팅 | 변위, 범위, 여기 분율, 실행 및 주요 결과를 Structure Fitting에 배치했다. 편집은 실행 시 바로 적용된다. | PASS |
| 6. Windows 수치 호환성 | Windows x64에서 같은 이름을 표시하는 두 dtype과 NumPy의 거부 조건을 확인했다. NumPy 2.5.4·2.5.5에서 후보·고정/자유 p 피팅, SVD 및 내보내기를 통과했다. 첨부 구조는 Linux에서 실행했다. | Windows CI PASS · 사용자 오류 호출 지점 미확정 |
| 7. 다중 에너지 | 분자 산란에서 에너지별 I_off, I_on, ΔI를 계산한다. 모든 관측을 전달하고 공통 물리적 q에서 1E–4E를 비교했다. 2E와 6E도 실제 앱 엔진으로 실행했다. | PASS |
| 8. Model Mismatch | 사용자 GUI에서 제거했다. Step 3.7의 과학 백엔드와 동결 23개 사례를 재검증했다. | PASS |
| 9. Competing Models | 별도 화면, holdout·약한 방향·Br 전용 제어를 일반 GUI에서 제거했다. Step 3.6의 과학 백엔드와 동결 77개 피팅을 재검증했다. | PASS |

## Windows 진단

GitHub Actions의 Windows Server 2025 x64, Python 3.12.10, SciPy 1.18.1에서 NumPy
2.5.4와 2.5.5를 각각 실행했다. 이름이나 바이트 수만으로는 다음 두 타입을 판별할 수 없다.

| Windows 배열 | dtype.name | dtype.type | dtype.num | itemsize |
| --- | --- | --- | ---: | ---: |
| 네이티브 binary64 | float64 | float64 | 12 | 8 |
| Windows longdouble | float64 | longdouble | 13 | 8 |

Windows 테스트에서는 `np.linalg.svd`에 두 번째 배열을 직접 넘겼을 때
`array type float64 is unsupported in linalg` 오류를 재현했다. NumPy의 타입 판정은
`dtype.type`을 사용한다. 일반 `np.eye(2, dtype=np.float64)`의 SVD가 성공하는 것과
양립한다. 후보 탐색은 각 후보의 p를 스칼라 투영으로 구하며, 연속 피팅은 multistart가
끝나면 선택된 해의 Jacobian과 SVD를 계산한다. 이 차이는 보고된 시점과 일치한다.

Inverse 배열 경계는 `dtype.type is np.float64`를 확인하고, 필요할 때 네이티브 float64
버퍼로 복사한다. 기존 스케일링·SVD·TRF·허용 오차와 Phase 2 longdouble 및 mp65 누적은
그대로 사용한다. 계산 중 타입 또는 선형대수 오류가 발생하면 터미널에 traceback과 dtype
정보를 기록한다. 실행 중인 Streamlit 프로세스의 Python 및 라이브러리 정보는
**Advanced optimizer settings → Download runtime diagnostics**에서 확인할 수 있다.

사용자의 Windows 터미널 traceback을 확보하지 못해 원래 실패의 정확한 호출 지점은
확정할 수 없다. 첨부된 두 Gaussian 구조는 공개 CI에 복사하지 않고 Linux에서 실행했다.
v3.0.1 기준의 Linux 실행도 완료되어 원래 Windows 증상이 Linux에서 재현되지 않았다.
두 Windows CI 실행은 비공개 업로드 대신 공개 구성 CBr₄ 구조를 사용했으며, 이 실행에서
고정·자유 p 후보와 피팅, 단일 에너지, 이중차분, 다중 에너지, 진단 및 앱 테스트를
통과했다.
[Windows CI 실행](https://github.com/Kohn-Sham-Pople/A-TRXL-Calculator/actions/runs/48256473490) ·
[NumPy 2.5.4 로그](results/v3.0.2/windows-numpy-2.5.4.txt) ·
[NumPy 2.5.5 로그](results/v3.0.2/windows-numpy-2.5.5.txt)

## 관측 전달 및 에너지 비교

기존 near-minus-far 경로와 네 강도 계산을 그대로 유지한다. 추가 에너지에서는 각 구조와
에너지 조합을 별도로 평가한다. 에너지별 접근 가능 및 평가 마스크를 보존하고, 사용자
대비 행은 계수가 사용되는 에너지의 공통 평가점에서 적용한다. 고정밀 대비는 mp65에서
계산한다. Inverse 전달 데이터는 Pump-off 구조와 관측 신호, 소스, 정밀도, 단위 및
마스크를 포함한다. Pump-on 좌표는 Molecular 결과에만 남는다.

비교는 실제 평가된 ΔI를 사용한다. 여러 구성에서 하나의 q 범위, 기준 구조,
변위 모델, 스케일 및 예산 가정을 공유한다. 등정밀도와 고정 총예산은 수치적 민감도
비교에 사용한다. 1E는 단일 에너지 신호이고, 다중 에너지는 raw ΔI 또는 공유 기준
대비를 선택할 수 있다. 외부 contrast-only CSV 입력도 유지한다.

첨부한 Normal CBr₄와 iso-CBr₄의 최종 수렴 구조를 Linux에서 읽었다. 13.45/12.00 keV와
q 0.10–12.16 Å⁻¹, 간격 0.02 Å⁻¹ 및 9개 multistart에서 0-based Br 1–2의 j 끝점을
이동하는 모형을 실행했다. 단일 에너지와 이중차분 각각에 대해 고정·자유 p 피팅이
완료됐고, 진단 랭크는 각각 1과 2였다. 12.00, 13.00, 13.40, 13.45 keV를 계산해
공통 q 604점에서 1E–4E 비교를 수행했다.
[v3.0.1 Linux 대조](results/v3.0.2/cbr4-baseline-linux.txt) · [v3.0.2 CBr₄ 검증](results/v3.0.2/cbr4-linux.txt)

## 브라우저 실행

Chromium 156.0.8078.79에서 첨부 구조를 직접 업로드하고, Molecular에서 4개 에너지를 계산해
Inverse로 전달했다. 변위를 정의하기 전에 자유 p 후보 탐색과 XYZ 내보내기를 실행했다.
Structure Fitting에서 실시간 변위 편집, 고정 변위 입력, 9회 multistart의 고정·자유 p 피팅,
1E–4E 비교와 내보내기를 확인했다. 작업공간 이동 뒤 저장된 두 결과의 내보내기가 일치했고,
변위 상한을 바꾸면 이전 피팅·비교 결과가 숨겨졌다. 별도 브라우저 실행에서 기존 IRC 프로필과
선택한 Cartesian 프레임의 유지도 확인했다. 6E 전달과 비교, 기존 2E 경로는 AppTest와 Windows
CI에서도 실행했다.
[첨부 CBr₄ 브라우저 로그](results/v3.0.2/browser-cbr4.txt) · [IRC 브라우저 로그](results/v3.0.2/browser-irc.txt)

공개용 구성 CBr₄ 예제에서 촬영한 화면을 제공한다. 실제 첨부 구조와 비공개 화면은 로컬에
보관했다. 사용자 흐름은 실제 브라우저에서 실행했으며 별도의 사용자 관찰 연구는 수행하지 않았다.
[후보 구조와 XYZ 내보내기](results/v3.0.2/screenshots/candidate-search.png) ·
[구조 피팅](results/v3.0.2/screenshots/structure-fitting.png) ·
[다중 에너지 비교](results/v3.0.2/screenshots/multi-energy-comparison.png) ·
[공개 예제 브라우저 로그](results/v3.0.2/browser-public.txt)

## 동결 과학 회귀

| 전체 회귀 | 통과 | 실패 | 기존 건너뜀 |
| --- | ---: | ---: | ---: |
| v3.0.1 기준 | 927 | 0 | 156 |
| v3.0.2 최종 소스 | 933 | 0 | 156 |

최종 회귀는 `98c0b59d`를 별도 디렉터리에 풀어 Python 3.12.14로 실행했다.
기존 경고 7개와 기존 skip 사유 156개를 확인했다.
[최종 회귀 로그](results/v3.0.2/pytest.txt)

| 검증 | 결과 |
| --- | --- |
| Stage 1 known/free p, 무신호 | 10/10, 4/4, 4/4 |
| Stage 1 Jacobian·SVD | 56/56, 전체 랭크 known p 13/14, free p 10/14 |
| Stage 1 Model C 조건수 | 119.0196349123 |
| Step 3.5 | 1,680개 진단, 이상적 C-only 대비 72개의 정확한 랭크 0 유지 |
| Step 3.6 | 경쟁 모델 피팅 77개, holdout 22개 |
| Step 3.7 | 불일치 시나리오 23개, holdout 7개 |

원본 참조와 임계값을 유지했다. 원본 Phase 2 ZIP의 클래스 배열 144개와 static Float64
배열 9개, 과거 Gaussian Optimization·Scan·IRC 3개는 기존 자료 부재로 건너뛴다.
[참조 무결성](results/v3.0.2/reference-integrity.txt) · [Stage 1 로그](results/v3.0.2/frozen-stage1.txt) ·
[Stage 2 로그](results/v3.0.2/frozen-stage2.txt)

## 검증 실행

```sh
export OPENBLAS_NUM_THREADS=1
export PYTHONPATH=src
export ATRXL_TEST_DATA=/path/to/gaussian-testdata
export ATRXL_GAUSSIAN_REPLACEMENT_DIR=/path/to/replacement-gaussian
export ATRXL_PHASE2_MP65_CSV=/path/to/all_42048_mp65_decimal_values.csv
export ATRXL_PHASE3_STEP34_DIR="/path/to/Step 3.4"
export ATRXL_PHASE3_STEP37_DIR="/path/to/Step 3.7"
python -m pytest -q -ra --tb=short
python scripts/validate_inverse_stage1.py "$ATRXL_PHASE3_STEP34_DIR" --output stage1.json
python -m scripts.validate_advanced_stage2 "$ATRXL_PHASE3_STEP37_DIR" --output stage2.json
python scripts/validate_cbr4.py --gaussian /path/to/off.out /path/to/on.out
python -m streamlit run app.py --server.headless true --server.port 8526 --browser.gatherUsageStats false
ATRXL_APP_URL=http://127.0.0.1:8526 ATRXL_SCREENSHOTS=/path/to/public-screens python scripts/browser_workflow_v302.py
ATRXL_APP_URL=http://127.0.0.1:8526 ATRXL_SCREENSHOTS=/path/to/private-screens python scripts/browser_workflow_v302.py --gaussian /path/to/off.out /path/to/on.out
ATRXL_APP_URL=http://127.0.0.1:8526 ATRXL_SCREENSHOTS=/path/to/private-screens python scripts/browser_workflow_v302.py --irc /path/to/irc.out
sha256sum --quiet -c SHA256SUMS.txt
```
