# A-TRXL Calculator v3.0.0 · 최종 릴리스 판정

| 검토 항목 | 판정 |
| --- | --- |
| Stage 1 구현 | PASS |
| Stage 1 과학 검증 | PASS · 동결 복원 및 Jacobian/SVD 재실행 |
| Stage 2 구현 | PASS |
| Stage 2 과학 검증 | PASS · 동결 Step 3.5–3.7 재실행 |
| Stage 3 GUI 구현 | PASS |
| Stage 3 end-to-end | PASS · Chromium 실제 실행 및 AppTest |
| Phase 1–3 가용 회귀 | PASS · 917 통과, 실패 0, 기존 156 건너뜀 |
| 전체 historical 회귀 | PARTIAL PASS · 과거 원본 fixture 156개 |
| 설치와 패키징 | PASS · 새 Python 3.12 환경에 wheel 설치 및 앱 시작 |
| 플랫폼 | Linux PASS · Windows 네이티브 실행 미검증 |
| 릴리스 준비 | 검토 가능 · 사용자 승인 후 정식 릴리스 판단 |

Phase 3의 과학적 결론은 기존 연구 보고서와 동일한 범위에서 해석한다.
이 소프트웨어는 isotropic coherent Debye 모델, neutral-atom 산란, 제한된 Cartesian
기하와 국소 식별성에 관한 수치 결과를 제공한다. 실험 공분산 및 신뢰구간과
A-TRXL의 실험적 우월성은 이 검증의 평가 범위 밖이다.

기존 개발 브랜치의 검증 보고서와 GUI를 사용자가 검토한 후 정식 릴리스 여부를 결정한다.
[Stage 3 최종 검증](ATRXL_v3_Stage3_Final_Report.md)
