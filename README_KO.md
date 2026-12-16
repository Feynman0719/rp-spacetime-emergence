# 양자상태·반사양성성 기반 시공간 창발 연구

[English README (README.md)](README.md) · [통합본 PDF (523쪽)](final-I-V/Integrated-I-V.pdf) · [독서용 본문 PDF (71쪽)](final-I-V/Reading-I-V.pdf) · [Lean 4 형식증명](lean-I-V/README.md) · [가정 및 한계](ASSUMPTIONS_AND_LIMITS.md)

**핵심 질문:** *주어진 관측 기록과 양자상태의 양성성에서 어떤 최소 비교 조건을 만족하면 시공간 대칭($SO^+(1,3)$, $O(4)$), 공간 차원, 스핀–통계, 국소 대수망(AQFT)이 결정되는가—그리고 정확히 어디서 막히는가?*

이 저장소는 1–5부 통합 확정판(**`final-I-V` v1.0**)과 통합 Lean 4 형식증명 프로젝트(**`lean-I-V`**)를 수록합니다.

---

## 저장소 구성

| 폴더 | 수록 내용 | 검증 상태 |
|---|---|---|
| [`final-I-V/`](final-I-V/README.md) | 1–5부 통합 확정판 (`v1.0`): 독서용(71쪽), 통합본(523쪽), 부별 PDF 5권, LaTeX 원문, 정리 색인, 가정 대장, 감사 보고서, 원문 대조표 | SHA-256 `64/64` 통과, 독립 재빌드 PDF `7/7` 바이트 일치 |
| [`lean-I-V/`](lean-I-V/README.md) | Lean 4.36.0 + Mathlib 기반 **124개 정리** 기계 검증 (제5부 승계 34개 + 공통부 U·1–5부·연결부 신규 90개) | `sorry` 0개, 사용자 공리 0개, `#print axioms` `176/176` 통과, 커널 재검증 `8/8` 통과 |

---

## 1–5부 연구 요약 (`final-I-V`)

| 부 | 문서 | 주요 결과 및 경계 |
|---|---|---|
| **공통부 U** | [통합본 2–10쪽](final-I-V/Integrated-I-V.pdf#page=2) | 콤팩트성(`U.2`), 비가환 C*-대수 제곱근 오차(`U.3`), 이진 검정 거리 및 시간 합성(`U.4`, `U.4b`), 등급 대수 확장(`U.5`), 접촉항 반례(`U.5b`), 조건부 종합(`U.6`). |
| **제1부** | [Part-01-I.pdf](final-I-V/Part-01-I.pdf) | 유클리드 $B_4$ 반사양성성(RP) $\to$ 연속 $O(4)$ 회전 공변성 및 공통 인과 원뿔; KL 연속 스펙트럼, 비일치 4점 함수 등방성, 접촉항 및 Carleman 경계 규명. |
| **제2부** | [Part-02-II.pdf](final-I-V/Part-02-II.pdf) | $B_4$ 중심 부호 축소 $32\to 2$ ($\Theta_n^2 = +I$, $\kappa = \pm 1$), 자유장 잘못된 통계 배제, 관측량·모듈러 데이터만으로는 상대국소성 미결정(No-Go), $S_4/S_6$·$C_G(H)=\{1\}$·DHR 조건부 연결. |
| **제3부** | [Part-03-III.pdf](final-I-V/Part-03-III.pdf) | 반측 모듈러 포함(HSMI) 기반 시공간 창발: 차원 공식 $d = 1 + \operatorname{rank} R$, $SO^+(1,3)$ 공변성, 전 초평면 RP, Dirac/Weyl/Proca/Maxwell 국소 근사열 유도. |
| **제4부** | [Part-04-IV.pdf](final-I-V/Part-04-IV.pdf) | 유한 격자/텐서곱 분할의 한계: 임계 누출 포화 $\delta_N(t)\to 1$, 비가환 극한 순서 분리, DPI/SSA/Markov 포화의 불충분성 규명. |
| **제5부** | [Part-05-V.pdf](final-I-V/Part-05-V.pdf) | 공간 분할 없는 시간 기록 대수 $\mathcal{M}_a=\{X(t):t>a\}''$ + Paley–Wiener 조건으로 $\mathrm{III}_1$·진성 HSMI 동시 유도, 복소구조 3경로, 다중 방향 최적 상수($256/567$, $128/21$), Longo–Morinelli–Rehren 무한 스핀 이중원뿔 반례(`V.5c`). |

주요 색인·감사 문서 (`final-I-V/`):
- [PROOF_INDEX.md](final-I-V/PROOF_INDEX.md) — 전체 378개 증명 환경 및 명제 색인
- [ASSUMPTIONS.md](final-I-V/ASSUMPTIONS.md) — 가정 및 외부 입력 대장
- [AUDIT_REPORT.md](final-I-V/AUDIT_REPORT.md) — 교차심사 반영 및 정합성 감사 보고서
- [CITATION_CHECK.md](final-I-V/CITATION_CHECK.md) — 주요 인용 원문 대조 (de Jeu, Qiu, NSV, Araki–Zsidó, Guido–Longo, LMR)

---

## Lean 4 형식증명 (`lean-I-V`)

**Lean 4.36.0** + **Mathlib**(`fc4f59e577feb1a4956671bc04ac18aaaf8cd842`) 환경에서 검증했습니다.

- **총 124개 정리** (기존 제5부 34개 승계 + 신규 90개: `Common`, `Part1`–`Part5`, `Bridge`), 오류/경고 **0**, `sorry`/`admit`/사용자 정의 공리 **0**.
- 감사 대상 선언 전체의 공리 의존성은 표준 공리 `[propext, Classical.choice, Quot.sound]`(또는 그 부분집합)뿐입니다.
- 무한차원 모듈러 이론·해석학적 외부 정리(`TT`, `BOR`, `AZ`, `GL`, `LMR`, `DeJeu`, `Stinespring`, `StateDuality`, `Pinsker`)는 [Tier3Interfaces.lean](lean-I-V/LeanIV/Tier3Interfaces.lean)에 명시적 구조체로 격리했으며, 비엄격 NSV 전파 부등식은 직접 증명하여 `LeanIV.verifiedNSV`로 충족했습니다.
- 논문 정리와 Lean 선언의 1:1 대응표는 [PROOF_MAP.md](lean-I-V/PROOF_MAP.md), 전체 검증 기록은 [lean-verification.log](lean-I-V/lean-verification.log)에서 확인할 수 있습니다.

### Lean 빌드 및 공리 검사 재현

```sh
cd lean-I-V
LEAN_NUM_THREADS=2 lake build
lake env lean -j2 -DwarningAsError=true -DautoImplicit=false qa/AxiomAudit.lean
```
