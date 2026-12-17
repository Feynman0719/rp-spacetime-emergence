# 양자상태·반사양성성 기반 시공간 창발 연구

[English README (README.md)](README.md) · [1–5부 통합본 PDF](final-I-V/Integrated-I-V.pdf) · [제6부 A (PDF)](goal6-local-algebras/Technical-VI.pdf) · [제6부 B (PDF)](goal6b-intrinsic-letters/Technical-VI-B.pdf) · [Lean 4 형식증명](#lean-4-형식증명) · [가정 및 한계](ASSUMPTIONS_AND_LIMITS.md)

**핵심 질문:** *주어진 관측 기록과 양자상태의 양성성에서 어떤 최소 비교 조건을 만족하면 시공간 대칭($SO^+(1,3)$, $O(4)$), 공간 차원, 스핀–통계, 국소 대수망(AQFT)이 결정되는가—그리고 정확히 어디서 막히는가?*

이 저장소는 1–5부 통합 확정판(**`final-I-V` v1.0**), **제6부 A**(`goal6-local-algebras`, 유계 이중원뿔 비자명성과 내재적 차원), **제6부 B**(`goal6b-intrinsic-letters`, 물리적 관측량의 내재적 선택), 그리고 총 **568개 정리의 Lean 4 형식검증**을 수록합니다.

---

## 저장소 구성

| 폴더 | 수록 내용 | 검증 상태 |
|---|---|---|
| [`final-I-V/`](final-I-V/README.md) | 1–5부 통합 확정판 (`v1.0`): 독서용(71쪽), 통합본(523쪽), 부별 PDF 5권, LaTeX 원문, 정리 색인, 가정 대장, 감사 보고서, 원문 대조표 | SHA-256 `64/64` 통과, 독립 재빌드 PDF `7/7` 일치 |
| [`lean-I-V/`](lean-I-V/README.md) | Lean 4.36.0 + Mathlib 기반 **124개 정리** (제5부 승계 34개 + 신규 90개) | `sorry` 0개, 사용자 공리 0개, `#print axioms` `177/177` 통과, 커널 재검증 `8/8` 통과 |
| [`goal6-local-algebras/`](goal6-local-algebras/README.md) | **제6부 A:** 이중원뿔 비자명성·공동 순환성(`A1`) 및 내재적 차원 불변량(`A2`), 기술 논문(78쪽), 요약본(11쪽), 외부 정리 가설 대조표, Python 검산, **Lean 4 정리 120개** | Python 19묶음(`416`행) 통과, Lean 20모듈 `120/120` 통과, SHA-256 `101/101` 일치 |
| [`goal6b-intrinsic-letters/`](goal6b-intrinsic-letters/README.md) | **제6부 B:** 순수 $(\mathcal{H}, H, \omega)$ 한계(`B1`), 탐침 응답 재구성 및 스펙트럼 조건(`B2`), `U.6` 갱신(`B3`), 기술 논문(112쪽), 요약본(16쪽), Python 검산, **Lean 4 정리 324개** | Python 69묶음(`1,378`행) 통과, Lean 38모듈 `324/324` 통과, SHA-256 `181/181` 일치 |
| [`goal7-boost-relaxation/`](goal7-boost-relaxation/README.md) | **제7부:** 제6부 A 의존성 사다리(`96`개 명제), 잔여군 분류 $U=U_0 R$ 및 $\|V_W(r)-I\|<2$ 강성 정리, Borchers 수준 유계 차원 복원, 5대 모형 Markov/핵성 판정, `(L)` 분해, **Lean 4 보조정리 23개** | Python 유한 검증 통과, Lean 3모듈 `23/23` 통과, SHA-256 `61/61` 일치 |

---

## 1–6부 연구 요약

| 부 | 문서 | 주요 결과 및 경계 |
|---|---|---|
| **공통부 U** | [통합본 2–10쪽](final-I-V/Integrated-I-V.pdf#page=2) | 콤팩트성(`U.2`), 비가환 C*-대수 제곱근 오차(`U.3`), 이진 검정 거리 및 시간 합성(`U.4`, `U.4b`), 등급 대수 확장(`U.5`), 접촉항 반례(`U.5b`), 조건부 종합(`U.6`). |
| **제1부** | [Part-01-I.pdf](final-I-V/Part-01-I.pdf) | 유클리드 $B_4$ 반사양성성(RP) $\to$ 연속 $O(4)$ 회전 공변성 및 공통 인과 원뿔; KL 연속 스펙트럼, 비일치 4점 함수 등방성, 접촉항 및 Carleman 경계 규명. |
| **제2부** | [Part-02-II.pdf](final-I-V/Part-02-II.pdf) | $B_4$ 중심 부호 축소 $32\to 2$ ($\Theta_n^2 = +I$, $\kappa = \pm 1$), 자유장 잘못된 통계 배제, 관측량·모듈러 데이터만으로는 상대국소성 미결정(No-Go), $S_4/S_6$·$C_G(H)=\{1\}$·DHR 조건부 연결. |
| **제3부** | [Part-03-III.pdf](final-I-V/Part-03-III.pdf) | 반측 모듈러 포함(HSMI) 기반 시공간 창발: 차원 공식 $d = 1 + \operatorname{rank} R$, $SO^+(1,3)$ 공변성, 전 초평면 RP, Dirac/Weyl/Proca/Maxwell 국소 근사열 유도. |
| **제4부** | [Part-04-IV.pdf](final-I-V/Part-04-IV.pdf) | 유한 격자/텐서곱 분할의 한계: 임계 누출 포화 $\delta_N(t)\to 1$, 비가환 극한 순서 분리, DPI/SSA/Markov 포화의 불충분성 규명. |
| **제5부** | [Part-05-V.pdf](final-I-V/Part-05-V.pdf) | 공간 분할 없는 시간 기록 대수 $\mathcal{M}_a=\{X(t):t>a\}''$ + Paley–Wiener 조건으로 $\mathrm{III}_1$·진성 HSMI 동시 유도, 복소구조 3경로, 다중 방향 최적 상수($256/567$, $128/21$), Longo–Morinelli–Rehren 무한 스핀 이중원뿔 반례(`V.5c`). |
| **제6부 A** | [Technical-VI.pdf](goal6-local-algebras/Technical-VI.pdf) · [요약](goal6-local-algebras/K-VI.pdf) | 유질량 Lechner 변형 $B(O)=\mathbb{C}I$ 반례(정리 2.5); 단일 준비 비용 $J_1$ 필요충분조건(정리 3.12–3.13); 3쌍 대향 쐐기 무한 스핀 검출(정리 4.13); 라벨 없는 내재적 차원 $d_B, d_\omega, d_\Delta=v_\Delta/2=d, d_W$(정리 7.8, 7.11); 4D 헬리시티 탑 vs 6D 스칼라 단일 시간축 동형(정리 11.12). |
| **제6부 B** | [Technical-VI-B.pdf](goal6b-intrinsic-letters/Technical-VI-B.pdf) · [요약](goal6b-intrinsic-letters/K-VI-B.pdf) | 순수 $(\mathcal{H}, H, \omega)$에서의 내재적 선택 불가능성(`B1`: 정리 2.2, 2.5–2.11); 탐침 응답 복원 및 연속 스펙트럼 필요충분성(정리 4.1, 4.33); 평행 두 시간축 구별(정리 5.2); 정지 쐐기 생성 동치 `(RG)` $\iff E_{\mathrm{loc}}=1$(정리 8.7); 무리수 시각 C4 검출 및 랭크 1 섭동 반례(정리 11.5–11.8). |
| **제7부** | [Technical-VII.pdf](goal7-boost-relaxation/Technical-VII.pdf) · [요약](goal7-boost-relaxation/K-VII.pdf) · [의존성표](goal7-boost-relaxation/DEPENDENCIES.md) | 제6부 A의 `W`/`GMA`/`Borchers` 의존성 전수 분류; 잔여군 분해 $U=U_0 R$ 및 $\|V_W(r)-I\|<2\implies$ 정확한 BW 강성; 유계 차원 복원(6-A §7)의 Borchers 수준 완화; 5대 모형 Markov/핵성 비교; `(L)`의 $K_1=\mathcal{H}$ vs. $K_\infty=\mathcal{H}$ 분리. |

---

## Lean 4 형식증명

세 Lean 4 프로젝트 모두 **Lean 4.36.0** + **Mathlib**(`fc4f59e577feb1a4956671bc04ac18aaaf8cd842`)에서 `-DautoImplicit=false -DwarningAsError=true`로 컴파일되었으며, `sorry`/`admit`/사용자 공리 **0건**, 표준 공리 3종(`[propext, Classical.choice, Quot.sound]`)만 사용합니다.

- **[`lean-I-V`](lean-I-V/PROOF_MAP.md):** **124개 정리** (외부 계약은 [Tier3Interfaces.lean](lean-I-V/LeanIV/Tier3Interfaces.lean)에 격리, `NSV`는 `LeanIV.verifiedNSV`로 증명)
- **[`goal6-local-algebras/lean`](goal6-local-algebras/lean/PROOF_MAP.md):** 20개 모듈, **120개 정리**
- **[`goal6b-intrinsic-letters/lean`](goal6b-intrinsic-letters/lean/PROOF_MAP.md):** 38개 모듈, **324개 정리**
- **[`goal7-boost-relaxation/lean`](goal7-boost-relaxation/lean/PROOF_MAP.md):** 3개 모듈, **23개 보조정리**
- **합계:** **591개 정리·보조정리** 기계 검증 완료 (무한차원 연산자대수·연속체 해석 논증은 논문 증명으로 남습니다).
