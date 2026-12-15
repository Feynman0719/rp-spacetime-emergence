# 반사양성성은 시간과 인과 구조를 어디까지 정하는가?

같은 진공을 보존하고 신호가 유한한 속도로 전파하는 두 장이 서로 다른 특성속도를 가질 수 있을까? **그렇다.** 두 스칼라장을 섞은 예에서 속도는 $1$과 $\sqrt{3}$이다. 그런데 같은 계에서 시간축과 $45^\circ$를 이루는 방향까지 시간 법선으로 허용하면 음의 반사 노름이 나타난다. 이 연구는 이런 반례에서 출발해, 유한 개 반사 조건으로 연속 회전 대칭을 얻는 데 필요한 가정을 추적한다.

[연구 동기](00-motivation/MOTIVATION.md) · [가정과 한계](ASSUMPTIONS_AND_LIMITS.md) · [종합 보고서 PDF](OVERVIEW.pdf) · [통합 검증 로그](verification/verify_all.log) · [데모 출력](verification/quickstart.log)

## 다섯 단계

| 단계 | 질문 | 결과와 다음 문제 |
|---|---|---|
| [00 동기](00-motivation/MOTIVATION.md) | $O(4)$ 대칭 없이 유한 방향 반사양성성만으로 무엇이 결정되는가? | OS 재구성의 회전 대칭과 반사양성성을 분리해, 유한 개 반사 조건이 공통 광속과 공변성을 강제하는 조건을 추적한다. [계획](00-motivation/revised-research-plan.md) · [전단과 반사](00-motivation/gaussian-shear-and-reflection.md) |
| [01 자유장](01-foundations-free-fields/) | 등시간 진공, 양의 에너지, 유한 전파로 생성자가 유일해지는가? | 여러 생성자와 속도에 대한 반례가 있다. 한 방향의 반사양성성도 이를 허용한다. |
| [02 2점 공변성](02-two-point-covariance/) | 한 기하에서 여러 방향을 동시에 요구하면 무엇이 달라지는가? | 유한 기약 반사군과 정칙성 조건 아래 스칼라 2점함수의 연속 회전 불변성을 얻는다. 스핀에 따라 반사 규칙이 추가된다. |
| [03 안정성과 RG](03-stability-and-rg/) | 조건이 근사적으로 성립하면 속도 차이를 제어할 수 있는가? | 반에르미트 부분과 음의 부분을 따로 측정한다. 지정한 무질량 1-loop 모형에서 속도비가 1로 수렴한다. |
| [04 고차 상관함수](04-interacting-higher-point/) | 등방적인 2점함수 위에 비등방 4점 꼭짓점이 남을 수 있는가? | N3의 영노름 검사에서 N4의 연속 질량대와 비일치점 공변성으로 이어진다. 세 점이 일치하는 접촉항에는 열린 경우가 있다. |

## 바로 실행하기

Python 3.13.2에서 검증했다. 아래는 저장소 루트에서 macOS 또는 Linux의 셸로 실행한다. 데모에는 NumPy와 SciPy가 필요하다. 통합 검증에는 SymPy와 mpmath도 사용한다.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python quickstart/demo1_multi_speed_counterexample.py
python quickstart/demo2_b4_rp_kills_anisotropy.py
python quickstart/demo3_interacting_4pt_distance.py
python scripts/verify_all.py
```

반사양성성(RP)을 검사할 때 양의 반공간에 지지된 관측량 $F_i$를 고른다. 반사와 복소켤레를 합친 연산자를 $\Theta$라 하면 $Q_{ij}=\langle(\Theta F_i)F_j\rangle$는 에르미트 양의 준정부호여야 한다. **한 개의 음의 방향은 반례가 된다.** 유한 표본이 모두 양수이면 그 시험 범위에서만 조건을 확인한 것이다.

| 독립 데모 | 무엇을 볼 것인가 |
|---|---|
| [두 속도](quickstart/demo1_multi_speed_counterexample.py) | 5B의 시간축 Gram 행렬과 3차원 방사형 펄스를 계산한다. 초기 반지름 $0.3$, 시각 $1$에서 $r=1.7$에는 두 장의 신호가 있고 $r>0.3+\sqrt3$의 표본에서는 수치 오차 수준이다. |
| [반사면 회전](quickstart/demo2_b4_rp_kills_anisotropy.py) | 느린 주모드의 양·음 접선 운동량을 짝짓는다. $45^\circ$에서 실수 대칭 행렬의 최소 고유값은 약 $-3.72\times10^{-5}$이다. 등속 대조군과 비교한다. |
| [4점과 거리](quickstart/demo3_interacting_4pt_distance.py) | [N3 영노름 행](04-interacting-higher-point/01-6C-N3/results/vertex/exact_null_rows.csv)과 [N4 거리 표](04-interacting-higher-point/02-6C-N4/results/distance/competition.csv)의 발췌값을 내장했다. N4의 $Q_{11}$은 연속 KL 적분으로 계산하고 $Q_{13}$과 $Q_{33}$의 각 항은 보관값으로 조립한다. 전체 KL 외선에서 비율이 $L=3$의 0.288에서 $L=4$의 4.166으로 커진다. |

## 독자별 읽기 순서

- **물리학자**는 [5B §1](01-foundations-free-fields/06-scalar-5B/REPORT.md)에서 질량 혼합과 두 파면을 확인한 뒤 [6A](02-two-point-covariance/01-euclidean-6/REPORT.md), [Yukawa](03-stability-and-rg/04-yukawa-rg/REPORT.md), [QED](03-stability-and-rg/05-qed-rg/REPORT.md), [N4 §3 요약](04-interacting-higher-point/02-6C-N4/RESULTS.md) 순서로 읽는다.
- **수학자**는 [6C 정리 M·F·V](02-two-point-covariance/02-6C-final/REPORT.md)의 가정을 먼저 확인하고 [아핀 계량 §1B](02-two-point-covariance/03-affine-final/REPORT.md), [N3 §§4–6](04-interacting-higher-point/01-6C-N3/REPORT.md), [N4 핵심 증명](04-interacting-higher-point/02-6C-N4/PROOF.md), [N4 전체 원고 §9.4](04-interacting-higher-point/02-6C-N4/REPORT.md)를 대조한다.
- **수치 재현자**는 세 데모를 실행한 뒤 [5B의 두 수치 방법](01-foundations-free-fields/06-scalar-5B/README.md), [6차의 각도·구적 대조](02-two-point-covariance/01-euclidean-6/README.md), [N3 독립 로그](verification/6C-N3.log), [N4 독립 로그](verification/6C-N4.log)를 확인한다.

## 17개 모듈과 재계산 안내

각 링크는 해당 모듈의 실행 안내로 연결된다. 보고서는 모듈의 REPORT.md, 보관된 표와 계산별 로그는 results/에 있다.

- **01**　[단일 진공](01-foundations-free-fields/01-vacuum-time/README.md) → [복수 진공](01-foundations-free-fields/02-multi-vacuum/README.md) → [페르미온](01-foundations-free-fields/03-fermion-time/README.md) → [Maxwell·Proca](01-foundations-free-fields/04-vector-time/README.md) → [스칼라 5A](01-foundations-free-fields/05-scalar-5A/README.md) → [스칼라 5B](01-foundations-free-fields/06-scalar-5B/README.md)
- **02**　[6A–6D](02-two-point-covariance/01-euclidean-6/README.md) → [6C 최종 개정](02-two-point-covariance/02-6C-final/README.md) → [아핀 반사](02-two-point-covariance/03-affine-final/README.md)
- **03**　[스칼라 안정성](03-stability-and-rg/01-rp-stability-final/README.md) → [스핀 안정성](03-stability-and-rg/02-spin-stability-final/README.md) → [KL 안정성](03-stability-and-rg/03-kl-stability/README.md) → [Yukawa](03-stability-and-rg/04-yukawa-rg/README.md) → [QED](03-stability-and-rg/05-qed-rg/README.md) → [다중 문턱](03-stability-and-rg/06-multi-threshold-rg/README.md)
- **04**　[N3 자유·유한 극점](04-interacting-higher-point/01-6C-N3/README.md) → [N4 연속 KL](04-interacting-higher-point/02-6C-N4/README.md)　후속 연구의 예정 위치는 `04-interacting-higher-point/03-6C-N5/`이다.
- **05**　[추록: 두 질량 혼합·삼중 접촉항·대표 꼭짓점 벤치마크](05-addenda/REPORT.md)

[통합 검증기](scripts/verify_all.py)는 모듈마다 새 Python 프로세스에서 `verify.py`를 실행하고 배포 파일의 SHA-256을 확인한다. 성공 시 `PASS 17/17   FAIL 0`이 출력된다. 하나라도 실패하면 나머지 모듈을 검사한 뒤 종료 코드 1을 반환한다. 개별 실험의 새 데이터를 검사할 때는 모듈별 절차를 따른다.

예를 들어 5B 전체를 재계산하려면 위 가상환경에서 다음을 실행한다. 재실행할 때마다 새 출력 이름을 지정한다.

```bash
cd 01-foundations-free-fields/06-scalar-5B
python -m pip install -r requirements.txt
python -B experiment.py ../../reruns/5B-first
python -B verify.py ../../reruns/5B-first
cd ../..
```

01과 02의 첫 모듈은 `experiment.py`, 나머지는 `code/reproduce.py`가 재계산 진입점이다. N4 전체 재계산에는 python-flint가 추가로 필요하다. 모듈의 requirements.txt와 재현 안내를 우선한다. CPU, 수치 라이브러리, 글꼴에 따라 새 실행의 마지막 자리와 그림 해시가 달라질 수 있다.

## 기록의 범위

연구 과정에서 작성한 원고와 검산 자료를 N4까지 선별했다. 초기 계획과 후속 판정이 다를 때는 뒤 단계의 가정과 결론을 함께 읽는다. KL·Yukawa·QED는 심사 의견 반영본을 사용했다. 공개용으로 로그의 개인 경로를 상대화하고 문서 링크와 실행 위치를 고쳐 모듈별 해시를 다시 작성했다. 모듈 안의 로그는 당시 기록이고, 루트의 [verification](verification/)은 이번 배포 검사 기록이다. 수치 검사는 원고의 해석적 증명에 대한 독립 심사나 형식 검증을 대신할 수 없다.
# rp-spacetime-emergence
