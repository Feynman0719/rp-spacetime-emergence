# 다중 문턱과 RG 검산

[논문 PDF](paper.pdf) · [Markdown 원고](REPORT.md) · [감쇠 지수](results/flow/fit.csv) · [초기 증가](results/checks/transient.csv) · [검증 로그](verification.log)

## 범위와 기호

§1–2의 양의 다중 계량 KL 정리와 §3–6의 무질량 1-loop 계산은 독립된 결과다. 기존 power 처방에서 외부 운동항의 속도와 스펙트럼 지수를 고정한 단일 계량 기준을 뺀다. 차이 행렬의 반에르미트 노름을 계산한다. 모든 물리적 문턱에서 양의 KL 측도를 재구성한 것은 아니다.

- Yphi, Ypsi는 Yukawa 스칼라와 Dirac이다. QF는 QED 장세기이고 Qpsi0, Qpsi1, Qpsi3는 각각 고정한 게이지 매개변수에서의 전하장이다.
- eta는 4−D, gap은 부호 있는 r−1이다. tau는 각 장의 단순반사 혼합 블록 크기이고 width는 두 내부 제곱속도 사이 구간의 반폭이다. t는 log(Λ/μ)이고 ds=y dt이다.
- h_ref와 h_obs는 같은 시험 규약에서 기준 및 전체의 압축 노름이다. epsilon은 두 전파함수 차이의 반에르미트 부분 노름이며 abs_h_difference는 두 노름의 절대차다.
- eps_over_y_gap은 부호 있는 차이를 인수로 제거한 뒤 얻은 K이다. 등속에서도 극한 연장값이 있다. strict_ratio는 strict끼리 비교한 K이다. eps_over_tau 열의 정확한 등속 행은 0을 자리표시자로 기록했다. 그 행에서 0/0에 의한 비율은 정의되지 않는다.
- s가 큰 QED에서 gap은 log 변수를 전개해 얻는다. 1+gap이 부동소수점에서 이미 1로 반올림되어도 y와 gap을 곱하기 전의 K를 구할 수 있다. 극소량은 이 방식으로만 추적한다. 반사 시험은 4차원 지표의 단위 접선 운동량에서 계산했다. η=1 Yukawa는 형식적 외삽이다.

## 재현 환경

Python 3.13.2, macOS arm64에서 실행했다. 묶음을 풀고 이 README가 있는 폴더에서 다음 명령을 사용한다. 패키지가 이미 있으면 가상환경과 설치는 생략할 수 있다.

~~~sh
python3 -m venv ../mt-venv
source ../mt-venv/bin/activate
python3 -m pip install -r requirements.txt
python3 -B verify.py
shasum -a 256 -c MANIFEST.sha256
python3 -B code/reproduce.py ../mt-run-A
python3 -B code/reproduce.py ../mt-run-B --against ../mt-run-A
~~~

새 경로에만 쓴다. 설치 후 계산에는 네트워크를 쓰지 않는다. 배포본에 바로 대조하려면 별도 경로를 주고 다음을 실행한다.

~~~sh
python3 -B code/reproduce.py ../mt-archive-check --against .
~~~

반복 실행은 CSV 17개와 세 부분 요약 JSON, 그림 4개를 SHA-256으로 비교한다. 경로, 소요 시간, 실행 시각이 들어간 로그는 비교에서 제외한다. 폰트와 수치 라이브러리, 하드웨어가 다르면 비트 단위 결과가 달라질 수 있다. verify.py는 보관된 자료의 회귀, 기호 미분, 합계와 해시를 독립 확인한다.

## 자료 안내

| 위치 | 내용 |
|---|---|
| inputs/ | 이전 두 RG 연구의 results/flow/trajectory.csv 사본 |
| code/yukawa.py, qed.py, kl.py | 기존 연구 세 편의 model.py 원본 사본 |
| code/residual.py | 잔차 인수 분리, 전하별 압축, 두 관측 모멘트 |
| code/flow.py | 독립변수를 달리한 두 RG 적분과 잔차 추적 |
| code/bands.py | 여러 연속대, 문턱 이동, 상쇄 및 역문제 |
| code/checks.py | 기존 식 직접 대조, 속도 최적화, 초기 현상, 항등식 |
| code/bench.py, reproduce.py, plots.py | 공통 유틸리티, 실행기, CSV에서 그래프 생성 |
| results/flow/ | trajectory, tail, fit, crosscheck, monotonicity, cutoff |
| results/bands/ | mixture, slope, singular, orbit, threshold |
| results/checks/ | moments, refit, resolution, transient, identities, legacy |
| figures/ | 본문 그림 4장 |
| driver.log, environment.json, results/*/run.log | 첫 전체 실행 및 환경 |
| repeat/ | 둘째 실행 로그, 환경, 수치 해시 및 comparison.json |
| data_hashes.json, MANIFEST.sha256 | 반복 대상과 배포본의 해시 |
| paper.tex | 본문 조판 파일 |

flow/fit.csv의 measured는 양의 감쇠 지수다. checks/refit.csv의 scaled_min은 지정한 두 모멘트의 최소 유클리드 노름을 yΔ로 나눈 값이다. 전체 노름을 최소화한 값이 아니다. bands/singular.csv의 조건수는 두 성분의 일계 응답 두 개를 쓰는 실험에 한정된다. bands/slope.csv에는 초기 회귀 재검토를 위해 j=8..13과 j=11..16 결과를 모두 남겼다.

본문은 XeLaTeX에서 kotex, 은바탕·은돋움 및 TeX Gyre를 사용한다. xelatex -jobname=mt-reading paper.tex 를 두 번 실행하면 기본 쪽번호의 본문을 얻는다. 배포 PDF에는 별도 하단 탐색 링크가 있다. 계산 재현에는 조판 도구가 필요 없다.
