# KL 질량 스펙트럼과 반사 결함

[논문 PDF](paper.pdf) · [수식 원고](REPORT.md) · [회귀 결과](results/scan/slopes.csv) · [양면 상수](results/bounds/envelopes.csv) · [검증 로그](verification.log)

이 묶음은 양의 단일 계량 KL 2점함수를 입력으로 받는다. 45도 반사에 대한 수치 실험과 유한 반사 집합에 대한 증명을 구별했다. 이 계산에서는 상호작용 베타 함수를 적분하거나 게이지 고정 전하장에 양성을 가정하지 않았다.

## 읽는 순서

- §1–3에서 한 장의 계량과 두 장의 상대 계량, 단면과 전체 진폭 정규화의 차이를 다룬다. §2의 상수는 **분석적 보장**이다. 수치로 계산한 상하계는 그 식을 각 측도에 대입한 값이다.
- §4–6은 고정 측도에서 음의 방향이 사라지는 속도를 분류한다. 정리 4의 지지는 가우스 적분의 유한 노드 집합이 아니라 원래 측도의 닫힌 지지다. 적분 노드를 고정한 채 극한을 보내면 이 구별이 사라진다.
- §7의 수치는 유한 압축값이다. §8에는 KL 표현의 잔차가 있을 때 적용할 식과 요약표가 있다.

## 재현

이 파일이 있는 디렉터리에서 실행한다. Python 3.13.2, macOS arm64에서 검증했다. 설치할 때만 외부 패키지 저장소가 필요하다. 같은 패키지가 있으면 바로 검증 명령부터 실행할 수 있다.

~~~sh
python3 -m venv ../kl-venv
source ../kl-venv/bin/activate
python3 -m pip install -r requirements.txt
python3 -B verify.py
shasum -a 256 -c MANIFEST.sha256
python3 -B code/reproduce.py ../kl-new-1
python3 -B code/reproduce.py ../kl-new-2 --against ../kl-new-1
~~~

첫 두 검증 명령은 보관본을 읽기만 한다. 뒤의 두 명령은 새 디렉터리에 독립적으로 계산하고 둘째 결과의 comparison.json에 비교 내역을 기록한다. 기존 경로는 덮어쓰지 않는다. 배포본 자체와 새 결과를 비교하려면 아래 명령을 쓴다.

~~~sh
python3 -B code/reproduce.py ../kl-versus-archive --against .
~~~

전체 계산은 단일 스레드 설정으로 이 환경에서 회당 약 18초였다. CPU, BLAS 또는 폰트가 달라지면 실수의 최하위 비트나 PNG가 달라질 수 있다. 해시 검사는 허용오차가 없는 비교다. 다른 환경에서는 각 결과의 summary.json, 수치 차이, 회귀를 함께 비교해야 한다. 경로와 시각을 담은 로그는 반복 비교에서 뺐다.

## 산출물 안내

| 경로 | 내용 |
|---|---|
| code/model.py | 측도, 극점 및 실축 푸리에 적분, Laguerre 블록 |
| code/scan.py, code/bounds.py, code/checks.py | 본 계산, 상하계와 스케일 시험, 독립 검산과 반례 |
| code/bench.py, code/plots.py, code/reproduce.py | 공통 도구, 그림, 실행 및 해시 비교 |
| results/scan/slices.csv, defects.csv | 각 접선 방향별 결과, 결함별 최대값과 비율 |
| results/scan/slopes.csv, constants.csv, audit.csv | 기울기, 비율 범위, 모드·각도·질량 수렴 대조 |
| results/bounds/envelopes.csv, comparison.csv | 대역별 함수, 지수 시험 하계와 상계, 압축 대조 |
| results/bounds/escape.csv, spread.csv | 경계 집중, 대역 분산과 두 외부 운동량 |
| results/bounds/critical_shell.csv, two_metrics.csv | 임계 UV 경계, 한 장에 두 계량을 섞은 반례 |
| results/check/fourier.csv, isotropic.csv, spd.csv | 실축 교차 검산, 등속 및 일반 계량 검사 |
| results/check/resolution.csv, translated.csv | 모드 수에 따른 결함, 시간 이동 시험 |
| results/check/pole_gap.csv, ac_islands.csv | 고립극과 연속대, 매끄러운 좁은 고질량대의 중심·끝점 검사 |
| results/check/frames.csv, common.csv | 지표 기저의 불일치와 공통 기준 보정 |
| environment.json, driver.log, results/*/run.log | 첫 실행 환경, 실행 명령, 부분별 로그 |
| repeat/ | 두 번째 환경, 실행 및 부분별 로그, 해시와 비교 판정 |
| data_hashes.json, MANIFEST.sha256 | 반복 대상 27개 파일 해시, 배포 파일 전체의 해시 목록 |
| verification.log, verify.py | 수치 및 기호 독립 점검 결과와 코드 |
| figures/ | 원본 그래프 PNG 4장 |

CSV의 S는 스칼라, D와 M은 Dirac 양·음 전하, F는 장세기다. rho는 Dirac의 질량항 비율 χ다. side가 ±1이면 v=1+side·2^(-j)이다. z는 접선 방향의 코사인이다. h_slope는 j=9부터 14까지 여섯 점에 대하여 자연로그로 회귀했다. d_tail_atom도 단일 극점에서만 같은 구간을 썼다. d_window_slope는 d가 10^(-12)보다 큰 구간의 기술통계이며 점근 지수가 아니다. NA는 회귀하지 않은 항목이다. translated와 pole_gap은 부호가 있는 실수 기댓값을 보존한다.

paper.tex는 본문을 다시 조판할 수 있는 XeLaTeX 소스다. TeX Live와 kotex, 은바탕·은돋움, TeX Gyre 글꼴이 필요하다. 아래 명령을 두 번 실행하면 배포 PDF의 클릭식 하단 탐색 대신 기본 페이지 번호가 있는 본문을 얻는다. 계산 검증에는 조판 환경이 필요 없다.

~~~sh
xelatex -jobname=kl-reading paper.tex
~~~
