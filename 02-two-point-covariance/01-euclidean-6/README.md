# 6차 연구 자료 · 방향별 반사양성성과 실시간 전파

[21쪽 PDF](study-6.pdf)와 [Markdown 원문](REPORT.md)은 같은 연구 내용을 담고 있다. PDF의 책갈피와 각 페이지 아래 항목을 누르면 해당 절로 이동한다. 그림 1에서 위아래는 원래 시간축이다.

|쪽|내용|
|---|---|
|1–4|결론, 가정, 한 방향의 Stieltjes 표현과 접촉항|
|5–7|6A · 5B 혼합계, 부분 관측, 실수 파동묶음과 실시간 신호|
|8–9|6B · 공간 4차 미분, 임계각, 시간 분해능|
|10–12|6C · 두 법선 정리, 복소각 증명, 허용 방향의 전체 분류|
|13–16|6C · 공통 원뿔, 다항식 역공분산, 독립 증명과 반례|
|17–19|6D · 공통 좌표, 내부 반사, 접촉항 및 Proca 대조|
|20–21|수치 오차, 적용 범위, 참고문헌|

**판정의 전제.** 주정리는 연속이고 무한대에서 0으로 가는 공분산 밀도와 통상적인 스칼라 반사를 쓴다. 접촉항이 있는 6D의 예에는 이 정리를 적용하지 않는다. 6A의 ‘느린 장’은 공간 주이차형의 고유기저에서 정의한 첫 장이다. 원래 5B 자료를 읽지 않아도 입력은 보고서에서 확인할 수 있다.

## 재계산

[실행 로그](results/run.log) · [재실행 로그](results/repeat.log) · [검사 요약](results/summary.json) · [자료 대조](results/audit.log)

Python 3.13.2에서 [requirements.txt](requirements.txt)에 고정된 패키지를 사용했다. 이 디렉터리에서 실행한다. 스크립트는 기존 결과 폴더를 덮어쓰지 않는다. 다음 예에서 reproduced와 reproduced_figures는 새 경로이다.

~~~sh
python3 -m pip install -r requirements.txt
python3 -W error::RuntimeWarning experiment.py reproduced
python3 verify.py reproduced
python3 figures.py reproduced reproduced_figures
~~~

verify.py는 저장된 표에서 대표 수치와 부호를 다시 계산한다. 인자를 생략하면 배포된 results를 확인한다. 새 계산과 기존 계산의 마지막 자리나 영공간 고유벡터는 플랫폼에 따라 달라질 수 있다. 같은 환경에서의 대조는 원래 두 실행을 기준으로 audit.log에 기록했다. 패키지 무결성은 macOS에서 아래 명령으로 확인한다.

~~~sh
shasum -a 256 -c SHA256SUMS
~~~

계산에는 외부 데이터나 TeX이 필요 없다. 그림은 TeX Live의 UnDotum 한글 글꼴 두 개를 찾을 수 있으면 한국어로, 없으면 영어로 생성한다. 한국어 그림 네 개가 이 폴더에 들어 있다. 실행 로그의 UTC 시각은 실제 계산 시각이다. 초기 디렉터리와 관계없이 상대 경로로 재실행할 수 있다.

## 표의 의미

각 표의 첫 행은 열 이름이다. 각도는 도, 에너지와 길이는 모형에 정한 단위로 적었다. 하나의 행이 하나의 독립적인 실험을 뜻하지는 않는다.

|표|내용|
|---|---|
|[A_angles](results/A_angles.csv)|법선각, 혼합, 첫 접선 성분, 나머지 두 접선 성분 제곱합, 반사 결함, 비Hermitian 부분 및 적분 오차|
|[A_witness](results/A_witness.csv) · [A_packet](results/A_packet.csv)|실수 시험함수의 시간과 계수, 대칭인 두 운동량 상자에 대한 정규화 평균|
|[A_weak](results/A_weak.csv)|85자리 직접 뺄셈, 안정한 제곱 스케일, 배정도 상쇄. direct_mp는 출력 20자리로 반올림했다.|
|[A_causal](results/A_causal.csv)|실시간 외부 응답. scaled는 결합 제곱으로 나눈 값이다. 결합 0 행은 이 비율의 극한이며 실제 외부 응답은 0이다.|
|[B_angles](results/B_angles.csv)|두 시간 행렬식, 고정 시간의 로그와 불안정한 배정도 값, 별도 두 시간 차분 시험|
|[B_integral](results/B_integral.csv) · [B_growth](results/B_growth.csv)|핵의 진동 적분 및 실시간 교환자의 복소 운동량 성장|
|[C_normals](results/C_normals.csv)|6개 법선 집합의 생성 차원과 불변인 실수 대칭 시공간 이차형의 자유도|
|[C_pencils](results/C_pencils.csv)|양의 방향별 행렬 문제. 각 표본에서 행렬 계수와 운동량을 함께 새로 추출했다.|
|[C_radial](results/C_radial.csv)|같은 회전 불변성에서 잔여항 부호만 달라지는 양·음 대조군의 반사 고유값|
|[C_continuum](results/C_continuum.csv) · [C_slow](results/C_slow.csv)|지수 3/4 및 1/4인 연속 질량 모형의 서로 다른 적분 방법|
|[C_strips](results/C_strips.csv)|복소각의 두 좌표 표현과 실축의 차이. 마지막 열은 세분화 전 오차이다.|
|[C_tail](results/C_tail.csv)|곱 형태 모형의 유카와 꼬리와 독립적인 역변환|
|[D_charts](results/D_charts.csv)|공통 좌표변환 후 이차형의 생성 차원과 반사 불변성 결함|
|[D_involutions](results/D_involutions.csv)|내부 대합의 음의 왼쪽 고유벡터에 대한 시험|
|[D_proca](results/D_proca.csv)|접촉항을 분리한 Proca 잔여행렬의 고유값 및 내부 반사를 뺀 법선 성분|

## 검증 과정에서 바꾼 점

- 약한 혼합의 신호를 임의의 크기 하나로 판정하면 위치에 따라 기준이 달라진다. r=1.7에서는 처음의 절대 크기 시험이 실패했다. 기존 위치를 유지하고 독립 계산의 오차 대비 신호와 격자 수렴을 검사했다. r=1.4도 함께 보존했다.
- 실축 진동 적분의 첫 구간에서 반올림 경고가 있어 구간을 나눴다. 느리게 감쇠하는 모형은 부분적분을 추가했고, 최종 코드에서 SciPy 적분 경고는 실패로 처리했다.
- 내부 교환 대칭은 기호 연산으로 정확히 판정하고 배정도 검산에는 반올림 공차를 적용했다. 두 복소각 표현이 거의 경계에 걸친 시험에서는 단일 구간 구적이 실패해 구간을 나눴다.
- 로그의 PASS는 지정된 표본·부호·오차 기준에 대한 판정이다. 일반 해석적 정리가 컴퓨터로 형식 검증되었다는 의미는 없다.
