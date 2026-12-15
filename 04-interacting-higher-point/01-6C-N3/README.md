# 6C-N3 연구 기록

[논문 PDF](paper.pdf)와 [Markdown 원고](REPORT.md)에 같은 증명과 수치표를 넣었다. PDF의 아래쪽 절 이름으로 이동할 수 있다. [실행 요약](summary.json), [통합 로그](driver.log), [독립 계산 대조](verification.log), [두 번째 실행의 비교](repeat/comparison.json)가 핵심 검산 기록이다.

## 판정과 읽는 순서

- **연속 Gaussian 혼합**의 성분별 RP를 보려면 §2를 읽는다. 콤팩트 모수에서의 연속 공분산과 모수 분포에 원자가 없다는 조건은 다르다. §2.2는 평균까지 감쇠하지만 일부 성분이 RP에 실패하는 정확한 반례다.
- **회전 대칭**의 결론은 따로 판정한다. §3은 평균의 고운동량 유계성을 쓰며 §3.4는 이를 뺀 경우다. §4–5는 실제 실수 확률장과 정확한 유한 극점 2점함수를 다룬다.
- **제안된 4점 꼭짓점**의 가장 짧은 판정은 §6.3이다. §6.1–2는 국소 다항식 꼭짓점이 전 차수 RP로 완성될 수 있는 기준과 접촉항 예외를 다룬다. §7은 질량이 양수인 자유 2점함수에서 확률측도 없이도 서로 다른 네 점에서 남는 항을 분류한다.
- **채널**은 §8에 정리했다. 양의 스칼라 KL 합의 분모만 다를 때와 미지의 분자 또는 잔차가 있을 때를 구별해야 한다. 3·4점 데이터로 접근할 수 있는 채널 분해는 따로 확인해야 할 입력이다.
- **숫자와 가정의 관계**는 §9에 있다. 6·8점이 주어지지 않은 경우의 전체 Gram 행렬에는 선택한 누적량 완성이 들어간다. 영노름 행렬식의 부호에는 이 선택이 필요 없다.

## 재현

아래 명령은 이 디렉터리에서 실행한다. 기본 검증은 배포 자료를 변경하지 않는다. 전체 재계산은 아직 존재하지 않는 두 경로를 만든다. 다른 환경에서 다시 실행하면 마지막 자리, 글꼴 래스터화 및 PNG 바이트는 달라질 수 있다.

```sh
shasum -a 256 -c MANIFEST.sha256
python3 -B verify.py
python3 -B code/reproduce.py ../n3-check-A
python3 -B code/reproduce.py ../n3-check-B --against ../n3-check-A
```

패키지는 [requirements.txt](requirements.txt)에 고정했다. Python 3.13.2에서 실행했다. 새 가상환경을 쓴다면 아래 명령을 먼저 사용한다.

```sh
python3 -m venv ../n3-env
source ../n3-env/bin/activate
python3 -m pip install -r requirements.txt
```

실제 명령, 플랫폼, 패키지, 소스 SHA-256은 [환경 파일](environment.json)에 있다. 첫·둘째 실행에서 단일 스레드 수치 라이브러리, 고정 난수 시드 및 비대화형 그림 백엔드를 사용했다. 두 번째 실행은 중복되는 CSV와 그림 대신 해시, 개별 로그, 요약을 보관했다. 실행 시각과 경로가 다른 로그는 해시 동일성 비교에서 제외하고 배포 무결성 목록에는 포함했다. 논문과 코드의 관계는 아래와 같다.

|프로그램|주요 파일|용도|
|---|---|---|
|[continuous.py](code/continuous.py)|[smooth](results/continuous/smooth.csv), [계수](results/continuous/smooth_coefficients.csv), [Gram](results/continuous/smooth_gram.csv), [재구적](results/continuous/refinement.csv)|연속 균등혼합의 35개 단항식 및 세 격자|
|[moment.py](code/moment.py)|[관성지수](results/moment/inertia.csv), [유리수 행렬](results/moment/wick_rational.csv), [유계 검사](results/moment/bounded_probe.csv)|모멘트가 같은 다른 법칙 및 차수 경계|
|[escape.py](code/escape.py)|[차수](results/escape/gap_degree.csv), [절단 모멘트](results/escape/moments.csv)|성분별 감쇠에서 평균 감쇠가 나오지 않는 예|
|[vertex.py](code/vertex.py)|[정확한 영대각](results/vertex/exact_null_rows.csv), [전체 행렬](results/vertex/gram.csv), [최적화](results/vertex/selected.csv), [극좌표 대조](results/vertex/integration.csv), [무대각합](results/vertex/tracefree.csv)|두 부호와 네 법선에서 2차, 3차, 4차 검사|
|[contact.py](code/contact.py)|[반사형](results/contact/contact_rp.csv), [통상 4점](results/contact/ordinary.csv)|형식적 RP와 확률측도 양성의 차이|
|[channels.py](code/channels.py)|[축 평균](results/channels/axis_average.csv), [라벨](results/channels/tags.csv), [방향 적분](results/channels/unresolved.csv)|KL 혼합, Stieltjes 식별과 조건수|
|[algebra.py](code/algebra.py)|[지지](results/algebra/geometry.csv), [저차](results/algebra/symbol.csv), [고차](results/algebra/symbol_high.csv), [질량껍질](results/algebra/quartic_rank.csv)|기하와 다항식 증명의 독립 표본 검산|

표의 normal 0은 시간축, 1·2·3은 인접 좌표 교환이다. class 0과 1은 축과 교환의 두 유형이다. vertex_tensor의 class 2는 네 성분이 같은 방향의 각도 대조다. 단항식 번호는 변수 0·1·2의 중복 조합을 총차수와 사전순으로 매긴다. unit은 상수 1이다. le는 상수부터 표시 차수까지, d는 정확히 그 동차 차수만 쓴다. vertex의 block 0은 상수를 소거한 중심 2차 형식이다. contact의 행렬은 정규화된 생성함수 미분 기저이다. 서로 다른 기저의 원시 최소 고유값을 위반의 절대적 크기로 직접 비교하면 안 된다.

## 검증 경계와 변경 기록

검사 수는 프로그램의 명시적인 확인 항목 수다. 결과의 모든 소수 자리를 엄밀한 구간으로 인증하지 않았다. 핵심 부호는 해석적 영대각, 양의 적분, 정수 및 유리수 항등식으로 판정했다. 일반 이론에 관한 명제들은 수작업 증명이며 독립 동료심사나 형식증명을 받지 않았다.

개발 단계에서 채널 라벨의 임의 기준 0.8이 실제 최소 특잇값보다 큰 것을 확인해 정확한 식으로 교체했다. 접촉항 교차 계수의 초기식은 직접 멱급수 전개와 불일치했다. 미분 계수 48을 복원하고 별도 검증기에서 기호 미분으로 확인했다. 배포한 두 재실행은 이 수정 이후의 소스에 대응한다.

연속 혼합의 시험 격자와 Wick 재귀는 선행 이산 혼합 계산을 확장했다. 공통 로깅과 그림 틀도 선행 연구에서 재사용했다. 다른 프로젝트 파일을 읽지 않고 실행할 수 있게 모든 의존 코드를 넣었다. 원고 TeX는 TeX Gyre Pagella, TeX Gyre Heros, UnBatang, UnDotum, ko.TeX가 있는 환경에서 XeLaTeX으로 두 번 컴파일할 수 있다. 배포 PDF의 쪽 이동 단추는 별도 후처리이며 TeX 단독 빌드는 일반 쪽번호와 책갈피를 제공한다.
