# 스핀에 따른 반사양성 결함과 계량 안정성

paper.pdf는 본문 16쪽, REPORT.md와 paper.tex는 편집용이다. 마지막 쪽에 스핀별 RG 관측량과 적용 가정을 모았다. PDF의 머리말과 쪽 아래 절 이동 링크는 별도 후처리로 만들었다. XeLaTeX와 은글꼴이 설치된 환경에서 xelatex paper.tex로 본문과 그림을 조판할 수 있다.

## 연구 범위

선형 2점 반사형을 비교한 연구다. 표준 스핀 반사와 공통 좌표의 네 단순반사를 입력한다. 실제 유카와 또는 게이지 결합을 넣은 RG 계산은 수행하지 않았다. 이전 연구의 다음 정의를 재사용했다.

- 6C-final의 F1 및 V1에서 두 전하의 부호와 지표 반사를 가져왔다. 2형식 좌표는 전기와 자기 성분을 묶도록 01,02,03,23,31,12 순서로 바꿨다.
- fermion-time §5의 해밀토니안에서 a=1−ε/2, λ=ε/2로 두었다. vector-time §3–5의 정준 Proca 모형은 Q와 정준 교환행렬에서 직접 다시 구성했다.
- rp-stability §§1, 3, 6의 정규화, 24직선 예, 세 폭의 지수 시험을 사용했다. 질량 없는 Weyl에는 접선별 노름을 사용했다. 유질량 수치에서는 질량 단위를 1로 두었다.
- 이전 원고와 수치 자료는 변경하지 않았다. 이 배포본만으로 모든 새 계산을 오프라인에서 재현할 수 있다. 새 증명은 별도 외부 심사나 정리증명기 검증을 거치지 않았다.

## 실행 및 무결성 검사

이 디렉터리에서 아래 순서로 실행한다. 패키지가 준비되어 있으면 가상환경 설정은 생략한다. 재실행은 기존 경로를 덮어쓰지 않는다.

~~~sh
python3 -m venv ../spin-env
source ../spin-env/bin/activate
python3 -m pip install -r requirements.txt
shasum -a 256 -c MANIFEST.sha256
python3 -B verify.py
python3 -B code/reproduce.py ../spin-new --against .
~~~

실제 실행은 macOS arm64, Python 3.13.2, NumPy 2.2.4, SciPy 1.15.2, SymPy 1.13.3, mpmath 1.3.0, Matplotlib 3.10.8에서 단일 스레드로 진행했다. 세부 정보와 스크립트 해시는 environment.json, 전 과정은 driver.log, 각 계산의 개별 이력은 results 하위 run.log에 있다. repeat는 다른 디렉터리에서 동일한 소스로 실행한 두 번째 기록이다. 실행 시각·임시 경로를 포함하는 로그와 환경 파일은 바이트 대조 대상에서 제외한다.

--against .는 모듈별 JSON, CSV와 PNG 25개의 바이트 일치를 검사한다. 플랫폼·BLAS·폰트가 다르면 수치적으로 같은 결과라도 해시가 달라질 수 있다. 다른 플랫폼에서는 --against . 없이 수치 검사를 수행할 수 있다. verify.py는 기존 데이터를 읽어 검증하며 역학계의 전체 계산을 반복하지 않는다. 독립 교차검사의 결과는 verification.log에 있다.

## 파일과 열

| 디렉터리 | 내용 |
|---|---|
| results/scan | peaks.csv, fits.csv는 접선 표본 최대와 6점 로그 회귀다. tangents.csv의 좌표는 t*, e₂, e₃ 순서다. audit.csv는 8차 Laguerre 기저의 실축 적분과 원 둘레 극점 적분을 대조한다. compression.csv는 k=t*의 압축 결과다. original.csv는 원래 분산 및 정준 resolvent 확인이다. |
| results/scan/angles.csv | 동일한 각도로 모든 접선·전하에 적용한 유니터리 교환을 비교한다. optfits.csv는 5점 회귀다. Hel에서 polar 열은 기준 각도 0이며 독립적인 극분해 선택을 뜻하지 않는다. |
| results/exact | witness.csv의 두 전하와 LA, LF에 대한 2차 음의 계수, 1차 허수부 성분은 기호식이다. exact.py의 표현 공간 차원 확인은 수치 SVD다. |
| results/obstructions | ridge.csv는 12구간 압축의 극값, spectrum.csv는 지표 중복을 제거한 1,008개 고유값이다. orbit.csv와 uv.csv는 일반 페르미온 일차항에 대한 §5.2 반례다. |
| results/ir | light.csv는 가벼운 극, fits.csv는 기울기, full.csv는 전체 합의 독립 검산이다. probe.csv는 홀수 가중치 적분, finite_group.csv는 지표 공변성 반례다. metric.csv는 90개 양의 이차형 검사다. |

scan에서 d1,h1은 양전하 또는 단일 보손, d2,h2는 음전하다. 보손의 빈 전하 열은 0으로 저장했으며 회귀에 사용하지 않았다. compression의 charge=0은 양전하 또는 보손, 1은 음전하다. D, W, Shear, Hel은 Dirac, Weyl, 비대각 L, 헬리시티 분리이다. A, F, Max는 유질량 벡터, 유질량 장세기, 무질량 장세기이다. LA, LF는 세 갈래 Proca에서 유클리드 정준 관측량을 각각 4성분, 6성분으로 선택한 것이다. eps 열은 LA와 LF에서 λ이다.

obstructions의 normal=0,1은 축과 45도 법선이다. W는 이 모듈에서 질량이 있는 분모를 쓴 카이랄 수축이다. uv의 beta=0은 r=1 고정 예를 구분하는 표기이며 정리의 β=0 확장이 아니다. h_test와 ir/light의 h_probe는 특정 시험 또는 압축의 값이다. 전역 결함의 하계로 해석한다.

## 판정 한계

30개 검사는 네 계산 모듈 내부의 개수다. 별도 배포본 검증을 여기에 합산하지 않았다. 연속 접선에 대한 지수는 해석적 증명으로, 기울기는 유한 표본으로 평가했다. 교환 최적화는 평면 한 각도에 제한된 수치 실험이며 해석적인 공동 하계와 구별된다. 일반 운동항에서 h만으로 실패하는 예를 전체 δ의 실패로 해석하면 안 된다. 게이지 고정 퍼텐셜의 양성성이나 상호작용 이론의 완전한 다항식 RP는 이번 검증 대상이 아니다.
