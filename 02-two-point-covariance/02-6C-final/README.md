# 여러 방향의 반사양성성과 2점함수 공변성

## 읽는 순서

- paper.pdf는 목차 책갈피와 쪽 하단의 이동 링크가 있는 36쪽 원고다. 논문 본문과 참고문헌만으로 읽을 수 있다.
- REPORT.md와 paper.tex는 편집용이다. TeX는 독립적으로 컴파일할 수 있다.
- RESPONSE.md에 심사 의견별 대응과 인용 대조를 정리했다.
- 스핀 2는 §T, Gaussian 혼합은 §N, 양쪽 부호를 포함하는 공명 표는 V1C, 법선 부호 표는 F14에 있다.
- summary.json은 실행 모듈별 집계, driver.log는 통합 실행 기록, verification.log는 별도의 배포 자료 점검이다.

## 재실행

아래 명령은 이 디렉터리에서 실행한다. Python 3.13.2와 requirements.txt의 패키지 조합으로 검산했다. 같은 버전의 환경이 이미 있으면 가상환경 생성과 패키지 설치를 생략할 수 있다. 계산에는 외부 데이터나 네트워크가 필요 없다.

~~~
python3 -m venv ../rp-env
source ../rp-env/bin/activate
python3 -m pip install -r requirements.txt
python3 -B verify.py
python3 -B code/reproduce.py ../rp-run-1
python3 -B code/reproduce.py ../rp-run-2 --against ../rp-run-1
~~~

실행 대상은 존재하지 않는 새 디렉터리여야 한다. 배포본과 직접 비교하려면 첫 실행 명령에 두 인자 --against . 을 추가한다. SHA-256 비교는 정밀도 허용치를 두지 않는다. 운영체제, 선형대수 라이브러리 또는 폰트가 다르면 마지막 자리나 그림의 해시가 달라질 수 있다. 이때 새 경로의 comparison.json 및 모듈별 summary.json을 함께 확인한다.

네 가지 집중 시험만 따로 돌리려면 다음 명령을 쓴다. 개별 명령도 각자 새 디렉터리를 만든다.

~~~
python3 -B code/invariant.py ../invariant-test
python3 -B code/tensor.py ../spin-test
python3 -B code/mixture.py ../orbit-test
python3 -B code/structure.py ../structure-test
~~~

환경은 environment.json, 각 모듈의 시작 시각·시드·소스 해시와 계산값은 results 아래의 run.log, 두 번째 전체 실행의 기록은 repeat에 있다. 시간과 경로가 다른 로그는 일치 비교에서 제외했다. verify.py는 코드 해시와 원자료, 합계, 일부 항등식, 공명표와 혼합 행렬을 점검한다. 계산을 재실행하는 코드는 reproduce.py다. 배포본 점검은 143개 연구 모듈 검사와 별도로 기록한다.

## 검토할 원자료

| 파일 | 내용 |
|---|---|
| results/N5/grid.csv | 불변 성분 혼합의 두 법선 종류와 격자 125점, 일곱 블록별 최솟값을 기록했다. |
| results/N5/minima.csv | 평활화 전 격자 최적점이다. d는 동차, le는 누적 차수이고 q는 격자 번호다. |
| results/N5/smooth.csv | 네 단순반사에서 두 구적 차수의 평활화 후 재최적화 결과다. 32차 행이 원고의 수치다. |
| results/N5/smooth_coefficients.csv | 선택한 시험의 계수다. 예를 들어 012는 세 시간 변수의 곱이고 constant는 상수다. |
| results/N5/smooth_gram.csv | 전체 35차원 Gram 행렬 G와 같은 쪽 내적 A의 하삼각부다. verify.py는 이 자료를 다시 대각화한다. |
| results/N5/cosine.csv | 섭동 시간핵의 잔여식과 실수 적분을 비교했다. |
| results/T/jzero.csv | 두 각도에서의 가중치 블록 절댓값 제곱. transverse1은 본문의 $d$ 방향이다. |
| results/T/planes.csv | 여섯 평면의 반대 부호와 회전 작용 |
| results/T/resonances.csv | $j$의 양쪽 부호, 최대 가중치 1과 2의 허용 및 여분 해. all은 전 각도를 뜻한다. |
| results/T/white_Wick.csv | 백색잡음의 유한 다항식 Gram 압축. 비대칭일 때 대칭화 고유값만으로 양성을 판정하지 않는다. |
| results/T/pin.csv | 여섯 쌍과 법선 부호 선택 16가지 |
| results/N/G2.csv | 법선 번호 0은 시간축, 1–3은 이웃 축 차이, 4는 네 좌표가 같은 대조 방향이다. 차수 120의 마지막 다섯 행이 본문 표에 대응한다. |
| results/N/kernels.csv | $k,l,B,V,I,J$의 구적값 |
| results/N/Fourier.csv | 72개 실수 법선 운동량 적분 비교 |
| results/N/strength.csv | 혼합 세기 0부터 1까지의 부호 확인 |
| results/Coxeter/systems.csv | 다섯 군의 근 수, 불변형식 차원, 단위 Gram 행렬의 순서 주행렬식 |
| results/Coxeter/roots.csv | 단순근 좌표. 각 두 정수 $a,b$는 $a+bz$를 뜻한다. $H_4$에서는 $z=(1+\sqrt5)/2$, 그 외에는 $z=\sqrt2$다. |
| results/Coxeter/rebase.csv 및 powers.csv | F5의 우측 기저변환과 F10A의 양·음 반복 검산 |

M, F, V는 각 장의 일반 검산이다. common에는 공명과 기하, packets에는 평활화, space에는 실시간 전파와 속도 대조 자료가 있다. figures는 이 계산들로 그린 보조 그림이다. 개별 모듈의 환경은 모듈별 summary.json과 run.log에서 확인할 수 있다. 이전 Poisson 실험은 실행 목록에서 제외했다.

## 원고 편집

TeX Live 2024 기준으로 XeLaTeX, ko.TeX, UnBatang과 UnDotum, TeX Gyre Pagella와 Heros, needspace, hyperref가 필요하다. 다음 빌드는 순수 본문과 일반 쪽 번호를 만든다. 배포 PDF의 쪽 머리와 이동 링크는 별도 열람용 요소다.

~~~
xelatex -halt-on-error -jobname=manuscript paper.tex
xelatex -halt-on-error -jobname=manuscript paper.tex
~~~

MANIFEST.sha256은 그 파일 자체를 제외한 배포 디렉터리의 해시다. macOS에서는 아래 명령으로 확인할 수 있다.

~~~
shasum -a 256 -c MANIFEST.sha256
~~~
