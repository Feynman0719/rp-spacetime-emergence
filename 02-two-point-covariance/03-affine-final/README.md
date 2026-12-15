# 아핀 반사 후속 연구 보조자료

paper.pdf, REPORT.md, paper.tex는 같은 보고서의 열람용, Markdown, XeLaTeX 판본이다. 개정 논문의 수식 번호와 정리 이름을 참조한다. 요약과 세부 계획은 §5, 각 명제의 증명과 적용 조건은 §§1–4에 있다.

## 결과의 성격

- **1A–1C**에서 스칼라 반사와 공통 계량을 분류했다. 1B의 존재 증명에는 비영 감쇠 스칼라 밀도와 반사 불변성이 핵심이다. RP로 이 불변성을 확보한다. 유일성에는 기약성이 추가로 필요하다.
- **2**에서 실제 반선형 반사 연산자들의 반가환을 가정해 보손의 비영 반사 노름을 배제했다. 통계의 유일성 증명은 남아 있다.
- **3**에서 다항 성장에 따른 평면 각도 상계를 유도했다. $B_4$ 무대각합 대칭 텐서의 결과는 선형 RP와 두 점 반사 공변성을 함께 가정한다. 다른 네 군의 예는 실현 가능한 지수를 보여 준다. 최적성은 주장하지 않는다.
- **4A–4B**에서 원거리 Hankel 표현과 한 꼭짓점 섭동의 한계를 분석했다. 연속 4차원의 비섭동 모형 및 일반 고차 Schwinger 함수의 회전 불변성은 미해결이다.

## 재현

Python 3.13.2, NumPy 2.2.4, SciPy 1.15.2, SymPy 1.13.3, mpmath 1.3.0을 사용했다. 이 디렉터리에서 실행한다. 패키지가 준비되어 있으면 처음 세 줄은 생략한다.

~~~
python3 -m venv ../aff-env
source ../aff-env/bin/activate
python3 -m pip install -r requirements.txt
python3 -B verify.py
python3 -B code/reproduce.py ../aff-1
python3 -B code/reproduce.py ../aff-2 --against ../aff-1
~~~

생성 대상에는 새 경로를 지정한다. 두 번째 실행은 바이트 단위 비교이며 서로 다른 플랫폼 간의 수치 허용오차 검사가 아니다. environment.json에 패키지·스레드와 소스 해시, summary.json에 47개 판정과 18개 표의 합계, driver.log에 명령과 실행 기록이 있다. repeat는 별도 두 번째 실행의 기록이다. 각 시험의 세부 입력 및 시드는 code와 results의 부문별 run.log에 남겼다. 아래 명령은 1A–1C만 재실행한다.

~~~
python3 -B code/affine.py ../affine-only
~~~

| 디렉터리 | 주요 계산 |
|---|---|
| results/1_affine | adapted 및 fourier는 28개 계량과 4개 전단을 비교한다. realpacket은 7개 실수 시험이다. invariant와 joint는 기약군 평균과 다른 속도의 두 장을 다룬다. |
| results/2_statistics | orthogonal은 서로 수직인 두 반사의 노름 반전 비교다. 복소행렬 예는 run.log에 기록했다. |
| results/3_growth | systems와 multiplicities는 군원소 열거와 조화 차수, pole은 극점에서의 반사 행렬 분해, growth와 B4_fourier는 성장률과 각도 계수다. |
| results/4_cluster | range와 symbol은 원거리 핵의 실험, cluster는 쌍선형 관측량, vertex와 firstorder는 시간 적분과 섭동 행렬, FILS는 유한 이진 결합이다. |
| results/4_schur | coefficients에서 영공간에 사영하기 전의 비정규화 계수 행렬을 정확한 유리수로 확인할 수 있다. |

모든 행렬 계산에서 음의 부호를 기계 정밀도 근방의 고유값만으로 판정하지 않았다. 개별 수치 반례와 해석적 정리의 범위를 본문에 구별했다. 첫 $D_4$ 시험은 4차가 방사형인 근 궤도를 사용했다. 비방사형 생성원을 만들기 위해 끝 기본가중치로 바꾼 이유를 3C에 기록했다.

TeX Live 2024, ko.TeX, UnBatang과 UnDotum, TeX Gyre Pagella와 Heros로 컴파일했다. 독립적인 본문은 xelatex -halt-on-error -jobname=manuscript paper.tex 를 두 번 실행해 생성할 수 있다. 배포 PDF에는 열람을 위한 별도 머리말 및 이동 링크가 있다. 전체 파일의 무결성은 shasum -a 256 -c MANIFEST.sha256 으로 확인할 수 있다.
