# 비등방 QED의 속도 수렴과 반사양성

[보고서 본문](REPORT.md) · [16쪽 PDF](paper.pdf) · [실행 환경](environment.json) · [실행 로그](driver.log) · [재실행 대조](repeat/comparison.json) · [사후 검증](verification.log) · [부호 인증](certificate.log)

## 무엇을 계산했는가

실수 양의 속도를 갖는 무질량 Dirac 장 하나와 광자 하나를 가정한다. 1-loop 속도와 전하의 RG 방정식을 두 변수계에서 풀고, 각 스케일의 단위 접선 운동량에서 45도 반사핵을 검사했다. 표준 게이지 변환을 사용하고 Landau, Feynman 및 ξ=3을 각 스케일에서 따로 고정했다. 전하장 전파함수는 게이지 의존량이다. 물리적 속도에 대한 결론은 1-loop 운동항과 장세기 관측량을 중심으로 읽어야 한다.

기호 kin은 국소 운동항, strict는 1-loop 보정을 로그의 1차까지 취한 전파함수, power는 등속의 양의 연속 스펙트럼을 복원하는 특정 보완식이다. 이 셋의 구분은 특히 d의 해석에 중요하다. 보고서 §5가 사용하는 장세기 보완항은 공통 기준 Q에만 의존한다. 엄격한 절단과 보완식이 고정 운동량에서 1-loop까지 일치해도, 무한 시간에서의 부호와 작은 음의 부분은 고차항의 선택에 의존할 수 있다.

## 재현

압축 해제 뒤 qed-rg 폴더에서 실행한다. 사용한 환경은 CPython 3.13.2, macOS arm64이다. 저장 자료가 있는 경로에 다시 쓰지 않는다.

```sh
python3 -B certify.py
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -B verify.py
.venv/bin/python -B code/reproduce.py ../qed-independent --against .
.venv/bin/python -B make_witness.py ../qed-vectors.json
.venv/bin/python -B certify.py ../qed-vectors.json
```

- certify.py는 표준 라이브러리만으로 witnesses.json의 정수벡터를 평가한다. 8개 포함구간의 끝점은 certificate.log에 있다. 0보다 작은 구간 상단은 전체 2점 형식의 음의 방향을 인증한다. 전체 작용소의 최소 고유값에 대한 양쪽 오차 추정은 제공하지 않는다.
- verify.py는 파일 해시, 독립적인 대수식, 기울기 76개, 전하 대조, Ward와 Bianchi, 긴 시간 부호와 정수 인증을 확인한다. 코드의 assert 검사가 활성화되도록 Python 최적화 옵션을 사용하지 않는다.
- reproduce.py는 완전히 새로운 경로를 요구하며, 패키지 설치 뒤에는 오프라인으로 실행된다. 2회 실행한 결과의 해시 28개가 일치했다. CPU, 수치 라이브러리 및 폰트가 달라지면 바이트 해시가 달라질 수 있다. 이 경우 --against 옵션 없이 새 결과를 생성해 summary.json의 metrics와 수치 표를 참조한다.
- make_witness.py는 배포 표에서 선택한 차수에 따라 154자리 작업 정밀도로 계수를 다시 만들고, 정규화한 뒤 10의 82제곱을 곱해 반올림한다. 반올림한 각 벡터는 certify.py가 독립 검증한다. 부호 인증 단계는 결정된 정수 외에는 고정밀 선형해법에 의존하지 않는다.
- 전체 실행의 환경과 표준 출력은 environment.json과 driver.log에 있다. 반복 실행의 시각, 로그, 동일성 비교는 repeat에 있다. 반복되는 CSV는 한 세트만 보존했다. MANIFEST.sha256은 배포 폴더의 검증용으로 shasum -a 256 -c MANIFEST.sha256을 사용할 수 있다.

## 표의 단위와 해석

eps=4−D, t=ln(Λ/μ), s=∫y dt, r=v/cA, gap=r−1은 부호 있는 값이다. Δ=|gap|이다. y=e²/(8π² cA)이고 e는 무차원 전하다. cA, v는 실험실 좌표의 속도, common은 기하평균, cinf는 공통 극한이다. Z는 전파함수의 진폭이다. z는 단위 접선의 방향 성분이다. F는 장세기, 0·1·3은 ξ 값, p·m은 두 전하 부호를 가리킨다. d는 에르미트 부분의 음의 크기, h는 반에르미트 부분의 크기, delta는 해당 열들의 최댓값이다. 표본마다 각 열의 최대가 다른 z에서 나올 수 있다.

| 폴더 | 파일명과 내용 |
|---|---|
| results/flow | [trajectory](results/flow/trajectory.csv) 6개 궤적의 진폭과 속도, [asymptotic](results/flow/asymptotic.csv) 연장한 비등속 흐름, [cutoff](results/flow/cutoff.csv) 지정한 t에서의 값 |
| results/flow | [fit](results/flow/fit.csv) 꼬리 회귀, [audit](results/flow/audit.csv) 독립 변수계의 절대차, [coefficients](results/flow/coefficients.csv) 적분과 닫힌식 대조 |
| results/kernel | [slices](results/kernel/slices.csv) 방향·스케일·처방별 반사핵, [defects](results/kernel/defects.csv) 방향 최대, [cutoff](results/kernel/cutoff.csv) 정지 시각의 결함 |
| results/kernel | [poles](results/kernel/poles.csv) 운동항의 극점과 Laguerre 비교, [slopes](results/kernel/slopes.csv) 속도 차이에 대한 회귀, [audit](results/kernel/audit.csv) 구적·기저·접선 격자 변경 |
| results/check | [identities](results/check/identities.csv) 임의 방향의 항등식 검사, [longitudinal](results/check/longitudinal.csv) 게이지 차분의 두 평가, [response](results/check/response.csv) 첫 모드 미분. 여기서 xi=-1은 장세기 표식이다. |
| results/check | [null](results/check/null.csv) Landau 영공간의 세 원소, [sweep](results/check/sweep.csv) 고정 결합과 Δ의 1/3승 결합, [landau_fit](results/check/landau_fit.csv) 작은 차이의 지수 |
| results/check | [gamma](results/check/gamma.csv) 시간핵의 로그 미분, [tails](results/check/tails.csv) 긴 시간의 자유값 대비 비와 E 오차, [precision](results/check/precision.csv) 횡편극 고정밀 시험 |

t가 매우 클 때의 gap은 속도를 직접 빼면 소실된다. 코드가 적분한 로그 감쇠 변수로 계산한 gap 열을 사용한다. 엄격한 절단에서 극도로 늦은 시간의 음수는 비율로 계산한 것이며 d 자체가 아니다. 10의 −12승 미만인 배정밀도 결과의 부호는 확정하지 않았다.

## 그림과 원문

[속도 흐름](figures/flow.png) · [장세기](figures/field.png) · [게이지 비교](figures/gauge.png) · [정밀도와 Landau 시험](figures/witness.png)

조판 소스는 paper.tex이다. 그림 폴더를 포함한 복사본에서 XeLaTeX, ko.TeX, UnBatang, UnDotum, TeX Gyre 설치 후 xelatex -jobname=body paper.tex로 본문을 생성할 수 있다. 배포본 PDF의 쪽별 탐색 링크는 후처리했다. 문헌은 보고서 해당 식 옆에서 원문으로 연결된다.
