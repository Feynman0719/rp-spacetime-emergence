# 두 속도 Yukawa 모형

[연구 보고서](REPORT.md)와 [11쪽 조판본](paper.pdf)에 모형과 증명을 수록했다. 4차원의 느린 수렴은 [속도 그림](figures/flow.png), 자기 에너지를 포함할 때 달라지는 음의 부분은 [결함 그림](figures/defects.png), 좌표 효과는 [단위 비교](figures/frames.png), 적분의 발산은 [누적량](figures/loss.png)에서 확인할 수 있다.

## 재현

Python 3.13.2, macOS arm64에서 수행했다. 전체 버전과 스크립트 해시는 environment.json에 있다. 아래는 이 디렉터리에서 실행한다. 저장된 결과는 검증만 하며 새 실행 경로는 미리 존재하면 중단한다.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -B verify.py
.venv/bin/python -B code/reproduce.py ../yukawa-independent --against .
```

전체 계산에는 인터넷이 필요 없다. 패키지 설치에만 환경에 따라 네트워크가 필요하다. 같은 환경의 두 번 실행에서 27개 결과 파일이 바이트 단위로 일치했다. 시스템, BLAS, 글꼴이 달라지면 해시는 달라질 수 있다. 그 경우 --against 옵션을 생략하고 새 결과의 metrics와 각 표의 수치 차이를 확인한다. driver.log와 results 하위 run.log가 실행 로그다. repeat에는 두 번째 실행에서 바뀌는 환경, 로그, 해시 비교와 요약을 보존했다. verify.py는 보존 자료에 대해 기호 항등식, 회귀 78건, 결함 합성, 정규화, 로그 적분, 정규화한 긴 시간 부호를 다시 검사한다. 동일 코드의 두 번 실행과 독립 해법의 대조를 구분한다.

원문 조판 소스는 paper.tex다. XeLaTeX, ko.TeX, UnBatang, UnDotum 및 TeX Gyre 글꼴이 있으면 작업용 복사본에서 xelatex -jobname=body paper.tex로 본문을 조판할 수 있다. 배포 PDF에만 쪽별 탐색 기능을 후처리했다.

## 공통 표기

- eps는 4−D, r0는 초기 b/f, b는 스칼라, f는 Dirac이다. t는 ln(Λ/μ), s는 ∫y dt, y는 g²/(8π²f³), u는 λ/(8π²f³), w는 u/y다. t가 매우 클 때는 log10_mu가 log10(μ/Λ)를 뜻한다.
- kin은 운동항, strict는 1-loop 로그 절단, power는 등속에서 거듭제곱을 복원한 보완식이다. db,hb는 스칼라, dfp,hfp,dfm,hfm은 두 페르미온 전하의 결함이다. df,hf는 운동항에서 두 전하에 공통인 값이다.
- 표본마다 두 장의 진폭은 별도로 제거했다. 공통 공간 단위는 기하평균 c다. 실험실 좌표와 고정 극한 속도를 쓴 결과는 frames에 따로 있다. sigma2는 초기 f=1 단위의 값이다. z는 단위 접선의 시간–공간 평면 성분이다.
- 모든 시각에서 값이 정확히 0인 등속 대조군의 0/0 비율은 저장상 0으로 두었다. 최대 비율 비교에서는 이 행을 제외한다. 극소 고유값을 유한 행렬에서 측정하지 못하면 0이 기록될 수 있다. 이 값은 영노름 인증이 아니다. strict의 등속 반례는 보고서 §5.3을 참조한다.

## 원자료 안내

| 파일 | 내용 |
|---|---|
| [flow/trajectory](results/flow/trajectory.csv) | 9궤적 × 177시각. 속도, 결합, Z, 국소 지수, 운동항 결함, 조건수와 단위 갭 |
| [flow/independent](results/flow/independent.csv) | 두 변수계에서 적분한 여섯 성분의 절대차 |
| [flow/feynman](results/flow/feynman.csv) | 8개 속도비의 매개변수 적분과 닫힌식 |
| [flow/fit](results/flow/fit.csv) | s가 3 이상인 구간의 감쇠율. Lshell의 예측 열은 로그 인자를 뺀 선도 지수 |
| [flow/frames](results/flow/frames.csv) | 움직이는 공통 좌표, 실험실, IR 극한 좌표 비교 |
| [flow/cutoff](results/flow/cutoff.csv) | 지정한 IR 시각에서 중단한 임계 흐름. 실제 유질량 문턱은 미포함 |
| [flow/integrals](results/flow/integrals.csv) | s가 9 이하인 z=1 시간핵의 L, h, 속도차 적분 및 가중 적분 |
| [flow/cumulative_check](results/flow/cumulative_check.csv) | 누적 Simpson 적분의 격자 세분 오차 |
| [kernel/slices](results/kernel/slices.csv) | 9,612개 단면의 두 전하 및 스칼라 결함 |
| [kernel/defects](results/kernel/defects.csv) | 시각·처방별 각 결함의 표본 최댓값. delta는 여섯 성분의 최댓값 |
| [kernel/audit](results/kernel/audit.csv) | 내부 구적 세분과 기저 10개에서 18개로의 변화 |
| [kernel/free_check](results/kernel/free_check.csv) | 별도 운동항 잔여량 폐식과 Laguerre 압축의 절대차 |
| [kernel/response](results/kernel/response.csv) | 등속점의 미분을 직접 실축 적분 및 중심차분으로 대조 |
| [kernel/cutoff](results/kernel/cutoff.csv) | 유한 IR 정지 시각의 반사핵 |
| [kernel/slopes](results/kernel/slopes.csv) | 측정 구간의 유효 지수. strict의 양의 eps에서 delta의 비교 열은 h 지수이며 무한 시간 예측값이 아님 |
| [kernel/integrals](results/kernel/integrals.csv) | s가 4.4 이하인 성긴 격자의 비국소 누적량. 정밀 대조에는 flow 사용 |
| [check/shell](results/check/shell.csv) | 단위 운동량 주위 Taylor 나머지, 국소 지수로 가중한 꼬리 표본, 반지름 1/2에서 2 사이의 운동항과의 차이를 y로 나눈 값 |
| [check/unit_gap](results/check/unit_gap.csv) | 단위 갭 대조군의 원점 B/A와 지수함수 압축의 직접 적분 |
| [check/log_derivative](results/check/log_derivative.csv) | 감마 밀도 합성 미분과 지수적분 닫힌식 비교 |
| [check/artifact](results/check/artifact.csv) | 엄격한 절단에서 음의 방향을 주는 시간의 상용로그와 정규화 부호. 수치 구간은 반올림을 포함한 추정이며 엄밀한 부호는 §5.3에서 해석적으로 증명 |

## 가정별 해석

**정규화**. 원점 Taylor 정리는 단위 갭 대조군에만 적용한다. 임계 단면의 B는 시간 단위벡터를 중심으로 측정했다. 게이지장, 고차 관측량, 절단 없는 전체 상태에 대한 결론은 포함하지 않는다.

**오차**. 비정수 차원은 1-loop 베타 함수의 연속이다. 실제 3차원에서의 강결합 검증은 없다. 자기 에너지 보완식의 고차항은 유일하지 않다. 유한 구적과 유한 기저 비교는 무한 행렬의 오차 인증을 제공하지 않는다.

**검증 범위**. [환경 기록](environment.json), [주 실행](driver.log), [재실행 비교](repeat/comparison.json), [독립 사후 검사](verification.log) 및 MANIFEST.sha256을 함께 보존했다.
