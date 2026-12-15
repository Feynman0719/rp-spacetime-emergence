# 6C-N4 재계산 안내

[핵심 결과와 가정](RESULTS.md) · [14쪽 핵심 증명](PROOF.pdf) · [증명 원문](PROOF.md) · [전체 논문 PDF](paper.pdf) · [Markdown 원고](REPORT.md) · [검산 기록](verification.log) · [두 실행 비교](repeat/comparison.json)

3+1차원 실수 스칼라장에 대한 연구다. 보고서 2쪽의 절 번호와 각 쪽 아래의 메뉴는 내부 링크이다. 가장 짧은 검토 순서는 §1.1의 가정, §4.4와 §5.2의 거리·필터 식, §1.28 및 §§1.40–1.46의 직접 공변성, §§1.62–1.75의 차수 축소, §§8.6–8.26의 무한 연속대와 §8.27의 형식적 반례, §9.4의 판정표다. 직접 공변성의 증명은 §§1–3, 6–7에 있다.

**장거리 필터.** [차수 재귀](code/degree.py)의 all 표에서 shift와 subdiagonal은 $x=2\lambda-9$에 적용한 세 항 재귀의 대각과 다음 부대각이다. $P_0=1$부터 $P_{j+1}=((x-a_j)P_j-b_j P_{j-1})/b_{j+1}$, $b_0=0$으로 복원하면 공통 상수를 제외하고 정규직교 기저를 얻는다. modes 표에서 coef는 이 기저에서의 최적 방향이고 너무 작은 항은 logcoef를 쓴다. P의 로그 원소들은 각 Padé 다항식을 최고차 계수 절댓값 1로 나눈 값이다. six의 원소는 본문 §5.9처럼 지수와 거리 거듭제곱을 떼어 낸 값이다. 중간 입력을 반올림한 거대 단항식 계수의 직접 미분은 수치적으로 불안정하다.

**결론의 범위.** 네 반사의 전체 다항식 RP, 병진 불변 실수 확률 초함수, 완만한 고정 차수 모멘트와 $C\in C_0$에서 서로 다른 네 점의 회전 불변성을 증명했다. 임의로 느린 KL 꼬리에서 접촉항이 남을 가능성은 §1.46에 따로 표시했다. §1.56은 무질량 원자와 연속대가 있어도 성립하는 조항을 구분한다. 한쪽 시간 시험에 대한 6차 모멘트의 충분조건과 유계 함수 RP의 별도 결론은 §§1.50–1.55에 있다. §§1.57–1.61에는 끝에서의 6차 발산 한계와 연속 8점 시험을 추가했다. KL 감쇠의 양의 지수가 한 수열에서만 있어도 동차 $Q_{22}$만으로 분포 전체가 불변이다. 감쇠율을 모를 때 비일치점에는 3차 RP로 충분하다. 5차에서는 접촉항까지 분류했다. 에르고딕성은 질량 지수 모멘트가 있는 경우의 Gaussian성에서 사용했다. 정리 E는 질량 간극이 있는 경우이고 §3.5의 따름정리 E0는 영에너지 원자의 부재로 간극 가정을 제거한다. 구성한 비등방 확률장에서는 2차 압축으로 음수를 얻었다. 실제 확률법칙과 형식적 4차 누적량 절단은 §4.1과 §9.2에서 나누었다. 독립적인 정리 심사나 형식 검증은 거치지 않았다.

## 보존 자료 검사

이 디렉터리에서 실행한다. 모듈 목록은 [requirements.txt](requirements.txt)에 있고 원래 실행 환경은 [environment.json](environment.json)에 있다. Python 3.13.2, NumPy 2.2.4, SciPy 1.15.2, SymPy 1.13.3, mpmath 1.3.0, Matplotlib 3.10.8, python-flint 0.9.0을 사용했다. 결과 파일과 계산 모듈만 확인할 때는 별도 TeX 환경이 필요 없다.

```sh
shasum -a 256 -c MANIFEST.sha256
python3 -B verify.py
```

[verify.py](verify.py)는 주 계산 모듈을 가져오지 않는다. 데이터 및 소스 해시, 검사 상태와 행 수를 확인한다. 선형 노름의 독립 공간운동량 적분, 저장한 행렬의 다중정밀도 Rayleigh 몫과 고유값, 유리수 부등식, Bessel 식과 위상공간의 일치 등을 재검사한다. 65자리 검산은 저장된 행렬 원소를 읽을 때부터의 정밀도다. 적분 입력 전체를 구간산술로 인증한 자료는 아니다. §8.8의 유한 부등식에는 구적값이 들어가지 않는다. §8.11의 행렬에는 Arb 구간을 사용했다. 별도 검산은 저장된 Bessel 계산 결과 구간에서 출발하여 24개 시험벡터의 부호와 매끄러운 범프 오차를 유리수로 확인한다. §8.14의 행렬식 상한 34건에도 같은 유리수 검사를 썼다. §8.18의 156개 구간 행렬식과 범프 16개도 유리수 상계로 다시 확인했다. §1.75에서는 132항과 Arb 210자리 연산으로 64개 원소의 구간을 정했다. 별도 코드는 저장한 정수 구간에서 40개 행렬식의 부호를 재검사한다. Python의 assert를 활성화한 기본 모드가 필요하다.

## 전 계산 재실행

```sh
python3 -B code/reproduce.py ../n4-one
python3 -B code/reproduce.py ../n4-two --against ../n4-one
```

다른 환경에서는 필요하면 가상환경에서 먼저 `python3 -m pip install -r requirements.txt`로 동일한 버전을 준비한다. 재실행은 새 경로만 허용한다. 두 번째 명령은 첫 번째와 CSV, 계산별 요약 JSON, 그림의 원시 SHA-256을 비교한다. 동봉한 판본과 새 실행 자체를 비교하려면 다른 새 경로에 `python3 -B code/reproduce.py ../n4-replay --against .`을 쓴다. 다른 라이브러리·CPU·글꼴에서는 끝자리나 PNG 바이트가 달라질 수 있다. 이 경우 비교 프로그램은 차이 목록을 기록한 뒤 0이 아닌 종료값을 낸다. 수치 오차 검사는 계산별 `summary.json`과 검산 로그에서도 확인할 수 있다.

- 41개 실험군을 독립 프로세스로 차례대로 실행한다. 선형대수 스레드는 1로 제한했다. 같은 환경에서 두 차례 실행에 각각 140초, 143초가 걸렸다. 네트워크 접속은 필요 없다.
- [원 실행](driver.log)과 [재실행](repeat/driver.log)에 명령·경로·시각이 남아 있다. UTC 기록을 사용하며 실험별 고정 시드도 보존했다. 원래 작업 경로를 다시 만들 필요는 없다.
- [결과 요약](summary.json)에 검사 381개, CSV 305개, 107,909개 자료행을 집계했다. [첫 해시](data_hashes.json)와 [두 번째 해시](repeat/data_hashes.json)가 가리키는 364개 파일은 CSV 305개, 실험별 요약 41개, PNG 18개이다. 시각이 들어간 로그는 이 두 실행 비교에서 제외했다.
- 두 번째 실행은 해시가 같은 대용량 CSV와 PNG를 중복 저장하지 않았다. 두 번째 실행의 계산별 로그와 요약은 `repeat/results`에 따로 보존했다. 전체 묶음의 `MANIFEST.sha256`은 자신의 파일을 제외한 산출물에 대해 작성했다.

## 질문별 자료 위치

각 링크와 같은 폴더에 개별 `run.log`, `summary.json`, 추가 CSV가 있다. 계산은 모두 고정된 구적과 대수식으로 하며 확률장 표본을 무작위로 추정한 결과가 아니다.

|검사|주요 CSV|읽는 법|
|---|---|---|
|삼중 접촉항 J0|[핵](results/source/kernel.csv), [반사형](results/source/gram.csv), [통상 양성](results/source/ordinary.csv)|`complete=1`은 모든 차수의 RP가 있는 형식, 0은 연결 6점 생략이다. 양쪽 모두 실제 확률법칙이 없으며 `sign`은 (8.61)의 부호다.|
|한 시험의 충분조건|[역산](results/cyclic/inverse.csv), [모멘트](results/cyclic/moments.csv), [방향](results/cyclic/tilt.csv)|§§1.76–1.78에서 네 법선의 전방 병진과 지수 모멘트가 없는 1차원 대조군을 검사했다.|
|3차 RP와 사영|[축 제거](results/project/remove.csv), [작은 고유값](results/project/shells.csv), [정수 구간 중심](results/project/integer.csv), [부호](results/project/pivots.csv)|정리 F3′과 §1.75의 형식적 대조군이다. `normalized_min`은 배정밀도, `min_mp`는 고정밀도다. 부호는 구간·정수 인증을 따른다.|
|5차 RP와 원거리 추정|[유리수 모멘트](results/vieta/identity.csv), [표지](results/vieta/kernel.csv), [중심 이동](results/vieta/centers.csv)|1차원 대조다. `p`는 먼 다항식의 차수, `ratio`는 계산값을 상계로 나눈 수다.|
|두 직교 절단|[복소 변수](results/finite/columns.csv), [대각 정규화](results/finite/gram.csv), [경로 여유](results/finite/paths.csv)|한 열과 열 사이에는 다른 법선을 쓴다. 거리에 관한 거듭제곱과 각도 적분을 비교했다.|
|두 쌍의 기하|[전체 집계](results/pairs/triples.csv), [절단 경로](results/pairs/paths.csv), [좌표표](results/pairs/vectors.csv)|경로 0, 1, 2, 3은 동시 분리, 한 이동, 두 이동, 평행사변형 대각을 뜻한다. 법선은 축 순, 다음은 두 축을 사전식으로 고른 차와 합 순이다.|
|거리와 6점|[competition](results/distance/competition.csv), [degree2](results/distance/degree2.csv), [crossings](results/distance/crossings.csv)|`log_ratio`는 교차항 **제곱** 대 대각곱의 자연로그다. 양수면 위반이다. 먼 거리에서는 직접 곱한 행렬식의 언더플로에 주의한다. $L\ge40$에서 `sign=log`는 `log_ratio`로 읽으라는 표시다.|
|최적 다항식의 검출 경계|[계수](results/degree/constants.csv), [로그 비율](results/degree/all.csv), [직교기저 계수](results/degree/modes.csv), [거리별 경계](results/degree/critical.csv), [최소 고유값](results/degree/gram.csv), [6점](results/degree/six.csv), [그림](figures/degree.png)|§§5.6–5.9의 거리 변수는 R=2L이다. kind 0은 균등 연속대 Padé 마디, 1은 실제 선형 반사 노름에서 최적화한 계수다. 시간과 공간의 단위는 m=1이다.|
|다항식 필터|[filtered](results/pade/filtered.csv), [nodes](results/pade/nodes.csv)|`N`은 한 입자 제거 뒤 추가 차수다. 실제 연속대로 대각을 계산한다.|
|최적 선형 행|[optimal](results/spectrum/optimal.csv), [projection](results/spectrum/projection.csv)|`filtered`는 극점 제거, `unrestricted`는 전체 선형 시험에 대한 비용을 6점 대각으로 나눈 값이다.|
|1–4차 Gram|[degrees](results/gram/degrees.csv), [행렬](results/gram/selected_matrices.csv), [벡터](results/gram/optimizers.csv)|`generalized`는 통상 모멘트 행렬을 기준으로 한 일반화 최소 고유값이다.|
|두 쌍의 전달핵|[exchange](results/exchange/exchange.csv)|형식적 4점 자료다. `class`는 반사 부류, `k`는 전달 결합이다.|
|비선형 곱|[difference](results/nonlinear/difference.csv), [precise_difference](results/nonlinear/precise_difference.csv)|지지 경계에서 차분 지수 2와 4를 구별한다.|
|복합장 외부 구간|[laguerre](results/angular/laguerre.csv), [hankel](results/angular/hankel.csv)|기저 크기와 이동량을 바꾼 검사다.|
|8차 조화 꼭짓점|[gram](results/eighth/gram.csv), [harmonic](results/eighth/harmonic.csv)|`distance`는 두 중심의 거리다. `log10ratio`만 상용로그다.|
|공유 열핵과 표지|[first](results/heat/first.csv), [gram](results/heat/gram.csv), [delayed](results/heat/delayed.csv), [인증](results/heat/certified.csv)|두 지표는 모두 차수 2다. `log_corr`는 $Q_{12}/\sqrt{Q_{11}Q_{22}}$의 자연로그이고 `normalized_min`은 대각을 1로 맞춘 최소 고유값이다.|
|교환 증명|[projector](results/logic/projector.csv), [paths](results/logic/paths.csv), [jets](results/logic/jets.csv)|유한 다항식, 기하 경로, 유한체 랭크 대조다.|
|원뿔|[resolvent](results/cone/resolvent.csv), [quadrant](results/cone/quadrant.csv)|축과 기울어진 좌표에서 같은 이동을 계산한다.|
|삽입 상계|[bounds](results/insertion/bounds.csv), [nonergodic](results/insertion/nonergodic.csv)|Gaussian 계산과 에르고딕성이 없는 경계 예를 구분한다.|
|복소각|[depth](results/tube/depth.csv), [cover](results/tube/cover.csv)|고차 복제 깊이와 유한 배치 덮개를 검사한다.|
|실수 모멘트|[cuts](results/strings/cuts.csv), [walk](results/strings/walk.csv)|복소 Wick 내적과 각도 띠의 폭 반복을 검산한다.|
|가정의 경계|[planar](results/limits/planar.csv), [cubature](results/limits/cubature.csv), [복소 회전](results/limits/rotated_clusters.csv)|횡단 스미어 및 접촉항이 **있는** 유계 RP 실패 사례 및 양 끝 묶음의 귀납 대조다.|
|다항식 RP와 고차 귀납|[strip](results/outer/strip.csv), [recut](results/outer/recut.csv), [powers](results/outer/powers.csv), [hermite](results/outer/hermite.csv)|§1.18의 두 묶음 재절단, 각도 차트와 모멘트의 지수를 대조한다.|
|최고 모드|[ranks](results/highest/ranks.csv), [majorant](results/highest/majorant.csv), [derivative](results/highest/derivative.csv)|12개 점의 소거 조건을 유한체에서 검사했다. `nullity`는 영공간 차원이다.|
|8차 곱과 로그정규 곱|[first](results/product/first.csv), [modes](results/product/modes.csv), [Gram](results/product/gram.csv)|I과 II에서는 `degree`가 8, 2이다. `eta`는 혼합 매개변수다.|
|더 높은 문턱|[first](results/hidden/first.csv), [구간](results/hidden/gram.csv), [유리수](results/hidden/witness.csv), [행렬식](results/hidden/pivots.csv)|III에서 `first_size`는 처음 검출된 행렬 크기이다. 0은 상한까지 미검출이라는 뜻이다. `eig_lower, eig_upper`의 구간은 대각 정규화 뒤 최솟값을 양쪽에서 제한한다.|
|상대 미분|[orders](results/jet/orders.csv), [six_points](results/jet/six_points.csv), [lines](results/jet/lines.csv)|유리수 지수 비교, 유한체 랭크와 차수 하한을 분리했다.|
|점 제곱과 분리된 쌍|[행렬](results/resolved/gram.csv), [검출](results/resolved/first.csv), [구간](results/resolved/cert.csv), [각도](results/resolved/angular_modes.csv)|IV의 `offset`은 두 장 사이 거리, `T`는 반사한 중심차다. `strictly_negative=0`은 이 구간 추정으로 부호 미결이다.|
|허수각 성장률|[성장](results/order/order.csv), [각도 계수](results/order/fourier.csv), [해석적 연장](results/order/continuation.csv)|III의 연결항과 IV의 상대 미분값은 로그로 저장했다. 성장률은 마지막 17개 점을 사용했다.|
|정사각형에서 직교 절단|[두 절단](results/square/cuts.csv), [직교 이동](results/square/shifts.csv), [최고 모드](results/square/modes.csv)|operator가 1인 대조군은 미분장으로, 감쇠 KL 조건을 벗어난다.|
|회전 평균이 0인 법칙 V|[첫 검출](results/contrast/first.csv), [전수 격자](results/contrast/scan.csv), [인증](results/contrast/cert.csv), [범프](results/contrast/smooth.csv)|두 길이를 섞어 얻은 90자리 계산이다. 큰 거리에서 정규화한 음의 값도 절댓값이 1을 넘을 수 있다.|
|법칙 VI의 평면 시험|[축소](results/critical/shrink.csv), [8차 조화](results/critical/top.csv), [첫 검출](results/critical/first.csv), [반사형](results/critical/gram.csv)|`geometry=0`은 정사각형, `geometry=1`은 횡단 간격 1인 두 쌍이다. `W1, W2, conn1, conn2, conn12`는 결합 상수를 포함한 자연로그다.|
|법칙 VII의 이중 특이성|[두 시간합](results/twins/gram.csv), [정확한 비율](results/twins/ratios.csv), [첫 검출](results/twins/first.csv)|두 시간합을 독립적으로 바꿨다. `exact_corr4`는 정규화 교차항의 **네제곱**이다.|
|법칙 VIII의 두 극한|[반사형](results/faces/gram.csv), [유리수](results/faces/bound.csv), [8차 계수](results/faces/precise.csv)|`mode=0`은 반사 거리, 1은 내부 길이를 줄인다. 각도 계수의 직접 계산에는 94자리를 썼다.|
|법칙 IX의 실수 검사|[한 행](results/masked/diagonal.csv), [첫 검출](results/masked/detected.csv), [두 선도 검사](results/masked/probes.csv)|`normalized`는 같은 위치에서 양의 Wick 대각으로 나눈 값이다. 음수이면 실제 차수 2에서 실패한다.|
|법칙 IX의 각도 검사|[8차](results/masked/eighth.csv), [극한](results/masked/limits.csv), [복소각](results/masked/analytic.csv), [역변환](results/masked/inversion.csv)|`corr_square`는 교차항의 **제곱**이다. `analytic`은 정칙 연장의 필요조건을 검사한다. 실수 배치의 최소값과 구분한다.|
|거듭제곱 UV 추정|[각도 다항식](results/ward/interpolate.csv), [수반 미분](results/ward/adjoint.csv), [시간 적분](results/ward/time.csv), [희박한 질량대](results/ward/gap.csv)|유리수 항등식과 두 방식의 KL 적분이다. 두 연속대 족의 장기 거동은 §1.39에 있다.|
|정리 G와 N|[기저](results/remote/frames.csv), [분할](results/remote/tree.csv), [행렬 측도](results/remote/young.csv), [중심 운동량](results/remote/spectral.csv)|격자 표본과 행렬 모형으로 추정의 유한 계산을 검산한다. 대조용 측도가 새로운 확률장을 주는 것은 아니다.|
|로그 감소|[로그 질량대](results/mark/density.csv), [희박 사건](results/mark/rare.csv)|후자는 실제 4차원 장의 예에 해당하지 않는다.|
|한쪽 시험과 반사 에너지|[KL 비교](results/sharp/kl.csv), [에너지](results/sharp/energy.csv), [삼각형](results/sharp/increments.csv), [계수](results/sharp/polynomial.csv)|시간변수 하나에서의 가역 부호 갱신 과정이다. `singular=1`은 에너지 몫에서 제거 가능한 특이점을 표시한다.|
|6점 중앙 절단|[구간식](results/median/resolvent.csv), [계수](results/median/words.csv), [유리수](results/median/fraction.csv), [비용](results/median/cost.csv)|곱을 시간순으로 정렬한 결과와 필터 변수의 생성자를 대조했다. `allU`와 `replaced`는 §1.59에서 $s^6/720$을 곱한 값이다.|
|무질량 시험|[열핵과 급수](results/infra/window.csv), [기울기](results/infra/slope.csv)|등방 원점 특이성을 가정한 (1.162)의 검사다.|

## 기호와 입력

- §§4–5에서 $m=Z=1$, 범프 반지름은 $0.7$, $b_P=1/4$, 기준 $\kappa=0.02$이다. `full=0,1`은 꼭짓점의 외선 $G_1,C$, `normal=0,1`은 축·좌표 교환이다. `law=0,1`은 형식적 절단·실제 Poisson 법칙을 뜻한다. `both=1`이면 $L_f=L_g=L$이고 `both=0`이면 $L_g=1$이다. 필터의 `distance`는 $R=L_f+L_g$이다. `nu`는 진동 시험의 주파수다.
- §§8.6–8.8에서 `pole=0,1`은 $Z=0,1$이다. `layout=0,1,2`는 순서대로 $(t_1,t_2)=(1,2),(1,1),(2,1)$이다. `first_N=0`과 `negatives=0`의 조합은 해당 표본에서 음수가 없었다는 뜻이다. 껍질 폭은 $1/2$이다. `integrals.csv`에서 `wick1,wick2,conn1,conn2,conn12`는 자연로그이며 연결항은 $\kappa$를 뺐다. `delayed.csv`는 $K_1=1,K_2=2,t_1=1,t_2=L$의 별도 검사다.
- §8.11에서 `T0, spacing`은 첫 중심차와 시각 간격이다. `normal=0,1`은 축과 대각이다. `minus_log10_eps`의 값이 `k`이면 반경 $10^{-k}$의 적분 1 비음 범프로도 위반이 유지된다. 유리수 벡터는 지수를 곱한 행렬에 적용하며, 실제 시험 계수에는 각 시각에서 $e^{2t_i}$를 곱한다.
- §8.12–8.14의 IV에서 `pole`은 $Z$, `eta`는 Poisson 강도에 곱하는 $\eta$이다. 점 제곱과 간격을 둔 쌍의 두 시각 검사는 표지를 바꾸는 $\tau$에 무관하다. `angles.csv`의 각도 신호와 `angular_modes.csv`의 계수는 $\eta\tau$로 나눈 것이다. 허용 $\tau$를 1이라고 둔 결과가 아니다.
- `code/bench.py`는 출력과 환경 설정, `code/radial.py`는 방사 적분, `code/bands.py`는 열핵 모형의 공통 껍질 적분, `code/cutmass.py`는 법칙 VIII–IX의 공통 질량 적분, `code/plots.py`는 그림 생성, `code/reproduce.py`는 실행 순서를 담당한다. 나머지 41개 스크립트 이름은 `results`의 하위 디렉터리 이름과 같다.
- [TeX 원고](paper.tex)는 이 디렉터리에서 XeLaTeX로 두 번 컴파일할 수 있다. ko.TeX, 은바탕·은돋움, TeX Gyre Pagella와 Heros가 필요하다. 본문·책갈피·길잡이는 TeX에 포함되어 있다. 제공 PDF의 위쪽 표제와 아래쪽 절 이동 메뉴는 후처리에서 추가했다.

