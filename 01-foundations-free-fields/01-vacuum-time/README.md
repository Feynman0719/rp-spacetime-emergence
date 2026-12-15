# 같은 진공에서의 시간발전

여섯 생성자의 공분산과 반쪽 엔트로피를 비교한다. 고정된 부스트의 두 관계와 원뿔 밖 검출기 응답을 함께 살펴본다.

[보고서](REPORT.md) · [boost](results/boost.csv) · [integrals](results/integrals.csv) · [전체 검사 요약](results/summary.json)

이 디렉터리에서 `python3 -B verify.py`를 실행하면 저장된 검사 상태와 핵심 CSV의 수치 조건을 점검한다. 공통 판독기는 [상위 디렉터리](../_checks.py)에 있다. 전체 실험을 반복할 때는 새 출력 경로를 사용한다.

```bash
python3 -m pip install -r requirements.txt
python3 -B experiment.py ../../reruns/01-vacuum-time
python3 -B verify.py ../../reruns/01-vacuum-time
```

[연구 순서로 돌아가기](../../README.md)
