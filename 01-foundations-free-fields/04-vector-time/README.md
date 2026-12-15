# Maxwell·Proca의 물리 성분

물리 부분공간의 교환관계와 에너지 갭을 검사한다. 표준 Maxwell 장과 변형한 장의 외부 꼬리를 대조한다.

[보고서](REPORT.md) · [branches](results/branches.csv) · [tails](results/tails.csv) · [전체 검사 요약](results/summary.json)

이 디렉터리에서 `python3 -B verify.py`를 실행하면 저장된 검사 상태와 핵심 CSV의 수치 조건을 점검한다. 공통 판독기는 [상위 디렉터리](../_checks.py)에 있다. 전체 실험을 반복할 때는 새 출력 경로를 사용한다.

```bash
python3 -m pip install -r requirements.txt
python3 -B experiment.py ../../reruns/04-vector-time
python3 -B verify.py ../../reruns/04-vector-time
```

[연구 순서로 돌아가기](../../README.md)
