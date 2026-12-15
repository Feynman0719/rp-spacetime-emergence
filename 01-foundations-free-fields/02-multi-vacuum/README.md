# 복수 자유장의 전파

분리계와 혼합계의 외곽 속도가 같아도 느린 장의 외층 신호가 다르다. 세 번째 모멘트에서 드러나는 질량 혼합을 확인한다.

[보고서](REPORT.md) · [front](results/front.csv) · [flips](results/flips.csv) · [전체 검사 요약](results/summary.json)

이 디렉터리에서 `python3 -B verify.py`를 실행하면 저장된 검사 상태와 핵심 CSV의 수치 조건을 점검한다. 공통 판독기는 [상위 디렉터리](../_checks.py)에 있다. 전체 실험을 반복할 때는 새 출력 경로를 사용한다.

```bash
python3 -m pip install -r requirements.txt
python3 -B experiment.py ../../reruns/02-multi-vacuum
python3 -B verify.py ../../reruns/02-multi-vacuum
```

[연구 순서로 돌아가기](../../README.md)
