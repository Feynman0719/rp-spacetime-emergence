# 페르미온과 스펙트럼

질량별 허용 블록의 차원, 입자와 정공의 안정성, 유클리드 전파에서의 복원 오차를 검사한다.

[보고서](REPORT.md) · [controls](results/controls.csv) · [euclidean](results/euclidean.csv) · [전체 검사 요약](results/summary.json)

이 디렉터리에서 `python3 -B verify.py`를 실행하면 저장된 검사 상태와 핵심 CSV의 수치 조건을 점검한다. 공통 판독기는 [상위 디렉터리](../_checks.py)에 있다. 전체 실험을 반복할 때는 새 출력 경로를 사용한다.

```bash
python3 -m pip install -r requirements.txt
python3 -B experiment.py ../../reruns/03-fermion-time
python3 -B verify.py ../../reruns/03-fermion-time
```

[연구 순서로 돌아가기](../../README.md)
