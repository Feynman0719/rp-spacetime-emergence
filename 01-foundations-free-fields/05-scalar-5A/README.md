# 단일 스칼라와 Gaussian 진공

장만 보았을 때의 국소성과 정준쌍 전체의 국소성이 갈리는 예를 확인한다. 임계 속도 부근에서 역방향 에너지의 부호를 비교한다.

[보고서](REPORT.md) · [stability](results/stability.csv) · [exterior_profile](results/exterior_profile.csv) · [전체 검사 요약](results/summary.json)

이 디렉터리에서 `python3 -B verify.py`를 실행하면 저장된 검사 상태와 핵심 CSV의 수치 조건을 점검한다. 공통 판독기는 [상위 디렉터리](../_checks.py)에 있다. 전체 실험을 반복할 때는 새 출력 경로를 사용한다.

```bash
python3 -m pip install -r requirements.txt
python3 -B experiment.py ../../reruns/05-scalar-5A
python3 -B verify.py ../../reruns/05-scalar-5A
```

[연구 순서로 돌아가기](../../README.md)
