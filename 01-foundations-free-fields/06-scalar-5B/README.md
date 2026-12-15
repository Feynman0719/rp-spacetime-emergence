# 비가환 혼합과 두 특성속도

질량 행렬과 공간 미분 행렬이 가환하지 않는 예에서 두 고주파 기울기, 원뿔 밖 응답과 방사형 차분의 수렴을 확인한다.

[보고서](REPORT.md) · [mixed_slopes](results/mixed_slopes.csv) · [radial](results/radial.csv) · [전체 검사 요약](results/summary.json)

이 디렉터리에서 `python3 -B verify.py`를 실행하면 저장된 검사 상태와 핵심 CSV의 수치 조건을 점검한다. 공통 판독기는 [상위 디렉터리](../_checks.py)에 있다. 전체 실험을 반복할 때는 새 출력 경로를 사용한다.

```bash
python3 -m pip install -r requirements.txt
python3 -B experiment.py ../../reruns/06-scalar-5B
python3 -B verify.py ../../reruns/06-scalar-5B
```

[연구 순서로 돌아가기](../../README.md)
