# 그래핀 논문 재현용 데모

**공개 준비용 로컬 후보입니다. 아직 공개하지 않았으며 프로젝트 라이선스와
인용 정보를 확정해야 합니다. 이번 정리에서 새 라이선스를 부여하지 않았습니다.**

저장소를 내려받은 사용자가 구조 생성, AA/AB/BA 분류, AA 도메인과 모아레
길이 계산, CPU·GPU 시간 측정을 실행할 수 있는 패키지입니다.
Isaac Sim과 Omniverse는 설치하지 않아도 됩니다.

## 처음 실행하기

Python 3.10 이상을 준비하고, 저장소 루트에서 실행합니다.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-reproduce.txt
python -m pip install --no-deps .
graphene-repro demo --device cpu
graphene-repro validate --device cpu
```

Windows PowerShell에서는 가상환경을 `.venv\Scripts\Activate.ps1`로 활성화합니다.
CPU 실행에는 NVIDIA GPU가 필요하지 않습니다. CUDA 실행에는 호환되는 GPU와
드라이버가 필요합니다. 설치 패키지 이름은 `warp-lang`입니다.

외부 라이브러리는 첫 번째 설치 명령으로 사용자 환경에 설치합니다.
이후 `--no-deps`로 이 프로젝트만 설치하여 앞서 설치한 버전을 유지합니다.
라이브러리 소스·wheel·SDK·드라이버는 저장소에 포함하지 않습니다.
간접 의존성과 빌드 도구도 pip가 별도로 설치합니다. 세 직접 의존성의 버전만
고정되어 있으며 전체 간접 의존성을 고정한 lock 파일은 아닙니다.
[자세한 설치 방법](docs/installation.ko.md)과
[외부 의존성·라이선스 안내](DEPENDENCIES.md)를 참고하세요.

기본 예제는 각도 1.1°, 양층 합계 50,700개 원자를 사용합니다.
예상 결과는 **Lmin 약 127.09594 Å, Lave 약 128.51979 Å**이며 유효 이웃은
6개입니다. 첫 실행에서는 커널을 컴파일하므로 시간이 더 걸립니다.

`results/demo/`에 계산 요약 `demo.json`, 원자별 자료 `atoms.npz`,
시각화 `demo.png`, 실행 환경과 파일 해시 `manifest.json`이 만들어집니다.
같은 명령을 다시 실행할 때에는 `--output results/demo-2`처럼 새 폴더를
지정합니다. 기존 결과가 있는 폴더는 덮어쓰지 않습니다.

## 논문 실험 실행하기

```bash
# Fig. 3의 각도·크기 조합 39개를 새로 계산하고 기존 수치와 비교
graphene-repro fig3 --device cpu --output results/fig3-cpu

# GPU에서 거리 계산 검증 및 Fig. 3 재현
graphene-repro validate --device cuda:0 --output results/validate-cuda
graphene-repro fig3 --device cuda:0 --output results/fig3-cuda

# 크기 3개로 시간 측정: GPU가 있으면 CPU·GPU, 없으면 CPU만 실행
graphene-repro benchmark --output results/benchmark-quick

# 논문 Fig. 4와 같은 크기 13개, 최대 양층 합계 1,778,700개
graphene-repro benchmark --preset paper --devices cpu cuda:0 --output results/benchmark-paper

# 계산을 새로 하지 않고 동봉된 논문 데이터로 그림 다시 그리기
graphene-repro reference-plots --output results/reference
```

CPU 시간만 측정하려면 `--devices cpu`를 사용합니다. CUDA를 명시한 경우
GPU를 사용할 수 없으면 오류로 종료합니다. 전체 크기 측정에는 충분한
시스템·GPU 메모리가 필요합니다.

기하 결과는 기준값과 허용 오차 안에서 일치하는지 검사합니다. 실행 시간은
장비·드라이버·부하에 따라 달라지므로 논문의 194.8배 자체를 합격 기준으로
삼지 않습니다. 매 반복의 시간, 중앙값, P10–P90, 실행 환경을 결과에 남깁니다.

## 수치와 그림의 기준

- 한 층의 원자 수: `6 × (shell_radius + 1)²`.
- 양층 합계: `12 × (shell_radius + 1)²`.
- Fig. 3 크기 축은 **단일층**, Fig. 4 크기 축은 **양층 합계**입니다.
- 오차율은 `100 × abs(L - Ltheory) / Ltheory`로 계산합니다.
- 길이는 Å, 각도는 도, 실행 시간은 ms입니다.
- 작은 구조에서 이웃 AA 도메인 6개를 찾지 못하면 길이는 `null`입니다.
- 이 패키지는 강체·무결함 구조를 대상으로 합니다. 정량 검증 범위는 0.5–3°입니다.

논문 수정본의 네 후보 주기 이미지 탐색과 중심 AA 클러스터 집계를 포함합니다.
벤치마크 범위를 유지하기 위해 기존 `calculate()`에 있던 결합 변환,
격자 연결선 계산, 원자 색상 버퍼 갱신도 실행합니다. 히트맵, UI, 렌더링은
측정에 포함하지 않습니다. 자세한 절차는 [재현 방법](docs/reproducibility.md)을 참고하세요.

## 공개 준비 상태

공개 전에는 회사의 최종 라이선스 정책, 코드·참조 데이터의 배포 권한,
외부 의존성과의 결합 조건을 확인하고 `LICENSE.txt`, 패키지의 라이선스
메타데이터, 확정된 논문·저장소 인용 정보를 반영해야 합니다.
이번 정리에서 라이선스나 임시 `CITATION.cff`를 부여하지 않았습니다.
외부 라이브러리는 각 제공자의 약관을 따릅니다. 별도 설치 방식 자체가
라이선스 호환성 판단을 대신하지는 않습니다.

