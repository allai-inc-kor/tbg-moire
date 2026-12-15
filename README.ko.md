# TBG-Moiré

[GNU AGPL v3 전용](LICENSE.txt) · [별도 상용 계약 안내](LICENSE-COMMERCIAL.md)

다음 논문의 수치 계산을 재현하는 패키지입니다.
Seongin Kim, Yong-Gak Kim, Sungho Choi, Jinyeong Wang, Sangyun Lee,
[*A GPU-Native Atom-Resolved Framework for Moiré Analysis of Twisted Bilayer
Graphene*](https://arxiv.org/abs/2611.36624v1), **arXiv:2611.36624v1**,
2026년 11월 26일.

저장소를 내려받은 사용자가 구조 생성, AA/AB/BA 분류, AA 도메인과 모아레
길이 계산, CPU·GPU 시간 측정을 실행할 수 있는 패키지입니다.
Python 패키지와 실행 명령의 이름은 `graphene-repro`입니다.
Isaac Sim과 Omniverse는 설치하지 않아도 됩니다. 논문의 Omniverse 대화형
애플리케이션은 포함하지 않으며 아래 범위의 수치 계산과 정적 그림을 제공합니다.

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

아래 표는 [arXiv v1](https://arxiv.org/html/2611.36624v1)을 기준으로 합니다.
표의 명령 앞에는 `graphene-repro`를 붙이고, 실행마다 새 출력 폴더를 사용하세요.

| 논문 내용 | 명령 | 출력과 재현 범위 |
| --- | --- | --- |
| Fig. 1: 구조와 계산 흐름 | `demo --device cpu` | `demo.json`, `atoms.npz`, `demo.png`에 수치 상태와 정적 분석 그림을 저장합니다. 개념도와 Fig. 1(c)의 Omniverse 화면은 재현하지 않습니다. |
| Fig. 2: registry와 AA 도메인 분석 | `demo --angle 5 --device cpu --output results/fig2-analysis` | 좌표·분류·registry 거리·AA 중심을 저장합니다. 정적 그림은 기준 평면 좌표를 사용하며 논문의 전체 패널 구성, 가우시안 격자 히트맵, 여섯 이웃 연결선은 재현하지 않습니다. |
| Fig. 3: 각도·크기에 따른 길이 | `fig3 --device cpu --output results/fig3-cpu` | 39개 조건을 새로 계산해 참조 길이와 0.002 Å 이내인지 검사하고 `angle_sweep.csv`, `size_sweep.csv`, `fig3.png`를 저장합니다. |
| Fig. 4: CPU·GPU 시간 측정 | `benchmark --preset paper --devices cpu cuda:0 --output results/benchmark-paper` | 논문과 같은 크기·측정 절차로 새 시간을 측정하고 `samples.csv`, `timing.csv`, `speedup.csv`, `fig4.png`를 저장합니다. 시간은 장비에 따라 달라집니다. |
| Fig. 3·4: 기존 참조 데이터 | `reference-plots --output results/reference` | 동봉된 데이터에서 CSV 요약과 `fig3.png`, `fig4.png`를 다시 만듭니다. 새 시뮬레이션이나 시간 측정을 수행하지 않습니다. |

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

논문의 최대 크기인 양층 합계 1,778,700개 원자에서 기록된 값은
**단일 스레드 NVIDIA Warp CPU 52.718 ms / RTX 5090 GPU 0.2706 ms = 약 194.8배**입니다.
0°→1° 각도 변경의 핵심 계산 완료 시간을 측정하며 호출 비용과 장치 동기화를
포함합니다. 초기화·메모리 할당·JIT 컴파일·준비 실행·히트맵·UI·렌더링·파일 쓰기는
제외합니다. 전체 애플리케이션의 속도 향상이나 별도로 최적화한 멀티코어 CPU
구현과의 비교를 뜻하지 않습니다.

기하 결과는 기준값과 허용 오차 안에서 일치하는지 검사합니다. 실행 시간은
장비·드라이버·부하에 따라 달라지므로 194.8배 자체를 합격 기준으로 삼지 않습니다.
매 반복의 시간, 중앙값, P10–P90, 실행 환경을 결과에 남깁니다.

## 수치와 그림의 기준

- 한 층의 원자 수: `6 × (shell_radius + 1)²`.
- 양층 합계: `12 × (shell_radius + 1)²`.
- Fig. 3(b)와 Fig. 4의 크기 축은 모두 논문 캡션과 같은 **양층 합계**입니다.
- `shell_radius=320`이면 한 층은 618,246개, 양층 합계는 **1,236,492개**입니다.
- 오차율은 `100 × abs(L - Ltheory) / Ltheory`로 계산합니다.
- 길이는 Å, 각도는 도, 실행 시간은 ms입니다.
- 작은 구조에서 이웃 AA 도메인 6개를 찾지 못하면 길이는 `null`입니다.
- 이 패키지는 강체·무결함 구조를 대상으로 합니다. 정량 검증 범위는 0.5–3°입니다.

첫 저장소 후보의 Fig. 3(b)는 한 층의 원자 수로 표시되어 있었습니다.
양층 합계로 바꾼 것은 표시 기준의 수정이며 shell radius, 참조 데이터와 계산된
길이는 그대로입니다. 생성되는 CSV에는 두 원자 수 정의가 모두 들어 있습니다.

논문 수정본의 네 후보 주기 이미지 탐색과 중심 AA 클러스터 집계를 포함합니다.
벤치마크 범위를 유지하기 위해 기존 `calculate()`에 있던 결합 변환,
격자 연결선 계산, 원자 색상 버퍼 갱신도 실행합니다. 히트맵, UI, 렌더링은
측정에 포함하지 않습니다. 자세한 절차는 [재현 방법](docs/reproducibility.md)을 참고하세요.

## 인용

방법이나 참조 데이터를 연구에 사용하면 위의 논문을 인용하세요.
[CITATION.cff](CITATION.cff)에는 소프트웨어 저자를 **ALL.AI Inc.**로,
우선 인용할 논문의 저자를 기존 5인으로 구분해 기록했습니다.
[영문 README의 BibTeX](README.md#citation)를 복사해 사용할 수 있습니다.

재현에 사용한 저장소 주소와 정확한 커밋(`git rev-parse HEAD`)도 함께 기록하세요.
패키지 버전 `0.1.0`은 현재 검토판의 버전이며 공개 릴리스 태그나 소프트웨어
아카이브 DOI는 아직 없습니다. 인용 정보는 소프트웨어 라이선스를 부여하지 않습니다.

## 라이선스

Copyright (c) 2026 ALL.AI Inc.

별도 표시가 없는 자체 코드, 스크립트, 테스트, 문서 및 동봉한 참조 데이터에는
저작권이 적용되는 범위에서 [GNU AGPL 제3판](LICENSE.txt)만 적용합니다
(`AGPL-3.0-only`). [외부 의존성](DEPENDENCIES.md) 등 제3자 자료는 각자의 약관을 따릅니다.

기업도 AGPL 조건을 준수하면 별도 계약이나 ALL.AI에 대한 라이선스 비용 없이
상업적으로 이용할 수 있습니다. 논문 인용은 권장 사항입니다.
배포 시에는 AGPL 제4~6조를 따르며, 수정한 프로그램이 네트워크를 통한 원격
상호작용을 지원하면 제13조에 따라 해당 이용자가 그 버전의 소스 코드를
무료로 받을 수 있도록 눈에 잘 띄게 안내해야 합니다.

AGPL이 허용하는 범위를 넘어서는 권한이 필요하면
[별도 상용 계약 안내](LICENSE-COMMERCIAL.md)를 참고하세요.
