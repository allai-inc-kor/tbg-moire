# 설치와 실행

Python 3.10을 기준으로 검증한 패키지입니다. Python 3.10 이상을 요구하며,
다른 Python·운영체제 조합은 해당 환경에서 확인해야 합니다. Isaac Sim과
Omniverse는 필요하지 않습니다. 외부 패키지를 내려받을 인터넷 연결이 필요합니다.

## Linux와 macOS

이 저장소의 루트 폴더에서 실행합니다.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-reproduce.txt
python -m pip install --no-deps .
graphene-repro demo --device cpu
graphene-repro validate --device cpu
```

Ubuntu에서 venv 모듈이 없다는 오류가 나면 운영체제 패키지 관리자로 해당
Python 버전의 venv 지원을 먼저 설치합니다. macOS에서 지원되는 패키지 wheel과
Python 버전을 확인하세요. macOS 실행은 기존 로컬 검증 대상에 포함되지 않았습니다.

## Windows PowerShell

```powershell
py -3.10 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements-reproduce.txt
.\.venv\Scripts\python.exe -m pip install --no-deps .
.\.venv\Scripts\python.exe -m graphene_repro demo --device cpu
.\.venv\Scripts\python.exe -m graphene_repro validate --device cpu
```

가상환경의 Python을 직접 실행하므로 PowerShell 활성화 스크립트의 실행 정책을
바꿀 필요가 없습니다. Windows 실행은 기존 로컬 검증 대상에 포함되지 않았습니다.

## 외부 라이브러리와 GPU

`requirements-reproduce.txt`는 `warp-lang==1.13.0`, `numpy==2.2.6`,
`matplotlib==3.10.7`을 설치합니다. 패키지의 간접 의존성과 빌드 도구는 pip가
별도로 구합니다. 프로젝트의 소스 폴더에 라이브러리를 복사하지 않습니다.

기본 CPU 실행에는 NVIDIA GPU가 필요하지 않습니다. CUDA 실행을 선택할 때는
지원되는 NVIDIA GPU와 드라이버가 필요합니다. [Warp 설치 안내](https://nvidia.github.io/warp/installation.html)를
따라 환경을 준비한 후 다음을 실행합니다.

```bash
graphene-repro validate --device cuda:0
graphene-repro demo --device cuda:0 --output results/demo-cuda
```

CUDA를 명시했는데 사용할 수 없으면 프로그램이 오류로 종료합니다.
`warp`라는 다른 패키지 대신 `warp-lang`을 설치해야 합니다.
라이선스 조건은 [DEPENDENCIES.md](../DEPENDENCIES.md)를 참고하세요.

## 결과와 재현

첫 실행에는 Warp 커널 컴파일 시간이 포함됩니다. 같은 출력 폴더에 결과가
이미 있으면 `--output results/demo-2`처럼 새 경로를 지정하세요.
환경 기록은 실행 결과의 `manifest.json`에 저장됩니다. 간접 의존성을 포함한
전체 설치 버전을 별도로 남기려면 다음을 실행합니다.

```bash
python -m pip freeze > results/environment-installed.txt
```

위 명령은 데모 실행으로 `results/`가 만들어진 뒤 실행합니다. 논문 실험과
시간 측정은 [한국어 README](../README.ko.md), 수치 정의와 검증 조건은
[재현 방법](reproducibility.md)을 참고하세요.

## 개발 테스트

가상환경에서 실행합니다. 테스트 결과와 캐시는 공개 소스에 포함하지 않습니다.

```bash
python -m pip install -r requirements-reproduce.txt
python -m pip install 'pytest>=8,<9'
python -m pip install --no-deps -e .
python -m pytest -q
```
