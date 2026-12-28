# Vision-Guided Drawing Robot

> A simulated 5-joint manipulator with a wrist-mounted RGB-D camera finds a cube, views the face with a drawing head-on, and redraws that single-stroke drawing on paper at 2x scale. It is written in MATLAB and runs in CoppeliaSim. This is an individual course project tested only in an ideal, noise-free simulation, not on a real robot.

![하트를 그리는 실행 장면](media/demo.gif)

<sub>하트 모양 실행 화면입니다. 로봇이 멈춰 있는 구간은 잘라냈고, 재생 속도는 실제 실행 속도와 다릅니다.</sub>

## 소개

손목의 RGB-D 카메라로 정육면체를 찾고, 그 면에 그려진 한 붓 그림을 읽어 종이에 따라 그리는 5관절 로봇 시뮬레이션입니다.

- 작성자: 김재유 (Jaeyu Kim)
- 2026년 2학기 "로봇프로그래밍" 과목의 기말 프로젝트이며, 혼자 수행했습니다.
- 센서 노이즈와 충돌이 없는 이상적인 조건의 시뮬레이션입니다. 실제 로봇에서는 검증하지 않았습니다.

## 전체 처리 흐름

```mermaid
flowchart LR
    A[위에서 촬영<br>정육면체 찾기] --> B[그림 면을<br>수직으로 촬영]
    B --> C[Canny edge 검출<br>한쪽 edge만 선택]
    C --> D[점 정렬<br>Catmull-Rom 궤적]
    D --> E[IK로<br>종이에 그리기]
```

| 단계 | 입력 | 출력 |
|---|---|---|
| 1. 정육면체 찾기 | 위에서 찍은 depth | 정육면체 중심, 회전각, 그림 면의 위치와 법선 |
| 2. 수직 정렬 | 그림 면의 위치와 법선 | 면에서 10 cm 떨어진 정면 RGB-D 영상 |
| 3. 선 추출 | 정면 영상 | 그림 선의 한쪽 edge 픽셀 |
| 4. 궤적 생성 | edge 픽셀 | 종이 좌표의 Catmull-Rom 곡선 |
| 5. 그리기 | 곡선 위의 점 | 관절 각도, 펜 자국 |

| 위에서 본 영상 | 정면 영상 | Canny edge | 선택한 한쪽 edge |
|---|---|---|---|
| ![](media/results/S/p1_overview.png) | ![](media/results/S/p2_face.png) | ![](media/results/S/p3_canny.png) | ![](media/results/S/p3_kept.png) |

## 핵심 구현

모든 코드는 [`project.m`](project.m) 한 파일에 있습니다. 로봇과 작업 환경도 이 코드가 CoppeliaSim의 빈 씬에 직접 만듭니다.

- **정육면체 검출** (`backproject`, `squareFit`): depth를 base 좌표의 점으로 바꾸고 윗면 픽셀만 고릅니다. 여기에 넓이가 가장 작은 사각형을 0.25° 간격으로 맞춰 중심과 회전각을 구합니다. 네 옆면 중 base를 가장 많이 향한 면을 그림 면으로 봅니다.
- **툴 기울기를 포함한 FK/IK** (`fk`, `ikq`): 카메라가 아래를 보는 자세와 앞을 보는 자세를 같은 식으로 다룹니다. 실행할 때마다 세 자세에서 FK 결과를 시뮬레이터의 값과 비교하고, 위치 차이가 1 mm 이상이면 멈춥니다.
- **한쪽 edge 선택**: Canny는 선 하나에서 edge를 두 줄 만듭니다. 같은 선을 두 번 그리지 않도록 Sobel 기울기의 부호로 한 줄만 남깁니다.
- **획 순서 정렬** (`orderPoints`): 이웃 픽셀을 따라가며 획 조각을 만들고, 가까운 끝점끼리 이어 하나의 경로로 만듭니다.
- **궤적 생성** (`resampleArc`, `catmullRom`): 면 위에서 2 mm 간격으로 점을 뽑고, 모든 점을 지나는 Catmull-Rom 곡선으로 잇습니다.

## 결과

프로젝트 보고서에 정리한 실험 결과입니다. 모두 아래의 정육면체 배치에서 얻었습니다.

### 실험 조건

| 항목 | 값 |
|---|---|
| 카메라 해상도 / 가로 FOV | 640 × 480 px / 90° |
| 종이 중심 / 크기 | (0.26, 0) m / 150 × 210 mm |
| 정육면체 중심 / 한 변 | (0.14, 0.30, 0.09) m / 60 mm |
| 정육면체 회전 | base를 향하는 방향에서 수직축 기준 25° |
| 그림 선 굵기 | 1.5 mm |

### 정육면체 찾기와 수직 정렬

| 항목 | 결과 |
|---|---:|
| 정육면체 중심 오차 | 0.08 mm |
| 회전각 오차 | 0.02° |
| 그림 면 중심 오차 | 0.07 mm |
| 면 법선과 카메라 광축 사이 기울기 | S 0.011°, Z 0.035° |

시뮬레이션 depth에 노이즈가 없어서 나온 값이며, 실제 카메라에서는 오차가 커질 것으로 예상합니다.

### 그리기 오차

오차는 종이 위(2배 확대된 크기)에서 쟀습니다.

| 항목 | S | Z |
|---|---:|---:|
| RMS 오차 (mm) | 1.68 | 1.75 |
| 최대 오차 (mm) | 2.28 | 2.28 |
| 빠진 부분 거리 (mm) | 2.07 | 2.24 |

- **RMS / 최대 오차**: 펜이 지나간 점에서 원래 그림까지의 거리입니다.
- **빠진 부분 거리**: 원래 그림의 점에서 펜 자국까지의 거리 중 최댓값입니다. 크면 그리지 않은 부분이 있다는 뜻입니다.

RMS 오차 중 약 1.5 mm는 선의 중심이 아닌 가장자리를 따라가면서 생긴 것으로 판단했습니다. 선 굵기의 절반인 0.75 mm가 2배로 확대된 값입니다.

### 모양별 그림

| S | Z | W | 하트 | 나선 |
|---|---|---|---|---|
| ![](media/results/S/p5_drawing.png) | ![](media/results/Z/p5_drawing.png) | ![](media/results/W/p5_drawing.png) | ![](media/results/heart/p5_drawing.png) | ![](media/results/spiral/p5_drawing.png) |

회색은 원래 그림, 파란색은 펜 자국입니다.

### 개발 중 해결한 문제

- **Z의 가로획 누락**: 처음에는 가로 방향 기울기(Gx)만 써서 Z의 첫 가로획을 그리지 못했습니다. Gx와 Gy 중 큰 쪽으로 판정하도록 바꿔 해결했습니다.
- **하트의 획 누락**: 짧은 획 조각을 버려 왼쪽 아래 획이 빠졌습니다. 조각을 모두 남기도록 고친 뒤 빠진 부분 거리가 29.13 mm에서 3.23 mm로 줄었습니다. 수정 전에도 RMS는 1.77 mm로 작았기 때문에, RMS만으로는 획 누락을 찾을 수 없었습니다.

## 실행 방법

### 환경

| 항목 | 확인한 버전 |
|---|---|
| 운영체제 | Windows 11 |
| MATLAB | R2025a |
| CoppeliaSim | Edu 4.10 |

추가 Toolbox는 필요하지 않습니다. Image Processing Toolbox가 있으면 `edge` 함수를 쓰고, 없으면 코드에 직접 구현한 Canny를 씁니다.

### 순서

1. CoppeliaSim을 켜고 빈 씬(File > New scene)을 엽니다. 시뮬레이션은 정지 상태로 둡니다.
2. MATLAB에서 현재 폴더를 이 저장소로 바꾸고 실행합니다.

   ```matlab
   project
   ```

3. 그리기가 끝나면 명령창에 오차가 나옵니다. Enter를 누르면 시뮬레이션이 끝납니다.

처음 실행할 때 CoppeliaSim의 MATLAB 클라이언트가 JeroMQ 라이브러리를 자동으로 내려받으므로 인터넷 연결이 필요합니다. 중간 영상과 그래프는 `results/run_날짜_시간/`에 저장됩니다.

그림은 `project.m`의 `cfg` 함수에서 바꿉니다.

```matlab
c.shape = 'S';   % 'S', 'Z', 'W', 'heart', 'spiral'
```

## 폴더 구조

```
vision-guided-drawing-robot/
├── README.md
├── .gitignore
├── project.m              # 전체 코드
└── media/
    ├── demo.gif           # 하트 실행 화면
    └── results/
        └── S/  Z/  W/  heart/  spiral/      # 모양별 결과
```

## 한계와 개선 방향

### 한계

- **정육면체는 수직축으로만 회전합니다.** 앞뒤나 옆으로 기울어진 경우는 다루지 않습니다.
- **종이 위치는 검출하지 않습니다.** 미리 아는 값을 씁니다.
- **선의 중심이 아니라 한쪽 가장자리를 따라 그립니다.** 그래서 종이 위에서 약 1.5 mm의 치우침이 생깁니다.
- **관절 각도를 직접 설정합니다.** 동역학, 힘 제어, 충돌 검사는 없습니다. 펜 접촉도 종이와의 거리로만 판정합니다.
- **펜을 떼지 않는 그림만 그립니다.** 떨어진 획이 있으면 그 사이에도 선이 그어집니다.
- **높이만으로 정육면체를 찾습니다.** 비슷한 높이의 다른 물체가 있으면 구분하지 못합니다.

### 개선 방향

- 센서 노이즈와 충돌 등 실제 작업 조건을 반영하기
- 용접선 추적, 실링, 도포, 표면 마킹처럼 대상의 형상을 따라가는 작업으로 확장하기
