# 통계학과 학생을 위한 Single-Cell RNA-seq 분석 튜토리얼

생명과학 배경이 없는 통계학과 학생을 대상으로 한 single-cell RNA sequencing (scRNA-seq) 데이터 분석 튜토리얼입니다.

> **핵심 아이디어**: scRNA-seq 분석에서 쓰이는 거의 모든 방법(log-normalization, PCA, graph clustering, differential expression, batch correction, trajectory inference)은 통계학과·머신러닝 수업에서 이미 배운 도구들의 응용입니다. 이 자료는 매 단계에서 *"이건 사실 너가 아는 그거"*를 짚어가며 통계적 직관을 생물학 데이터에 연결합니다.

---

## 0. 누구를 위한 자료인가

- **대상**: 통계학과 학부 3학년 이상 또는 대학원생, scikit-learn·pandas는 친숙하나 세포·유전자·sequencing은 처음
- **선수 지식**: PCA, 선형회귀, 로그변환, k-means/계층 클러스터링, 가설검정(t-test/Wilcoxon)
- **선수 지식 아님**: 분자생물학, 유전학, NGS, anndata
- **목표**: 다 듣고 나면 본인이 받은 multi-donor scRNA-seq 데이터셋을 QC → 정규화 → 차원축소 → batch correction → 클러스터링 → 세포타입 annotation → trajectory 까지 혼자 돌릴 수 있다

---

## 1. 자료 구성

| 노트북 | 주제 | 소요 시간 | 핵심 통계 개념 |
|---|---|---|---|
| `00_intro.ipynb` | 세포·유전자·scRNA-seq 30분 brief, 자료 사용법 | 30분 | — |
| `01_qc.ipynb` | raw `.h5` 로드, anndata, QC 메트릭, 필터링 | 60분 | 분포 시각화, 임계값 선택 |
| `02_norm_hvg.ipynb` | size factor, log-normalization, HVG 선택 | 60분 | 분산 안정화 변환, 평균-분산 관계 |
| `03_pca_neighbors.ipynb` | PCA, neighbor graph, UMAP | 60분 | PCA, k-NN graph, manifold learning |
| `04_batch.ipynb` | Harmony + scVI 두 방법 비교 | 90분 | iterative clustering+ridge (EM 풍), VAE+ELBO |
| `05_clustering_markers.ipynb` | Leiden, marker gene DE | 60분 | graph modularity, Wilcoxon rank-sum |
| `06_annotation.ipynb` | 수동 marker 기반 + CellTypist 비교 | 60분 | 다항 로지스틱 회귀, 사전 학습 모델 전이 |
| `07_trajectory.ipynb` | PAGA + Diffusion Pseudotime | 60분 | 그래프 라플라시안 고유분해, 확산 거리 |
| `08_capstone.ipynb` | 새 데이터셋 end-to-end (자기검증) | 120분 | 종합 |

총 약 11시간 분량. 1주에 2~3장씩 진행하면 한 학기 강의 한 모듈에 부합합니다.

---

## 2. 설치

### 로컬 conda (권장 기본)
```bash
conda env create -f env/environment.yml
conda activate sc-tutorial
python -m ipykernel install --user --name sc-tutorial --display-name "Python (sc-tutorial)"
jupyter lab
```

요구 사양:
- RAM 16GB 이상 권장 (Harmony, PAGA, Leiden은 8GB로도 가능, scVI는 별도)
- 디스크 약 3GB (raw 데이터 + 각 장 체크포인트)

### 04장(scVI)만 GPU 필요
04장의 scVI 섹션은 CPU에서 30분~수 시간이 걸릴 수 있습니다. 권장 경로:
- **Colab GPU**: 04장 상단의 `[Colab에서 열기]` 배지를 누르고 런타임 → GPU로 변경
- **로컬 GPU**: `pip install torch --index-url https://download.pytorch.org/whl/cu121` 로 CUDA용 PyTorch 추가 설치
- **GPU 없으면**: 04장의 scVI 셀은 건너뛰고 첨부된 사전 실행 결과(`data/processed/04_batch_scvi.h5ad`)를 로드해도 학습 가치는 유지됩니다

---

## 3. 데이터셋

### 1–6장: Multi-donor PBMC (사람 말초혈액 단핵세포)
10x Genomics 공식 데이터셋에서 건강한 도너 3명의 PBMC `.h5` 파일을 직접 다운로드합니다. 다운로드 URL과 wget 셀은 `01_qc.ipynb` 상단에 있습니다. 총 ~30,000 세포, ~300MB.

### 7장: Paul15 (생쥐 골수 조혈)
`sc.datasets.paul15()` 한 줄로 가져옵니다. ~2,700 세포, scanpy에 내장.

### 8장 capstone: CellxGene의 다른 조직
다른 조직(예: 폐, 췌장)의 PBMC가 아닌 scRNA-seq 데이터로 1~7장 파이프라인을 학생이 혼자 적용합니다. 정답 노트북은 별도 제공.

---

## 4. 학습 도구

### 자가검증 패턴
각 장 끝에는 **"소수점 세 자리까지 일치해야 하는 수치 포인트 3–5개"**가 명시되어 있습니다:
```python
assert adata.n_obs == 12_834, f"세포 수가 다릅니다: {adata.n_obs}"
assert round(adata.X.mean(), 3) == 0.234
```
모든 stochastic 함수에 `random_state=0`이 고정되어 있어 정확히 같은 값이 나와야 합니다. 안 나오면 즉시 멈추고 위로 거슬러 올라가세요.

### 연습문제
- 본문 중간 **💡 해보기** 박스: 한두 줄 코드 변형 (예: "filter 임계값을 200 → 500으로 바꾸면 세포 수가 어떻게 변하나?")
- 장 끝 **연습문제 3–5개**: 개념·계산·해석 혼합. 해답은 펴침셀(`<details>` 또는 `# %% [markdown] tags=["solution"]`)로 같은 노트북 안에 제공

### 용어 박스
각 장에서 새 생물학 용어가 처음 등장할 때 회색 박스로 정의 + glossary 페이지 링크. 모든 용어는 `glossary.md` 하나에 알파벳 순으로 모여 있습니다.

### 재현성
- 모든 함수 호출에 `random_state=0` 명시
- `env/environment.yml` 버전 pin
- 각 장 끝 "왜 좌표(좌광·label·cluster ID)가 매번 바뀌는가" 박스: random initialization과 그래프 라플라시안의 고유값 부호 자유도가 결과에 미치는 영향 설명

---

## 5. 디렉터리 구조

```
sc-tutorial-for-stats/
├── README.md                  ← 지금 이 문서
├── glossary.md                ← 생물학·기술 용어 정리
├── env/
│   └── environment.yml        ← conda 환경 정의
├── notebooks/
│   ├── 00_intro.ipynb
│   ├── 01_qc.ipynb
│   ├── 02_norm_hvg.ipynb
│   ├── 03_pca_neighbors.ipynb
│   ├── 04_batch.ipynb
│   ├── 05_clustering_markers.ipynb
│   ├── 06_annotation.ipynb
│   ├── 07_trajectory.ipynb
│   └── 08_capstone.ipynb
└── data/
    ├── raw/                   ← 다운로드한 10x .h5 원본
    └── processed/             ← 각 장 끝 anndata 체크포인트 (.h5ad)
```

---

## 6. 진행 상태 (Phase)

이 자료는 단계적으로 작성되고 있습니다.

- **Phase 1 ✅ (현재)**: README, environment, 00장(intro), 01장(QC), glossary 시드
- **Phase 2**: 02 ~ 07장 (정규화, PCA, batch, clustering, annotation, trajectory)
- **Phase 3**: 08 capstone + glossary 최종화 + 정답 노트북

---

## 7. 라이선스 및 인용

- 코드: MIT
- 본문 텍스트: CC BY 4.0
- 인용 시: "통계학과 학생을 위한 scRNA-seq 분석 튜토리얼" + 본 레포 URL

생물학 다이어그램은 출처 표기 후 Wikimedia Commons 및 CC-BY 논문에서 가져왔습니다. 각 그림 아래에 원 출처를 명시합니다.
