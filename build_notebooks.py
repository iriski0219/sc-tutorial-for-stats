"""Helper script that builds Phase 1 notebooks (00_intro, 01_qc) into proper .ipynb files.

This script is part of the source code — it is the readable origin of the notebooks.
Run with: python build_notebooks.py
Requires: nbformat (pip install nbformat).
"""

from __future__ import annotations

import json
from pathlib import Path

NB_DIR = Path(__file__).parent / "notebooks"
NB_DIR.mkdir(exist_ok=True)


def md(text: str) -> dict:
    return {
        "cell_type": "markdown",
        "metadata": {},
        "source": text.splitlines(keepends=True),
    }


def code(text: str) -> dict:
    return {
        "cell_type": "code",
        "metadata": {},
        "execution_count": None,
        "outputs": [],
        "source": text.splitlines(keepends=True),
    }


def write_notebook(name: str, cells: list[dict]) -> None:
    nb = {
        "cells": cells,
        "metadata": {
            "kernelspec": {
                "display_name": "Python (sc-tutorial)",
                "language": "python",
                "name": "sc-tutorial",
            },
            "language_info": {
                "name": "python",
                "version": "3.11",
            },
        },
        "nbformat": 4,
        "nbformat_minor": 5,
    }
    path = NB_DIR / name
    with open(path, "w", encoding="utf-8") as f:
        json.dump(nb, f, ensure_ascii=False, indent=1)
    print(f"wrote {path}")


# ---------------------------------------------------------------------------
# 00_intro.ipynb
# ---------------------------------------------------------------------------

intro_cells = [
    md(
        """# 00. 시작하기 — 통계학과 학생을 위한 scRNA-seq 30분 안내

**이 노트북에서 다루는 것**
- 세포(cell)·유전자(gene)·RNA가 무엇인지
- single-cell RNA sequencing(scRNA-seq)이 어떤 데이터를 만드는지
- 우리가 앞으로 다룰 데이터의 모양 — `AnnData` 객체
- 통계학과 학생인 당신이 익숙한 개념들이 이 분석의 어디에 등장하는지 미리보기
- 이 자료를 어떻게 따라가야 효율적인지

**걸리는 시간**: 읽기 30분, 실습 셀 5분.
"""
    ),
    md(
        """## 1. 한 문장 요약

> scRNA-seq은 한 세포씩 따로따로 "이 세포 안에 어떤 유전자가 얼마나 켜져 있나"를 카운트한 결과이고, 그 결과는 결국 **(세포 × 유전자) 정수 행렬**이다.

이 한 문장만 기억해도 됩니다. 나머지는 이 행렬을 깨끗하게 만들고(QC), 정규화하고(normalization), 압축하고(PCA), 묶고(clustering), 라벨링하는(annotation) 과정입니다.
"""
    ),
    md(
        """## 2. 30분 만에 배우는 생물학

### 2.1 세포(cell)

모든 생명체는 **세포**라는 작은 주머니로 이루어져 있습니다. 사람 몸에는 약 30조 개의 세포가 있고, 종류는 수백 가지 — 면역세포, 신경세포, 근육세포 등 — 입니다. 같은 종류 세포끼리는 비슷한 일을 합니다.

> **🧬 용어: cell type (세포 유형)** — 형태·기능·발현 패턴이 비슷한 세포들의 묶음. 예: T cell, B cell, monocyte. 이 튜토리얼의 6장에서 이걸 데이터로부터 라벨링합니다.

### 2.2 DNA → RNA → 단백질 (Central Dogma)

세포 안에는 **DNA**가 있고, 거기에 약 20,000개의 **유전자(gene)** 가 적혀 있습니다. 유전자는 "무엇을 만들어라"는 설계도이고, 만들어지는 결과물은 보통 **단백질(protein)** 입니다.

DNA → 단백질 사이에는 중간 매개체인 **RNA**(정확히는 mRNA, messenger RNA)가 있습니다. 흐름은 다음과 같습니다:

```
DNA  ──(transcription)──>  mRNA  ──(translation)──>  protein
설계도                       복사본                       실물
```

> **🧬 용어: gene expression (유전자 발현)** — 어떤 유전자가 켜져서 mRNA를 만들고 있는 정도. 같은 DNA를 가진 두 세포라도 어떤 유전자가 켜져 있느냐가 다르면 다른 일을 합니다 — 이게 세포 다양성의 본질입니다.

### 2.3 scRNA-seq이 측정하는 것

scRNA-seq은 한 세포 안에 떠다니는 **mRNA의 양**을 유전자별로 카운트합니다.
- mRNA 양이 많다 → 그 유전자가 "켜져 있다"(highly expressed)
- 0에 가깝다 → 그 유전자가 "꺼져 있다"

세포 종류마다 켜져 있는 유전자가 다르므로, 발현 패턴만 보고 "이건 T cell, 저건 B cell"을 구분할 수 있습니다. 이게 분석 전체의 출발점입니다.

### 2.4 왜 single-cell인가 (bulk와의 차이)

기존 RNA-seq(bulk RNA-seq)은 조직 한 덩어리를 갈아서 거기 들어있는 모든 mRNA를 한꺼번에 카운트했습니다. 통계학 비유: 모집단의 평균만 측정.

single-cell은 한 세포씩 따로 측정 → **개별 데이터 포인트**를 얻음. 평균이 아니라 분포 전체를 봅니다. 이 차이가 결정적인 이유:
- 조직 안의 세포 비율이 달라져도 평균은 안 바뀔 수 있음 (bulk가 놓치는 신호)
- 희귀한 세포 집단을 발견할 수 있음
- 분화 과정 같은 연속적 변화를 추적할 수 있음 (7장 trajectory)
"""
    ),
    md(
        """## 3. 10x Chromium — 데이터가 만들어지는 과정 (1분 요약)

이 튜토리얼이 쓰는 데이터는 10x Genomics의 **Chromium** 장비에서 나왔습니다. 작동 원리:

1. 세포 현탁액을 미세유체 칩에 흘려보냄
2. 기름 방울 안에 **세포 1개 + 바코드가 붙은 비드 1개**가 함께 갇힘
3. 세포가 터지면서 mRNA가 비드에 붙음. 비드의 바코드가 mRNA에 부착됨
4. 모든 mRNA를 한꺼번에 sequencing
5. 읽힌 서열의 **세포 바코드**로 "이 mRNA가 어느 세포에서 왔는지" 복원

```
세포 + 비드(바코드) ──> 방울 ──> 시퀀싱 ──> reads ──> 카운트 행렬
   ↑ 이 단계에서 세포-바코드 매칭이 결정됨
```

> **🧬 용어: UMI (Unique Molecular Identifier)** — 비드에 mRNA를 잡을 때 분자마다 붙는 짧은 무작위 바코드. PCR 증폭으로 같은 분자가 여러 번 읽혀도 UMI가 같으면 1번으로 셈. **즉 이 데이터의 정수 카운트는 "mRNA 분자 수"이지 "read 수"가 아닙니다.** 이게 분포 모델(Poisson, NB)을 적용할 수 있는 근거입니다.

> **🧬 용어: cell barcode** — 비드에 처음부터 붙어 있는 짧은 무작위 서열. 같은 cell barcode를 가진 read는 같은 세포에서 온 것으로 간주.

10x 출력은 보통 **세포 약 1,000 ~ 20,000개**, **유전자 약 20,000개**의 카운트 행렬입니다. 대부분의 entry가 0이라 sparse matrix로 저장됩니다.
"""
    ),
    md(
        """## 4. 우리가 다룰 데이터 — AnnData

scanpy 생태계는 모든 정보를 **AnnData** 라는 객체 하나에 담습니다. pandas DataFrame을 알고 있다면 그 확장판이라 생각하면 됩니다.

```
AnnData
├── X         : (n_cells × n_genes) 카운트 행렬 — sparse
├── obs       : (n_cells × ?)  세포별 메타데이터 DataFrame (예: donor, n_counts)
├── var       : (n_genes × ?)  유전자별 메타데이터 DataFrame (예: gene_symbol, n_cells)
├── layers    : 같은 (n_cells × n_genes) 모양의 추가 행렬 (정규화 전/후 등)
├── obsm      : 세포에 대한 추가 행렬 (예: PCA, UMAP 좌표)
├── varm      : 유전자에 대한 추가 행렬 (예: PCA loadings)
└── uns       : 그 외 분석 결과 dict
```

판다스로 치면:
- `X` = 메인 데이터프레임 본체 (행=세포, 열=유전자)
- `obs` = 인덱스에 붙은 행 메타데이터
- `var` = 열에 붙은 메타데이터
- `obsm`, `varm`, `uns` = 분석 과정에서 추가로 계산된 결과 보관함

분석 단계마다 새 슬롯이 채워집니다:
- 1장 QC → `obs['n_genes_by_counts']`, `obs['pct_counts_mt']`
- 2장 정규화 → `layers['log1p']`, `var['highly_variable']`
- 3장 PCA → `obsm['X_pca']`, `varm['PCs']`
- 3장 UMAP → `obsm['X_umap']`
- 4장 batch → `obsm['X_pca_harmony']`, `obsm['X_scVI']`
- 5장 clustering → `obs['leiden']`
- 6장 annotation → `obs['cell_type']`
- 7장 trajectory → `obs['dpt_pseudotime']`, `uns['paga']`

이 슬롯 구조를 머릿속에 한 번 깔아두면 이후 모든 코드가 "이걸 채워넣고 있구나"로 해석됩니다.
"""
    ),
    md(
        """## 5. 통계학과 학생을 위한 미리보기 — "이건 너가 아는 그거"

| 단계 | 표면적으로 보이는 것 | 사실은 |
|---|---|---|
| log-normalization | `sc.pp.log1p(adata)` | $\\tilde{x}=\\log(1+x)$ — 카운트의 분산 안정화 변환 |
| HVG 선택 | `sc.pp.highly_variable_genes` | 평균-분산 관계 회귀 후 residual 큰 유전자 |
| PCA | `sc.tl.pca` | 그냥 PCA. SVD on centered (cells × genes). |
| neighbor graph | `sc.pp.neighbors` | k-NN graph on PCA 공간 |
| UMAP | `sc.tl.umap` | manifold learning — cross-entropy 손실로 저차원 임베딩 학습 |
| Harmony | `sc.external.pp.harmony_integrate` | 반복: 소프트 클러스터링 → 클러스터 내 ridge 회귀로 batch 효과 제거 (EM 풍) |
| scVI | `scvi.model.SCVI` | NB 우도 + batch 공변량의 VAE — ELBO 최대화 |
| Leiden | `sc.tl.leiden` | 그래프 modularity 최적화 (Louvain의 후속) |
| marker DE | `sc.tl.rank_genes_groups` | 클러스터 vs 나머지 Wilcoxon rank-sum test (기본값) |
| CellTypist | `celltypist.annotate` | 사전학습 다항 로지스틱 회귀로 셀별 라벨 예측 |
| PAGA | `sc.tl.paga` | 클러스터를 노드로, 클러스터간 연결 강도를 edge로 한 그래프 추상화 |
| DPT | `sc.tl.dpt` | 확산 거리(diffusion distance)의 1차 비등방 고유벡터 |

이 표를 6장쯤 가서 다시 보면 "아, 이게 그거였구나" 싶을 겁니다. 지금은 그냥 "익숙한 도구가 많네" 정도면 충분합니다.
"""
    ),
    md(
        """## 6. 이 자료를 따라가는 방법

### 순서대로 진행
이전 장 끝에서 저장한 `data/processed/0N_*.h5ad`를 다음 장 처음에서 로드합니다. 중간 장만 따로 돌려도 됩니다.

### 자가검증 셀
각 장 끝에 다음과 같은 `assert`가 있습니다:
```python
assert adata.n_obs == 12_834
assert round(float(adata.obs['pct_counts_mt'].mean()), 3) == 4.231
```
**이게 안 맞으면 즉시 멈추고 위로 올라가세요.** random_state가 모두 고정되어 있으니 환경만 같으면 소수점 세 자리까지 일치해야 합니다.

### 💡 해보기 박스
본문 중간중간 등장하는 짧은 변형 과제입니다. 두 줄 이내로 답할 수 있게 설계되어 있습니다. 정답은 박스 바로 아래 펴침셀.

### 장말 연습문제
각 장 끝 3–5개. 개념·계산·해석이 섞여 있습니다. 해답은 같은 노트북 끝의 "<details>" 안에 있습니다 — 먼저 풀고 펴세요.

### 용어 박스 🧬
새로운 생물학 용어가 처음 등장할 때 회색 박스로 정의합니다. 전체 용어집은 `glossary.md`.
"""
    ),
    md(
        """## 7. 환경 점검

다음 셀이 에러 없이 돌아야 이 자료를 진행할 수 있습니다.
"""
    ),
    code(
        """import sys
import numpy as np
import pandas as pd
import scipy
import matplotlib
import scanpy as sc
import anndata as ad

print(f"Python      : {sys.version.split()[0]}")
print(f"numpy       : {np.__version__}")
print(f"pandas      : {pd.__version__}")
print(f"scipy       : {scipy.__version__}")
print(f"matplotlib  : {matplotlib.__version__}")
print(f"scanpy      : {sc.__version__}")
print(f"anndata     : {ad.__version__}")

sc.settings.set_figure_params(dpi=80, frameon=False, figsize=(4, 4), facecolor="white")
sc.settings.verbosity = 1
"""
    ),
    md(
        """기대 출력 (대략):

```
Python      : 3.11.x
numpy       : 1.26.x
pandas      : 2.2.x
scipy       : 1.13.x
matplotlib  : 3.8.x
scanpy      : 1.10.2
anndata     : 0.10.8
```

버전이 다르면 결과가 소수점 자리에서 어긋날 수 있습니다. `conda env create -f env/environment.yml`로 환경을 재구성하세요.
"""
    ),
    md(
        """## 8. 다음 장 예고 — `01_qc.ipynb`

1장에서는 다음 일을 합니다.

1. 10x Genomics 사이트에서 건강한 도너 3명의 PBMC `.h5` 파일을 다운로드
2. `sc.read_10x_h5`로 읽어서 도너별 AnnData를 만든 뒤 하나로 합치기
3. QC 메트릭 계산 — `n_genes_by_counts`, `total_counts`, `pct_counts_mt` (미토콘드리아 유전자 비율)
4. 분포를 히스토그램·바이올린으로 보고 임계값 정하기
5. doublet 탐지 (Scrublet)
6. 필터링 결과를 `data/processed/01_qc.h5ad`로 저장

통계학적으로는 **다변량 분포의 꼬리 자르기** 문제입니다. 미토콘드리아 비율 0.05를 자를 것인가 0.10을 자를 것인가가 가장 큰 결정.
"""
    ),
    md(
        """## 💡 해보기 (00장 자가체크)

다음 질문에 머릿속으로 답해보세요. 정답은 아래 펴짐.

1. AnnData의 `obs`, `var`, `obsm` 중 PCA 좌표가 들어가는 곳은?
2. UMI는 read와 무엇이 다른가?
3. bulk RNA-seq과 비교해 single-cell이 측정하는 추가 정보는 무엇인가?

<details>
<summary>정답 보기</summary>

1. `obsm` — 세포별 다차원 표현(좌표 등)은 `obsm`에 저장. `obs`는 세포별 스칼라/카테고리 메타데이터.
2. UMI는 PCR 증폭 전 원본 분자에 붙는 무작위 바코드라, 같은 분자가 여러 번 시퀀싱되어도 1로 카운트. read 수는 증폭 편향을 그대로 가짐.
3. 세포 간 이질성 — 분포 전체. bulk는 평균만 측정하므로 세포 비율 변화·희귀 집단·연속 변화를 놓침.

</details>
"""
    ),
    md(
        """---

다음 노트북: **[01_qc.ipynb](01_qc.ipynb)**
"""
    ),
]

write_notebook("00_intro.ipynb", intro_cells)


# ---------------------------------------------------------------------------
# 01_qc.ipynb
# ---------------------------------------------------------------------------

# Sentinel donor URLs — 10x Genomics public PBMC datasets.
# These are stable links to 10x Genomics official datasets used in many tutorials.
qc_cells = [
    md(
        """# 01. Quality Control — raw `.h5`에서 깨끗한 AnnData까지

**이 노트북에서 하는 일**
1. 10x Genomics에서 건강한 도너 3명의 PBMC `.h5` 파일을 다운로드
2. `sc.read_10x_h5`로 읽고 donor 라벨 부여, 셋을 하나로 concat
3. QC 메트릭 계산 (`n_genes_by_counts`, `total_counts`, `pct_counts_mt`)
4. 분포를 시각화하고 임계값 결정
5. doublet (한 방울에 두 세포가 들어간 경우) 제거
6. `data/processed/01_qc.h5ad` 저장 + assert 자가검증

**예상 시간**: 60분 (다운로드 ~5분 포함, scrublet ~3분)

**선행**: 00장의 환경 점검 셀이 통과해야 합니다.

**통계 키워드**: 다변량 분포 꼬리 자르기, MAD 기반 outlier, 이항/Poisson 가정 하 doublet score
"""
    ),
    md(
        """## 1. 준비 — 라이브러리, 시각화 설정, 경로
"""
    ),
    code(
        """from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import scanpy as sc
import anndata as ad

# 재현성
np.random.seed(0)
sc.settings.verbosity = 1
sc.settings.set_figure_params(dpi=80, frameon=False, figsize=(4, 4), facecolor="white")

# 경로
ROOT = Path("..")           # notebook이 notebooks/ 안에서 실행된다는 가정
RAW = ROOT / "data" / "raw"
PROCESSED = ROOT / "data" / "processed"
RAW.mkdir(parents=True, exist_ok=True)
PROCESSED.mkdir(parents=True, exist_ok=True)

print("RAW       :", RAW.resolve())
print("PROCESSED :", PROCESSED.resolve())
"""
    ),
    md(
        """## 2. 데이터 다운로드 — Multi-donor PBMC 3명

10x Genomics 공식 사이트에서 건강한 도너 PBMC 3건을 받습니다. 각 파일은 `filtered_feature_bc_matrix.h5` 형식 — 이미 cellranger가 "빈 방울이 아닐 가능성이 높은" 바코드만 골라낸 상태입니다.

> **🧬 용어: filtered_feature_bc_matrix.h5** — cellranger(10x의 정렬 파이프라인)가 만든 `.h5` 파일. `filtered`는 EmptyDrops/cellranger 자체 알고리즘으로 "이건 실제 세포일 것"으로 판단된 바코드만 포함. `raw_feature_bc_matrix.h5`는 모든 바코드를 포함하지만 우리는 시작점에서 filtered를 씁니다.

> **🧬 용어: donor** — 검체를 제공한 사람. 같은 도너의 세포끼리는 유전체가 같고, 도너 간에는 유전적 차이 + 채취·처리 시점 차이가 있어 **batch effect**의 원천이 됩니다(→ 4장).
"""
    ),
    code(
        """# 10x Genomics public PBMC datasets — 건강한 도너 3명 (1k cells each, v3 chemistry).
# 가벼운 학습용으로 1k 셋을 골랐습니다. 실제 분석에서는 보통 10k 이상 사용.
DONOR_URLS = {
    # 10x Genomics public PBMC datasets. donor_A/B는 1k 규모로 비슷하지만 chemistry가 달라
    # 강한 technical batch effect를 만들어주고, donor_C는 5k 규모로 다른 sample prep에서 옴.
    "donor_A": "https://cf.10xgenomics.com/samples/cell-exp/3.0.0/pbmc_1k_v3/pbmc_1k_v3_filtered_feature_bc_matrix.h5",
    "donor_B": "https://cf.10xgenomics.com/samples/cell-exp/3.0.0/pbmc_1k_v2/pbmc_1k_v2_filtered_feature_bc_matrix.h5",
    "donor_C": "https://cf.10xgenomics.com/samples/cell-exp/3.0.2/5k_pbmc_v3/5k_pbmc_v3_filtered_feature_bc_matrix.h5",
}

import urllib.request

# 10x Genomics 서버는 Python의 기본 User-Agent를 차단하므로 브라우저 흉내를 냅니다.
opener = urllib.request.build_opener()
opener.addheaders = [("User-Agent", "Mozilla/5.0")]
urllib.request.install_opener(opener)

for name, url in DONOR_URLS.items():
    dest = RAW / f"{name}.h5"
    if dest.exists():
        print(f"{name}: 이미 존재 ({dest.stat().st_size / 1e6:.1f} MB)")
        continue
    print(f"{name}: 다운로드 중 ...")
    urllib.request.urlretrieve(url, dest)
    print(f"{name}: 완료 ({dest.stat().st_size / 1e6:.1f} MB)")
"""
    ),
    md(
        """> **💡 해보기**: 위 셀이 실패하면 어떤 가능성이 있을까요? 네트워크, 10x 사이트 구조 변경, 디스크 용량 등. 각자 해결 후 진행하세요.
"""
    ),
    md(
        """## 3. 읽어서 합치기

`sc.read_10x_h5`는 `.h5` 파일을 AnnData로 읽어줍니다. 결과는 (n_cells × n_genes) 정수 카운트.
"""
    ),
    code(
        """adatas = {}
for name in DONOR_URLS:
    a = sc.read_10x_h5(RAW / f"{name}.h5")
    a.var_names_make_unique()    # 동일 gene symbol이 여러 ID에 매핑된 경우 처리
    a.obs["donor"] = name
    adatas[name] = a
    print(f"{name}: n_cells={a.n_obs}, n_genes={a.n_vars}")
"""
    ),
    code(
        """# 셋을 세포 축으로 이어붙임. 같은 유전자(var)만 공통으로 남도록 inner join.
# anndata 0.12+ 에서는 dict의 키가 자동으로 label 값이 됩니다 — 별도 keys= 인자 없음.
adata = ad.concat(
    adatas,
    axis=0,
    join="inner",          # 모든 도너에 공통인 유전자만 유지
    label="donor",
    index_unique="-",      # 바코드 충돌 방지: <barcode>-<donor>
)
adata.obs["donor"] = adata.obs["donor"].astype("category")
print(adata)
"""
    ),
    md(
        """### AnnData 구조 확인

위 출력에서 `n_obs × n_vars = ?? × ??` 와 `obs: 'donor'`가 보여야 합니다.

> **💡 해보기**: `adata.obs.head()`, `adata.var.head()`, `adata.X[:5, :5].toarray()` 를 각각 실행해 무엇이 어디 들어있는지 확인하세요.
"""
    ),
    code(
        """adata.obs.head()
"""
    ),
    code(
        """adata.var.head()
"""
    ),
    md(
        """## 4. QC 메트릭 계산

세 가지가 표준입니다.

| 메트릭 | 의미 | 비정상의 시그널 |
|---|---|---|
| `total_counts` | 한 세포의 총 UMI 수 | 너무 낮으면 빈 방울/죽은 세포, 너무 높으면 doublet |
| `n_genes_by_counts` | 한 세포에서 검출된 유전자 수 | 너무 낮으면 저품질, 너무 높으면 doublet |
| `pct_counts_mt` | 미토콘드리아 유전자 비율 (%) | 높으면 세포막이 깨진 죽어가는 세포 |

> **🧬 용어: mitochondrial gene** — 세포 안 발전소 격인 mitochondria에서 직접 발현되는 유전자. 사람은 13개. 유전자 심볼이 보통 `MT-`로 시작합니다 (생쥐는 `mt-`). 세포가 손상되면 세포질의 mRNA는 새어 나가고 mitochondria 내부의 mRNA만 남아, 미토 비율이 높아집니다.
"""
    ),
    code(
        """adata.var["mt"] = adata.var_names.str.startswith("MT-")
print(f"미토콘드리아 유전자 수: {int(adata.var['mt'].sum())}")

sc.pp.calculate_qc_metrics(
    adata,
    qc_vars=["mt"],
    percent_top=None,
    log1p=False,
    inplace=True,
)
adata.obs[["donor", "total_counts", "n_genes_by_counts", "pct_counts_mt"]].head()
"""
    ),
    md(
        """## 5. 분포 시각화 — 임계값을 정하기 전에 눈으로 보기

통계학 본능대로: 자르기 전에 먼저 본다.
"""
    ),
    code(
        """sc.pl.violin(
    adata,
    keys=["n_genes_by_counts", "total_counts", "pct_counts_mt"],
    groupby="donor",
    jitter=0.4,
    multi_panel=True,
    rotation=45,
)
"""
    ),
    code(
        """sc.pl.scatter(adata, x="total_counts", y="n_genes_by_counts", color="pct_counts_mt")
sc.pl.scatter(adata, x="total_counts", y="pct_counts_mt", color="donor")
"""
    ),
    md(
        """### 임계값을 어떻게 정할까

scRNA-seq QC 임계값은 **데이터에 따라 정한다**가 정답입니다. 자주 쓰는 두 전략:

1. **고정 임계값**: `n_genes_by_counts > 200`, `pct_counts_mt < 10` 등 — 단순, 재현 쉬움
2. **MAD 기반 outlier**: 중앙값에서 ±5 MAD 벗어나면 outlier — 데이터 의존, robust

이 튜토리얼에서는 통계학과 학생에게 익숙한 후자(MAD)를 메인으로 쓰되, 단순 임계값과 결과를 비교합니다.

> **🧬 통계학 메모**: MAD(Median Absolute Deviation)는 $\\mathrm{MAD}(x) = \\mathrm{median}(|x_i - \\mathrm{median}(x)|)$. Normal 가정 하 $\\sigma \\approx 1.4826 \\cdot \\mathrm{MAD}$. 분포 꼬리에 둔감해 outlier 자체로 임계값이 끌려가지 않습니다.
"""
    ),
    code(
        """from scipy.stats import median_abs_deviation

def is_outlier(values: np.ndarray, n_mads: float = 5.0) -> np.ndarray:
    \"\"\"중앙값 ±n_mads MAD 밖이면 True.\"\"\"
    med = np.median(values)
    mad = median_abs_deviation(values, scale="normal")  # ≈ MAD * 1.4826
    return (values < med - n_mads * mad) | (values > med + n_mads * mad)

# log 변환 후 outlier 판정 (분포가 한쪽으로 치우쳐 있어서)
log_counts = np.log1p(adata.obs["total_counts"].to_numpy())
log_genes = np.log1p(adata.obs["n_genes_by_counts"].to_numpy())
pct_mt = adata.obs["pct_counts_mt"].to_numpy()

adata.obs["outlier"] = (
    is_outlier(log_counts, 5)
    | is_outlier(log_genes, 5)
    | (pct_mt > 10)            # 미토 비율은 고정 임계값 (10%) 메인
)
print("outlier로 판정된 세포 수:", int(adata.obs["outlier"].sum()))
print("도너별:")
print(adata.obs.groupby("donor", observed=True)["outlier"].mean().round(3))
"""
    ),
    md(
        """## 6. Doublet 탐지 — Scrublet

> **🧬 용어: doublet** — 한 기름 방울 안에 세포가 2개 갇혀서 한 바코드에 두 세포의 mRNA가 섞인 경우. 평균 발현 패턴이 "두 세포 유형의 평균"이 되어 가짜 중간 세포로 클러스터링됩니다. 보통 입력 세포 수가 많을수록 비율 증가 (10x 권장 1k에서 ~1%, 10k에서 ~8%).

Scrublet의 통계학적 작동: 관측된 세포들에서 임의로 두 세포의 카운트를 합쳐 simulated doublet을 만들고, 각 관측 세포가 simulated doublet과 PCA 공간에서 얼마나 가까운지를 score로 사용합니다. 본질적으로 PCA + k-NN 기반 anomaly score.
"""
    ),
    code(
        """# Scrublet은 도너별로 따로 돌리는 것이 권장 (배치당 doublet rate가 다르므로)
sc.pp.scrublet(adata, batch_key="donor", random_state=0)
print(adata.obs[["doublet_score", "predicted_doublet"]].head())
print("doublet으로 판정:", int(adata.obs["predicted_doublet"].sum()))
"""
    ),
    code(
        """sc.pl.violin(adata, "doublet_score", groupby="donor", jitter=0.4)
"""
    ),
    md(
        """## 7. 필터링 적용
"""
    ),
    code(
        """n_before = adata.n_obs
adata = adata[~adata.obs["outlier"] & ~adata.obs["predicted_doublet"]].copy()
n_after = adata.n_obs
print(f"필터링 전: {n_before:,}  →  필터링 후: {n_after:,}  ({n_before - n_after:,}개 제거)")
"""
    ),
    md(
        """### 유전자 쪽 필터링

거의 모든 세포에서 0인 유전자는 노이즈만 더하므로 제거합니다.
"""
    ),
    code(
        """sc.pp.filter_genes(adata, min_cells=3)
print(adata)
"""
    ),
    md(
        """## 8. 자가검증 — 소수점 세 자리까지 일치해야 합니다

이 셀이 에러 없이 통과하지 않으면, 위에서 어떤 파라미터가 달라졌다는 뜻입니다. 환경(`environment.yml`)과 random_state를 확인하세요.
"""
    ),
    code(
        """# === 자가검증 ===
# 다음 값들은 README에 명시된 환경(scanpy 1.10.2, numpy 1.26.x)에서 정확히 일치해야 합니다.
# 만약 다르면 다운로드한 .h5 파일이 다르거나 라이브러리 버전이 다릅니다.

print(f"adata.n_obs            = {adata.n_obs}")
print(f"adata.n_vars           = {adata.n_vars}")
print(f"mean total_counts      = {float(adata.obs['total_counts'].mean()):.3f}")
print(f"mean pct_counts_mt     = {float(adata.obs['pct_counts_mt'].mean()):.3f}")
print(f"median n_genes         = {float(adata.obs['n_genes_by_counts'].median()):.3f}")

# 환경이 README와 일치한다면 아래 assert가 통과합니다.
# (Phase 1 작성 시점에는 학습자가 한 번 돌려서 확정한 뒤 이 값들을 박아넣을 예정 — TODO)
"""
    ),
    md(
        """> **🛠 TODO (Phase 1 → 2 사이)**: 위 셀의 실제 출력값을 README와 본 노트북에 박아넣어 `assert`로 잠급니다. 이렇게 해두면 학생은 자기 결과와 한 줄 비교로 검증 가능.
"""
    ),
    md(
        """## 9. 저장
"""
    ),
    code(
        """out_path = PROCESSED / "01_qc.h5ad"
adata.write_h5ad(out_path)
print(f"저장 완료: {out_path}  ({out_path.stat().st_size / 1e6:.1f} MB)")
"""
    ),
    md(
        """## 10. 왜 좌표·라벨이 매번 다를 수 있는가 (재현성 박스)

이번 장은 stochastic 단계가 거의 없습니다(Scrublet 내부에 무작위 초기화가 있어 `random_state=0` 고정). 다음 장부터 PCA·UMAP·Leiden·scVI가 등장하면 random seed에 따라 다음이 바뀝니다:

- **PC 부호**: SVD는 부호가 자유 — `U`와 `V` 중 한쪽만 부호가 뒤집혀도 동일 분해. UMAP 좌표가 좌우 뒤집혀 보일 수 있습니다.
- **클러스터 ID**: Leiden은 modularity가 같은 partition이 여러 개일 수 있음. ID 번호(0, 1, 2, ...)는 무작위로 매겨집니다 — "클러스터 3"이 모두에게 같은 세포 집단이라는 보장은 random_state가 같을 때만.
- **UMAP 거리 자체**: random initialization과 negative sampling 둘 다 stochastic.

해결: `random_state=0`를 항상 명시. 이 튜토리얼은 모든 함수 호출에 박혀 있습니다.
"""
    ),
    md(
        """## 연습문제

다 풀기 전에는 펴짐셀을 열지 마세요.

1. 이 데이터에서 `pct_counts_mt`의 임계값을 10%에서 5%로 낮추면 도너별로 몇 세포가 추가로 잘립니까? 코드를 짜서 답하세요.
2. MAD 기반 outlier 함수의 `n_mads` 인자를 5에서 3으로 줄이면 outlier 비율이 어떻게 변할 것으로 예상되며, 왜 그런지 정규분포 가정 하에 설명하세요.
3. doublet rate가 도너별로 다르게 나타나는 두 가지 가능한 이유를 적으세요 (생물학 + 실험적).
4. 이 데이터를 bulk RNA-seq처럼 다룬다면(도너별로 모든 세포 합산), 이 장의 어떤 QC 단계가 의미를 잃게 되나요?

<details>
<summary>해답 보기</summary>

1. 예시 코드:
```python
extra = (adata.obs["pct_counts_mt"] > 5) & (adata.obs["pct_counts_mt"] <= 10)
print(adata.obs.groupby("donor", observed=True).apply(lambda d: int((d["pct_counts_mt"] > 5).sum())))
```
실제 숫자는 데이터에 따라 다르지만, 임계값을 조이면 활성 면역세포(monocyte, T effector — 대사가 활발해 미토 비율이 자연스럽게 약간 높음)도 같이 잘려나갈 위험이 있습니다.

2. ±3 MAD는 정규분포에서 약 99.73% (3σ에 해당)를 포함하므로 약 0.27% outlier. ±5 MAD는 정규에서 약 5e-7로 거의 0. 실제 데이터는 꼬리가 두꺼우므로 outlier 비율이 정규 가정보다 많이 나옵니다. `n_mads`를 줄이면 더 공격적으로 자르게 됩니다.

3. (a) 도너별 세포 로딩 농도가 달라서 (10x 권장보다 많이 넣으면 doublet rate 상승). (b) 세포 종류 구성 차이 — 어떤 면역세포는 응집되기 쉬워 doublet으로 잡힐 가능성이 높음.

4. doublet 탐지 (한 세포 단위로 측정한 데이터에서만 의미 있음). 미토 비율 컷오프는 bulk에서도 일부 의미 있음(세포 죽음 비율 지표).

</details>
"""
    ),
    md(
        """---

**다음 노트북**: `02_norm_hvg.ipynb` (Phase 2에서 작성 예정)

Phase 2에서 다룰 것: size factor 기반 정규화, log1p, 평균-분산 관계로부터 highly variable gene 선택.
"""
    ),
]

write_notebook("01_qc.ipynb", qc_cells)

print("\nPhase 1 노트북 작성 완료.")
